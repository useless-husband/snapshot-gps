//! Code and carrier tracking, one 1 ms C/A code period at a time.
//!
//! Per period the channel wipes off its carrier replica (numerically
//! controlled oscillator, NCO), multiplies by early, prompt and late code
//! replicas and sums ("integrate and dump"). From those six numbers:
//!
//! * DLL: normalised early-minus-late envelope discriminator, first-order loop
//!   aided by the carrier frequency (code Doppler = carrier Doppler / 1540).
//! * Carrier: Costas PLL (atan(Q/I), insensitive to the 180 degree flips of
//!   the data bits) with a second-order loop filter, assisted by a
//!   first-order FLL (cross/dot discriminator). Hand-over from acquisition
//!   leaves up to ~125 Hz of frequency error, more than a 15 Hz PLL can pull
//!   in, so the first 200 ms run open loop and the error is measured from
//!   the squared prompt values (`refine_frequency`); then 300 ms of FLL alone
//!   remove what is left before the PLL closes.
//! * C/N0: moments (M2M4) estimator over 200 ms of prompt values.
//! * Lock: carrier lock from the de-biased cos(2 phase error); a channel
//!   that stays unlocked for one second is dropped.
//!
//! Loop filters follow Kaplan & Hegarty, "Understanding GPS/GNSS" (3rd ed.),
//! Table 8.23: natural frequency w0 = Bn / 0.53 for a second-order PLL with
//! a2 = sqrt(2), and w0f = Bn / 0.25 for a first-order FLL.

use crate::ca::ca_code;
use crate::consts::{CHIP_RATE, CODE_LEN, F_L1};
use crate::io::Signal;
use rustfft::num_complex::Complex32;
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct TrackConfig {
    /// PLL noise bandwidth, Hz.
    pub pll_bw: f64,
    /// FLL noise bandwidth during pull-in, Hz.
    pub fll_bw_pullin: f64,
    /// FLL assist bandwidth once the PLL runs, Hz.
    pub fll_bw: f64,
    /// DLL noise bandwidth, Hz.
    pub dll_bw: f64,
    /// Early/late offset from prompt, chips (0.5 = one chip E-L spacing).
    pub el_spacing: f64,
    /// Open-loop carrier frequency refinement at the start, ms (see
    /// `refine_frequency`); 0 disables it.
    pub refine_ms: usize,
    /// Pull-in time with FLL only (after the refinement), ms.
    pub pullin_ms: usize,
    /// Stop after this many code periods (None = end of file).
    pub max_ms: Option<usize>,
    /// Drop the channel after this many consecutive unlocked ms (after pull-in).
    pub lost_after_ms: usize,
}

impl Default for TrackConfig {
    fn default() -> Self {
        Self {
            pll_bw: 15.0,
            fll_bw_pullin: 5.0,
            fll_bw: 0.5,
            dll_bw: 1.0,
            el_spacing: 0.5,
            refine_ms: 200,
            pullin_ms: 300,
            max_ms: None,
            lost_after_ms: 1000,
        }
    }
}

/// What happened in one code period.
#[derive(Clone, Copy, Debug, Default)]
pub struct Epoch {
    /// Fractional sample index at which this code period started.
    pub sample: f64,
    pub ip: f32,
    pub qp: f32,
    pub e: f32,
    pub l: f32,
    /// Carrier Doppler used for this period (NCO minus IF), Hz.
    pub doppler: f32,
    /// Code rate used, chips/s, minus the nominal 1.023 MHz.
    pub code_doppler: f32,
    pub pll_disc: f32,
    pub fll_disc: f32,
    pub dll_disc: f32,
    pub cn0: f32,
    pub cos2phi: f32,
    pub locked: bool,
}

/// Initial conditions handed over from acquisition.
#[derive(Clone, Copy, Debug)]
pub struct TrackStart {
    pub prn: u8,
    /// Sample where a code period begins.
    pub sample: usize,
    pub doppler: f64,
}

#[derive(Clone, Debug)]
pub struct Track {
    pub prn: u8,
    pub epochs: Vec<Epoch>,
    /// Why tracking ended.
    pub end: String,
}

const NCO_BITS: u32 = 10;
const NCO_SIZE: usize = 1 << NCO_BITS;

struct NcoTable {
    cos: [f32; NCO_SIZE],
    sin: [f32; NCO_SIZE],
}

impl NcoTable {
    fn new() -> Self {
        let mut cos = [0.0; NCO_SIZE];
        let mut sin = [0.0; NCO_SIZE];
        for i in 0..NCO_SIZE {
            // sample the middle of each phase bin
            let ph = 2.0 * PI * (i as f64 + 0.5) / NCO_SIZE as f64;
            cos[i] = ph.cos() as f32;
            sin[i] = ph.sin() as f32;
        }
        Self { cos, sin }
    }
}

/// Moments C/N0 estimator and de-biased phase-lock indicator over a window
/// of 1 ms prompt values.
pub fn cn0_m2m4(ip: &[f32], qp: &[f32], t: f64) -> (f64, f64) {
    let n = ip.len() as f64;
    let (mut m2, mut m4, mut d) = (0.0f64, 0.0f64, 0.0f64);
    for (i, q) in ip.iter().zip(qp.iter()) {
        let p = (*i as f64).powi(2) + (*q as f64).powi(2);
        m2 += p;
        m4 += p * p;
        d += (*i as f64).powi(2) - (*q as f64).powi(2);
    }
    m2 /= n;
    m4 /= n;
    d /= n;
    let pd = (2.0 * m2 * m2 - m4).max(0.0).sqrt();
    let pn = (m2 - pd).max(1e-30);
    let cn0 = 10.0 * (pd / pn / t).max(1e-3).log10();
    let cos2 = if pd > 0.0 { (d / pd).clamp(-1.0, 1.0) } else { 0.0 };
    (cn0, cos2)
}

/// Estimate the residual carrier frequency from `p` (1 ms prompt values taken
/// with a fixed carrier NCO) by squaring them, which removes the +-1 data
/// bits, and finding the strongest line of the squared sequence's spectrum:
/// it sits at twice the frequency error. A direct DFT over +-250 Hz in
/// 0.5 Hz steps; resolution ~1/(2 * len) Hz.
pub fn refine_frequency(p: &[Complex32]) -> f64 {
    let z: Vec<(f64, f64)> = p
        .iter()
        .map(|v| {
            let (a, b) = (v.re as f64, v.im as f64);
            (a * a - b * b, 2.0 * a * b)
        })
        .collect();
    let mut best = (0.0, f64::MIN);
    let mut df = -250.0;
    while df <= 250.0 {
        let w = -2.0 * PI * 2.0 * df * 1e-3;
        let (mut re, mut im) = (0.0, 0.0);
        for (k, (a, b)) in z.iter().enumerate() {
            let (s, c) = (w * k as f64).sin_cos();
            re += a * c - b * s;
            im += a * s + b * c;
        }
        let pw = re * re + im * im;
        if pw > best.1 {
            best = (df, pw);
        }
        df += 0.5;
    }
    best.0
}

/// Track one satellite from `start` to the end of the recording.
pub fn track(sig: &Signal, start: TrackStart, cfg: &TrackConfig) -> Track {
    let fs = sig.fe.fs;
    let f_if = sig.fe.f_if;
    let t = 1e-3;
    let nco = NcoTable::new();
    // code padded by one chip on the left and two on the right so that the
    // early and late replicas never need a modulo inside the sample loop
    let code = ca_code(start.prn);
    let pad: Vec<f32> = (0..CODE_LEN + 3)
        .map(|j| code[(j + CODE_LEN - 1) % CODE_LEN] as f32)
        .collect();

    let w0p = cfg.pll_bw / 0.53;
    let a2 = std::f64::consts::SQRT_2;
    let k_dll = 4.0 * cfg.dll_bw;

    let mut carr_freq = f_if + start.doppler; // Hz
    let mut freq_state = carr_freq; // loop-filter integrator
    let mut carr_phase: u32 = 0; // NCO accumulator, 2^32 = one cycle
    let mut code_freq = CHIP_RATE * (1.0 + start.doppler / F_L1);
    let mut rem_code = 0.0f64; // code phase (chips) at sample `pos`
    let mut pos = start.sample;

    let mut buf = vec![Complex32::new(0.0, 0.0); (fs * 1.1e-3) as usize + 16];
    let mut epochs: Vec<Epoch> = Vec::new();
    let mut prev_p: Option<(f64, f64)> = None;
    let mut cn0 = 0.0f64;
    let mut cos2 = 0.0f64;
    let mut unlocked_run = 0usize;
    let mut ever_locked = false;
    let mut open_loop: Vec<Complex32> = Vec::with_capacity(cfg.refine_ms);
    let pullin_end = cfg.refine_ms + cfg.pullin_ms;
    let max_ms = cfg.max_ms.unwrap_or(usize::MAX);
    let end;
    loop {
        if epochs.len() >= max_ms {
            end = "requested length reached".to_string();
            break;
        }
        let step = code_freq / fs;
        let blk = ((CODE_LEN as f64 - rem_code) / step).ceil() as usize;
        if blk + 2 > buf.len() {
            end = "code rate out of range".to_string();
            break;
        }
        if sig.read(pos, &mut buf[..blk]) < blk {
            end = "end of recording".to_string();
            break;
        }
        let carr_step = (carr_freq / fs * 4_294_967_296.0).round() as i64 as u32;
        let (mut ie, mut qe, mut ip, mut qp, mut il, mut ql) = (0f32, 0f32, 0f32, 0f32, 0f32, 0f32);
        let mut ph = carr_phase;
        let d = cfg.el_spacing;
        for (i, s) in buf[..blk].iter().enumerate() {
            let idx = (ph >> (32 - NCO_BITS)) as usize;
            let (c, sn) = (nco.cos[idx], nco.sin[idx]);
            // multiply by exp(-j phase)
            let bi = s.re * c + s.im * sn;
            let bq = s.im * c - s.re * sn;
            let tc = rem_code + i as f64 * step + 1.0;
            let p = pad[tc as usize];
            let e = pad[(tc + d) as usize];
            let l = pad[(tc - d) as usize];
            ie += bi * e;
            qe += bq * e;
            ip += bi * p;
            qp += bq * p;
            il += bi * l;
            ql += bq * l;
            ph = ph.wrapping_add(carr_step);
        }
        let used_freq = carr_step as i32 as f64 / 4_294_967_296.0 * fs;
        let epoch_sample = pos as f64 - rem_code / step;
        pos += blk;
        rem_code += blk as f64 * step - CODE_LEN as f64;
        carr_phase = ph;

        // --- discriminators
        let (ipd, qpd) = (ip as f64, qp as f64);
        let pll = if ipd != 0.0 {
            (qpd / ipd).atan() / (2.0 * PI)
        } else {
            0.0
        }; // cycles
        let fll = match prev_p {
            Some((pi, pq)) => {
                let cross = pi * qpd - ipd * pq;
                let dot = pi * ipd + pq * qpd;
                if dot != 0.0 {
                    (cross / dot).atan() / (2.0 * PI * t)
                } else {
                    0.0
                }
            }
            None => 0.0,
        };
        prev_p = Some((ipd, qpd));
        let e_mag = ((ie * ie + qe * qe) as f64).sqrt();
        let l_mag = ((il * il + ql * ql) as f64).sqrt();
        let dll = if e_mag + l_mag > 0.0 {
            (1.0 - cfg.el_spacing) * (e_mag - l_mag) / (e_mag + l_mag)
        } else {
            0.0
        };

        // --- loop filters
        let n = epochs.len();
        if n < cfg.refine_ms {
            // open loop: carrier NCO held at the acquisition frequency
            open_loop.push(Complex32::new(ip, qp));
            if n + 1 == cfg.refine_ms {
                carr_freq += refine_frequency(&open_loop);
                freq_state = carr_freq;
            }
        } else if n < pullin_end {
            let w0f = cfg.fll_bw_pullin / 0.25;
            freq_state += t * w0f * fll;
            carr_freq = freq_state;
        } else {
            let w0f = cfg.fll_bw / 0.25;
            freq_state += t * (w0p * w0p * pll + w0f * fll);
            carr_freq = freq_state + a2 * w0p * pll;
        }
        let doppler = carr_freq - f_if;
        code_freq = CHIP_RATE * (1.0 + doppler / F_L1) + k_dll * dll;

        // --- C/N0 and lock, every 20 ms over the last 200 ms
        if n >= 200 && n.is_multiple_of(20) {
            let w = &epochs[n - 200..];
            let i: Vec<f32> = w.iter().map(|e| e.ip).collect();
            let q: Vec<f32> = w.iter().map(|e| e.qp).collect();
            let (c, c2) = cn0_m2m4(&i, &q, t);
            cn0 = c;
            cos2 = c2;
        }
        let locked = n >= pullin_end && cn0 > 25.0 && cos2 > 0.5;
        if locked {
            ever_locked = true;
            unlocked_run = 0;
        } else if n >= pullin_end + 200 {
            unlocked_run += 1;
        }
        epochs.push(Epoch {
            sample: epoch_sample,
            ip,
            qp,
            e: e_mag as f32,
            l: l_mag as f32,
            doppler: (used_freq - f_if) as f32,
            code_doppler: (code_freq - CHIP_RATE) as f32,
            pll_disc: pll as f32,
            fll_disc: fll as f32,
            dll_disc: dll as f32,
            cn0: cn0 as f32,
            cos2phi: cos2 as f32,
            locked,
        });
        if unlocked_run >= cfg.lost_after_ms {
            end = if ever_locked {
                "loss of lock".to_string()
            } else {
                "never locked".to_string()
            };
            break;
        }
    }
    Track {
        prn: start.prn,
        epochs,
        end,
    }
}

/// Track several channels on `threads` worker threads.
pub fn track_all(sig: &Signal, starts: &[TrackStart], cfg: &TrackConfig, threads: usize) -> Vec<Track> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<Track>>> = Mutex::new(vec![None; starts.len()]);
    std::thread::scope(|s| {
        for _ in 0..threads.max(1).min(starts.len().max(1)) {
            s.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= starts.len() {
                    break;
                }
                let tr = track(sig, starts[k], cfg);
                out.lock().unwrap()[k] = Some(tr);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|t| t.unwrap()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn m2m4_recovers_known_snr() {
        let mut rng = crate::util::Rng::new(5);
        // C/N0 = 40 dB-Hz -> SNR in 1 ms = 10
        let a = 10f64.sqrt();
        let (mut i, mut q) = (Vec::new(), Vec::new());
        for k in 0..20_000 {
            let d = if (k / 20) % 3 == 0 { -1.0 } else { 1.0 };
            let ph = 0.1f64;
            i.push((a * d * ph.cos() + rng.gauss() * 0.5f64.sqrt()) as f32);
            q.push((a * d * ph.sin() + rng.gauss() * 0.5f64.sqrt()) as f32);
        }
        let (cn0, cos2) = cn0_m2m4(&i, &q, 1e-3);
        assert!((cn0 - 40.0).abs() < 0.3, "{cn0}");
        assert!((cos2 - 0.2f64.cos()).abs() < 0.05, "{cos2}");
    }
}
