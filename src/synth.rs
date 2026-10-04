//! Synthetic GPS L1 C/A signal generator (writes local files only; it never
//! drives radio hardware).
//!
//! It produces what a front-end at a known position would have recorded:
//! for every satellite the C/A code and navigation bits (a full, parity-
//! encoded message carrying the ephemeris the signal was generated from),
//! delayed by the true signal flight time, with the Doppler that follows from
//! the geometry, the satellite and receiver clock offsets, Klobuchar and
//! Saastamoinen atmospheric delays, and white Gaussian noise at a chosen
//! C/N0, quantised to the requested sample format.
//!
//! The flight time is solved in an Earth-centred *inertial* frame (positions
//! rotated by the Earth's rotation angle since a reference epoch), which is a
//! different formulation from the receiver's ECEF-plus-Sagnac correction, so
//! an error in the receiver's Earth-rotation handling is not cancelled by an
//! identical error here.

use crate::atmos::{klobuchar, troposphere};
use crate::ca::ca_code;
use crate::consts::{C, CODE_LEN, F_L1, OMEGA_E};
use crate::coords::{az_el, geodetic_to_ecef, norm, sub, Geodetic, Vec3};
use crate::ephem::Ephemeris;
use crate::io::{encode, FrontEnd};
use crate::navmsg::{quantise_ephemeris, IonoParams, Page18, SubframeSet};
use crate::util::Rng;
use rustfft::num_complex::Complex32;
use std::io::Write;

#[derive(Clone, Debug)]
pub struct SynthSat {
    pub eph: Ephemeris,
    pub cn0: f64,
}

#[derive(Clone, Debug)]
pub struct SynthConfig {
    pub fe: FrontEnd,
    pub duration: f64,
    /// Receiver clock reading (GPS s of week) at the first sample.
    pub start_sow: f64,
    pub week: u32,
    pub rx: Geodetic,
    /// Receiver clock bias at the first sample, s (receiver clock minus GPS time).
    pub clock_bias: f64,
    /// Receiver clock drift, s/s (also offsets the local oscillator).
    pub clock_drift: f64,
    /// Noise standard deviation per real component, in ADC units.
    pub noise_sigma: f64,
    pub seed: u64,
    pub iono: Option<IonoParams>,
    pub tropo: bool,
    pub sats: Vec<SynthSat>,
}

/// Ground truth for one satellite at the first sample.
#[derive(Clone, Debug)]
pub struct SatTruth {
    pub prn: u8,
    pub cn0: f64,
    pub doppler: f64,
    /// Code phase (chips into the current code period) at sample 0.
    pub code_phase: f64,
    pub elevation_deg: f64,
    pub azimuth_deg: f64,
}

/// Rotation about z by angle `a` (positive = Earth's sense of rotation).
fn rot_z(r: Vec3, a: f64) -> Vec3 {
    let (s, c) = a.sin_cos();
    [c * r[0] - s * r[1], s * r[0] + c * r[1], r[2]]
}

/// Per-millisecond signal timing of one satellite.
struct SatTimeline {
    /// SV clock time at transmission of the signal arriving at each grid point,
    /// relative to `t_ref`.
    tsv: Vec<f64>,
    /// Carrier phase at each grid point, cycles (relative to the first).
    phase: Vec<f64>,
    amp: f64,
    code: [i8; CODE_LEN],
    bits: Vec<u8>,
    /// SV time (relative to t_ref) of the first entry of `bits`.
    bits_t0: f64,
}

/// Solve the geometric flight time from satellite to receiver in the
/// inertial frame aligned with ECEF at `t0`.
fn flight_time(eph: &Ephemeris, rx: Vec3, t_rx: f64, t0: f64) -> (f64, Vec3) {
    let r_rx_i = rot_z(rx, OMEGA_E * (t_rx - t0));
    let mut tau = 0.075;
    let mut sat = [0.0; 3];
    for _ in 0..8 {
        let t_tx = t_rx - tau;
        sat = eph.position(t_tx).pos;
        let r_sat_i = rot_z(sat, OMEGA_E * (t_tx - t0));
        tau = norm(sub(r_sat_i, r_rx_i)) / C;
    }
    (tau, sat)
}

impl SynthConfig {
    fn amplitude(&self, cn0: f64) -> f64 {
        let lin = 10f64.powf(cn0 / 10.0);
        let s2 = self.noise_sigma * self.noise_sigma;
        if self.fe.format.is_complex() {
            (lin * 2.0 * s2 / self.fe.fs).sqrt()
        } else {
            (lin * 4.0 * s2 / self.fe.fs).sqrt()
        }
    }

    fn timelines(&self, t_ref: f64) -> (Vec<SatTimeline>, Vec<SatTruth>) {
        let rx = geodetic_to_ecef(self.rx);
        let n_ms = (self.duration * 1000.0).ceil() as usize + 2;
        let mut out = Vec::new();
        let mut truth = Vec::new();
        for s in &self.sats {
            let eph = &s.eph;
            let mut tsv = Vec::with_capacity(n_ms);
            let mut phase = Vec::with_capacity(n_ms);
            let mut el0 = 0.0;
            let mut az0 = 0.0;
            for k in 0..n_ms {
                let t_rcv = self.start_sow + k as f64 * 1e-3;
                let bias = self.clock_bias + self.clock_drift * k as f64 * 1e-3;
                let t_rx = t_rcv - bias;
                let (tau, sat) = flight_time(eph, rx, t_rx, self.start_sow);
                let (az, el) = az_el(rx, rot_z(sat, -OMEGA_E * tau));
                if k == 0 {
                    el0 = el;
                    az0 = az;
                }
                let mut atm = 0.0;
                if let Some(io) = &self.iono {
                    atm += klobuchar(io, self.rx, az, el, t_rx);
                }
                if self.tropo {
                    atm += troposphere(self.rx, el);
                }
                let t_tx = t_rx - tau - atm / C;
                let t_sv = t_tx + eph.clock_offset(t_tx);
                tsv.push(t_sv - t_ref);
                // baseband phase = F_L1 * (t_sv - t_rcv), kept relative to k = 0
                phase.push(F_L1 * ((t_sv - t_ref) - (t_rcv - t_ref)));
            }
            let p0 = phase[0];
            let frac0 = p0 - p0.floor();
            for p in phase.iter_mut() {
                *p = *p - p0 + frac0;
            }
            // navigation bits: whole 30 s frames covering the recording
            let first_sv = tsv[0] + t_ref;
            let frame0 = ((first_sv / 30.0).floor() - 1.0) * 30.0;
            let n_frames = (self.duration / 30.0).ceil() as usize + 3;
            let mut set = SubframeSet::from_ephemeris(eph);
            if let Some(io) = &self.iono {
                set.set_page18(&Page18 {
                    iono: *io,
                    dt_ls: 18,
                });
            }
            let mut bits = Vec::with_capacity(n_frames * 1500);
            for f in 0..n_frames {
                let tow0 = ((frame0 + 30.0 * f as f64) / 6.0).round() as u32;
                set.tow_counts = [1, 2, 3, 4, 5].map(|i| (tow0 + i) % 100_800);
                bits.extend(set.encode_bits(0, 0));
            }
            let doppler = (phase[1] - phase[0]) / 1e-3;
            let cp = ((tsv[0] * 1000.0).rem_euclid(1.0)) * CODE_LEN as f64;
            truth.push(SatTruth {
                prn: eph.prn,
                cn0: s.cn0,
                doppler,
                code_phase: cp,
                elevation_deg: el0.to_degrees(),
                azimuth_deg: az0.to_degrees(),
            });
            out.push(SatTimeline {
                tsv,
                phase,
                amp: self.amplitude(s.cn0),
                code: ca_code(eph.prn),
                bits,
                bits_t0: frame0 - t_ref,
            });
        }
        (out, truth)
    }

    /// True satellite transmit time (satellite clock, s of week) of the
    /// signal of satellite `idx` arriving at fractional sample `n`, computed
    /// directly (not interpolated). Tests use it to measure code tracking
    /// error against ground truth.
    pub fn true_t_sv(&self, idx: usize, n: f64) -> f64 {
        let eph = &self.sats[idx].eph;
        let rx = geodetic_to_ecef(self.rx);
        let t_rcv = self.start_sow + n / self.fe.fs;
        let t_rx = t_rcv - (self.clock_bias + self.clock_drift * n / self.fe.fs);
        let (tau, sat) = flight_time(eph, rx, t_rx, self.start_sow);
        let (az, el) = az_el(rx, rot_z(sat, -OMEGA_E * tau));
        let mut atm = 0.0;
        if let Some(io) = &self.iono {
            atm += klobuchar(io, self.rx, az, el, t_rx);
        }
        if self.tropo {
            atm += troposphere(self.rx, el);
        }
        let t_tx = t_rx - tau - atm / C;
        t_tx + eph.clock_offset(t_tx)
    }

    /// Generate the whole recording in memory.
    pub fn generate_bytes(&self, threads: usize) -> (Vec<u8>, Vec<SatTruth>) {
        let mut v = Vec::new();
        let t = self.generate(&mut v, threads).expect("writing to memory cannot fail");
        (v, t)
    }

    /// Generate the recording into `w`. Returns per-satellite truth.
    pub fn generate<W: Write>(&self, w: &mut W, threads: usize) -> std::io::Result<Vec<SatTruth>> {
        let t_ref = (self.start_sow - 1.0).floor();
        let (tl, truth) = self.timelines(t_ref);
        let fs = self.fe.fs;
        let total = (self.duration * fs).round() as usize;
        const BLOCK: usize = 1 << 16; // noise RNG is seeded per block: thread-count independent
        let chunk = BLOCK * 16;
        let mut buf = vec![Complex32::new(0.0, 0.0); chunk];
        let mut bytes = Vec::new();
        let mut start = 0;
        while start < total {
            let n = chunk.min(total - start);
            let blocks: Vec<(usize, &mut [Complex32])> = buf[..n]
                .chunks_mut(BLOCK)
                .enumerate()
                .map(|(i, c)| (start + i * BLOCK, c))
                .collect();
            let per = blocks.len().div_ceil(threads.max(1));
            let mut groups: Vec<Vec<(usize, &mut [Complex32])>> = Vec::new();
            let mut it = blocks.into_iter().peekable();
            while it.peek().is_some() {
                groups.push(it.by_ref().take(per).collect());
            }
            std::thread::scope(|s| {
                for g in groups {
                    let tl = &tl;
                    s.spawn(move || {
                        for (first, out) in g {
                            self.fill(tl, first, out);
                        }
                    });
                }
            });
            bytes.clear();
            encode(&buf[..n], self.fe.format, &mut bytes);
            w.write_all(&bytes)?;
            start += n;
        }
        Ok(truth)
    }

    fn fill(&self, tl: &[SatTimeline], first: usize, out: &mut [Complex32]) {
        let fs = self.fe.fs;
        let mut rng = Rng::new(self.seed ^ (first as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let complex = self.fe.format.is_complex();
        for (i, o) in out.iter_mut().enumerate() {
            let n = first + i;
            let tms = n as f64 * 1000.0 / fs;
            let k = tms.floor() as usize;
            let fr = tms - k as f64;
            let (mut re, mut im) = (0.0f64, 0.0f64);
            for s in tl {
                let tsv = s.tsv[k] + (s.tsv[k + 1] - s.tsv[k]) * fr;
                let ph = s.phase[k] + (s.phase[k + 1] - s.phase[k]) * fr;
                let ms = tsv * 1000.0;
                let chip = ((ms - ms.floor()) * CODE_LEN as f64) as usize;
                let bit_idx = ((tsv - s.bits_t0) / 0.02).floor() as usize;
                let d = if s.bits[bit_idx] == 0 { 1.0 } else { -1.0 };
                let a = s.amp * d * s.code[chip.min(CODE_LEN - 1)] as f64;
                let (sn, cs) = (2.0 * std::f64::consts::PI * (ph - ph.floor())).sin_cos();
                re += a * cs;
                im += a * sn;
            }
            if self.fe.f_if != 0.0 {
                let (sn, cs) = (2.0 * std::f64::consts::PI * (self.fe.f_if * n as f64 / fs).fract()).sin_cos();
                let (r2, i2) = (re * cs - im * sn, re * sn + im * cs);
                re = r2;
                im = i2;
            }
            if complex {
                re += rng.gauss() * self.noise_sigma;
                im += rng.gauss() * self.noise_sigma;
                *o = Complex32::new(re as f32, im as f32);
            } else {
                re += rng.gauss() * self.noise_sigma;
                *o = Complex32::new(re as f32, 0.0);
            }
        }
    }
}

/// Build a 30-satellite constellation (6 planes of 5, 55 degrees inclination)
/// with ephemerides referenced to the nearest even hour, and return the
/// quantised ephemerides of the satellites above `mask_deg` at the receiver
/// at time `sow`, highest elevation first.
pub fn visible_constellation(rx: Geodetic, week: u32, sow: f64, mask_deg: f64, seed: u64) -> Vec<Ephemeris> {
    let mut rng = Rng::new(seed);
    let toe = ((sow / 7200.0).round() * 7200.0).rem_euclid(crate::consts::WEEK_S);
    let rxe = geodetic_to_ecef(rx);
    let mut out = Vec::new();
    let mut prn = 1u8;
    for plane in 0..6 {
        for slot in 0..5 {
            let mut e = Ephemeris {
                prn,
                week,
                iodc: 40 + prn as u16,
                iode: 40 + prn,
                ura: 0,
                health: 0,
                toe,
                toc: toe,
                sqrt_a: 5153.6 + rng.uniform() * 0.4,
                e: 0.002 + 0.012 * rng.uniform(),
                i0: (55.0f64 + 2.0 * (rng.uniform() - 0.5)).to_radians(),
                omega0: (plane as f64 * 60.0 + 10.0 * rng.uniform() - 180.0).to_radians(),
                omega: (360.0 * rng.uniform() - 180.0).to_radians(),
                m0: ((slot as f64 * 72.0 + plane as f64 * 12.0 + 20.0 * rng.uniform()) % 360.0 - 180.0).to_radians(),
                dn: 4.5e-9 + 1e-10 * rng.gauss(),
                omega_dot: -8.0e-9 + 2e-10 * rng.gauss(),
                idot: 2e-10 * rng.gauss(),
                cuc: 2e-6 * rng.gauss(),
                cus: 6e-6 * rng.gauss(),
                crc: 150.0 + 80.0 * rng.gauss(),
                crs: 40.0 * rng.gauss(),
                cic: 1e-7 * rng.gauss(),
                cis: 1e-7 * rng.gauss(),
                af0: 2e-4 * rng.gauss(),
                af1: 3e-12 * rng.gauss(),
                af2: 0.0,
                tgd: 5e-9 * rng.gauss(),
                fit_flag: 0,
            };
            e = quantise_ephemeris(&e);
            let sat = e.position(sow - 0.075).pos;
            let (_, el) = az_el(rxe, sat);
            if el.to_degrees() > mask_deg {
                out.push((el, e));
            }
            prn += 1;
        }
    }
    out.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    out.into_iter().map(|(_, e)| e).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flight_time_matches_ecef_with_sagnac_formulation() {
        // Cross-check the inertial-frame solution against the textbook ECEF
        // formulation (rotate the satellite by w_e * tau): they must agree to
        // well under a millimetre.
        let rx = Geodetic::from_deg(41.27, 1.99, 80.0);
        let rxe = geodetic_to_ecef(rx);
        let ephs = visible_constellation(rx, 1734, 368_000.0, 10.0, 1);
        assert!(ephs.len() >= 5);
        for e in &ephs {
            let t_rx = 368_000.0;
            let (tau, _) = flight_time(e, rxe, t_rx, 367_990.0);
            let sat = e.position(t_rx - tau).pos;
            let r = norm(sub(rot_z(sat, -OMEGA_E * tau), rxe));
            assert!((r - C * tau).abs() < 1e-3, "PRN {}: {} m", e.prn, r - C * tau);
            // and ignoring Earth rotation would be tens of metres off
            let r_no = norm(sub(sat, rxe));
            assert!((r_no - C * tau).abs() > 1.0);
        }
    }
}

/// Klobuchar coefficients broadcast on 2013-04-04 (IGS RINEX header of
/// brdc0940.13n), used as a realistic default for synthetic recordings.
pub fn default_iono() -> IonoParams {
    IonoParams {
        alpha: [2.142e-8, 1.49e-8, -1.192e-7, -5.96e-8],
        beta: [1.208e5, 3.277e4, -2.621e5, 1.311e5],
    }
}
