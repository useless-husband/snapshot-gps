//! Acquisition: find which satellites are present, with a coarse Doppler
//! and code phase, by a parallel code-phase search.
//!
//! For each Doppler bin the received block is wiped of the trial carrier and
//! circularly correlated with the local code for all code phases at once:
//! corr = IFFT( FFT(signal) * conj(FFT(code)) ). `noncoherent` such blocks of
//! `coherent_ms` each are combined as the sum of |corr|^2.
//!
//! Detection threshold. With noise only, each coherent correlation is
//! circular complex Gaussian with variance s2, so the sum of K squared
//! magnitudes divided by s2 is Gamma(K, 1) distributed (chi-square with 2K
//! degrees of freedom, halved). We estimate s2 from the grid itself (mean of
//! the cells away from the peak, divided by K), and choose the threshold g
//! with P(Gamma(K,1) > g) = pfa_cell, where pfa_cell is the per-search false
//! alarm probability divided over all cells of the grid (union bound). Cells
//! are not independent (the grid oversamples code phase and Doppler), so the
//! real false-alarm rate is lower than the nominal one: the threshold errs on
//! the conservative side.

use crate::ca::sampled_code;
use crate::consts::CHIP_RATE;
use crate::io::Signal;
use rustfft::num_complex::Complex32;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct AcqConfig {
    /// Search Doppler from `center - span` to `center + span`, Hz.
    pub doppler_center: f64,
    pub doppler_span: f64,
    pub bin_hz: f64,
    pub coherent_ms: usize,
    pub noncoherent: usize,
    /// False-alarm probability per satellite search (whole grid).
    pub pfa: f64,
    /// First sample used.
    pub start_sample: usize,
    pub threads: usize,
}

impl Default for AcqConfig {
    fn default() -> Self {
        Self {
            doppler_center: 0.0,
            doppler_span: 10_000.0,
            bin_hz: 250.0,
            coherent_ms: 1,
            noncoherent: 10,
            pfa: 1e-3,
            start_sample: 0,
            threads: 4,
        }
    }
}

#[derive(Clone, Debug)]
pub struct AcqResult {
    pub prn: u8,
    pub detected: bool,
    /// Doppler estimate (relative to the IF), Hz, refined by interpolation.
    pub doppler: f64,
    /// Centre of the winning Doppler bin, Hz.
    pub doppler_bin: f64,
    /// Sample (from `start_sample`) at which a code period begins.
    pub code_start: usize,
    /// Test statistic: peak / estimated noise variance (Gamma(K,1) under H0).
    pub metric: f64,
    pub threshold: f64,
    /// Highest peak over second highest outside +-1 chip (classic metric).
    pub peak_ratio: f64,
    /// Rough C/N0 from the peak, dB-Hz.
    pub cn0: f64,
    /// Input samples zeroed by the pulse blanker.
    pub blanked: usize,
    /// Set when this detection looks like a cross-correlation side lobe of a
    /// much stronger satellite (see `flag_cross_correlation`).
    pub xcorr_of: Option<u8>,
}

/// Upper tail of the Gamma(k, 1) distribution for integer k:
/// Q(k, x) = exp(-x) * sum_{i<k} x^i / i!.
pub fn gamma_q(k: usize, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let mut sum = 0.0;
    let mut log_fact = 0.0;
    for i in 0..k {
        if i > 0 {
            log_fact += (i as f64).ln();
        }
        sum += (-x + i as f64 * x.ln() - log_fact).exp();
    }
    sum.min(1.0)
}

/// x with gamma_q(k, x) = p (bisection).
pub fn gamma_q_inv(k: usize, p: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 10.0 * k as f64 + 200.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if gamma_q(k, mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Pulse blanking: zero every sample whose I or Q exceeds 8 robust standard
/// deviations (estimated from the median absolute value, sigma = MAD / 0.6745).
/// For Gaussian noise that never happens (p < 1e-15), so it costs nothing on
/// clean data, but a single burst (an ADC start-up transient, a radar or DME
/// pulse) would otherwise leak into every code phase and Doppler bin and
/// break the noise model the threshold relies on. Returns the count blanked.
pub fn blank_pulses(x: &mut [Complex32], complex: bool) -> usize {
    let mut mags: Vec<f32> = x.iter().map(|v| v.re.abs()).collect();
    if complex {
        mags.extend(x.iter().map(|v| v.im.abs()));
    }
    let mid = mags.len() / 2;
    let med = *mags.select_nth_unstable_by(mid, |a, b| a.partial_cmp(b).unwrap()).1;
    let limit = 8.0 * med / 0.6745;
    if limit <= 0.0 {
        return 0;
    }
    let mut n = 0;
    for v in x.iter_mut() {
        if v.re.abs() > limit || v.im.abs() > limit {
            *v = Complex32::new(0.0, 0.0);
            n += 1;
        }
    }
    n
}

/// Shared pre-computation for one search: FFTs of every Doppler-wiped block.
pub struct Searcher {
    n: usize,
    bins: Vec<f64>,
    /// Samples zeroed by the pulse blanker.
    pub blanked: usize,
    /// [bin][block] -> FFT of the wiped block
    blocks: Vec<Vec<Vec<Complex32>>>,
    ifft: Arc<dyn Fft<f32>>,
    fft: Arc<dyn Fft<f32>>,
    fs: f64,
    cfg: AcqConfig,
}

impl Searcher {
    pub fn new(sig: &Signal, cfg: &AcqConfig) -> Self {
        let fs = sig.fe.fs;
        let n = (fs * cfg.coherent_ms as f64 * 1e-3).round() as usize;
        let mut planner = FftPlanner::<f32>::new();
        let fft = planner.plan_fft_forward(n);
        let ifft = planner.plan_fft_inverse(n);
        let nbins = (cfg.doppler_span / cfg.bin_hz).round() as i64;
        let bins: Vec<f64> = (-nbins..=nbins)
            .map(|k| cfg.doppler_center + k as f64 * cfg.bin_hz)
            .collect();
        let mut raw = vec![Complex32::new(0.0, 0.0); n * cfg.noncoherent];
        let got = sig.read(cfg.start_sample, &mut raw);
        assert!(got == raw.len(), "not enough samples for acquisition");
        let blanked = blank_pulses(&mut raw, sig.fe.format.is_complex());
        let f_if = sig.fe.f_if;
        let compute_bin = |f: f64| -> Vec<Vec<Complex32>> {
            (0..cfg.noncoherent)
                .map(|k| {
                    let mut blk: Vec<Complex32> = (0..n)
                        .map(|i| {
                            let ph = -2.0 * std::f64::consts::PI * (f_if + f) * ((k * n + i) as f64) / fs;
                            let (s, c) = ph.sin_cos();
                            raw[k * n + i] * Complex32::new(c as f32, s as f32)
                        })
                        .collect();
                    fft.process(&mut blk);
                    blk
                })
                .collect()
        };
        let threads = cfg.threads.max(1);
        let mut blocks: Vec<Vec<Vec<Complex32>>> = vec![Vec::new(); bins.len()];
        std::thread::scope(|s| {
            let chunk = bins.len().div_ceil(threads);
            let handles: Vec<_> = bins
                .chunks(chunk)
                .map(|bs| s.spawn(|| bs.iter().map(|f| compute_bin(*f)).collect::<Vec<_>>()))
                .collect();
            let mut i = 0;
            for h in handles {
                for b in h.join().unwrap() {
                    blocks[i] = b;
                    i += 1;
                }
            }
        });
        Self {
            n,
            bins,
            blanked,
            blocks,
            ifft,
            fft,
            fs,
            cfg: cfg.clone(),
        }
    }

    pub fn bins(&self) -> &[f64] {
        &self.bins
    }

    pub fn samples_per_block(&self) -> usize {
        self.n
    }

    /// Full search grid for one PRN: [bin][code_phase_sample], sum of |corr|^2.
    pub fn grid(&self, prn: u8) -> Vec<Vec<f32>> {
        let mut code: Vec<Complex32> = sampled_code(prn, self.fs, CHIP_RATE, self.n)
            .into_iter()
            .map(|c| Complex32::new(c, 0.0))
            .collect();
        self.fft.process(&mut code);
        let norm = 1.0 / (self.n as f32 * self.n as f32);
        let mut tmp = vec![Complex32::new(0.0, 0.0); self.n];
        self.blocks
            .iter()
            .map(|bin_blocks| {
                let mut acc = vec![0.0f32; self.n];
                for blk in bin_blocks {
                    for ((t, x), c) in tmp.iter_mut().zip(blk.iter()).zip(code.iter()) {
                        *t = x * c.conj();
                    }
                    self.ifft.process(&mut tmp);
                    for (a, t) in acc.iter_mut().zip(tmp.iter()) {
                        *a += t.norm_sqr() * norm;
                    }
                }
                acc
            })
            .collect()
    }

    /// Search one PRN and apply the detector.
    pub fn search(&self, prn: u8) -> AcqResult {
        let grid = self.grid(prn);
        let mut r = evaluate(prn, &grid, &self.bins, self.n, self.fs, &self.cfg);
        r.blanked = self.blanked;
        r
    }
}

/// Peak picking, noise estimate and threshold test on a finished grid.
pub fn evaluate(prn: u8, grid: &[Vec<f32>], bins: &[f64], n: usize, fs: f64, cfg: &AcqConfig) -> AcqResult {
    let k = cfg.noncoherent;
    let spc = fs / CHIP_RATE; // samples per chip
    let excl = (2.0 * spc).ceil() as usize + 1;
    let circ = |a: usize, b: usize| {
        let d = a.abs_diff(b);
        d.min(n - d)
    };
    // Noise variance per Doppler bin (cell-averaging CFAR along code phase):
    // mean of the bin excluding +-2 chips around its own maximum. Estimating
    // per bin rather than over the whole grid keeps the false-alarm rate when
    // narrow-band interference raises the floor of a few bins only.
    let s2: Vec<f64> = grid
        .iter()
        .map(|row| {
            let (am, _) = row
                .iter()
                .enumerate()
                .fold((0, f32::MIN), |acc, (t, v)| if *v > acc.1 { (t, *v) } else { acc });
            let (mut sum, mut cnt) = (0.0f64, 0usize);
            for (t, v) in row.iter().enumerate() {
                if circ(t, am) > excl {
                    sum += *v as f64;
                    cnt += 1;
                }
            }
            (sum / cnt.max(1) as f64 / k as f64).max(1e-30)
        })
        .collect();
    let (mut bi, mut ti, mut metric) = (0usize, 0usize, f64::MIN);
    for (b, row) in grid.iter().enumerate() {
        for (t, v) in row.iter().enumerate() {
            let m = *v as f64 / s2[b];
            if m > metric {
                metric = m;
                bi = b;
                ti = t;
            }
        }
    }
    let one_chip = spc.ceil() as usize + 1;
    let mut second = 0.0f64;
    for (t, v) in grid[bi].iter().enumerate() {
        if circ(t, ti) > one_chip && (*v as f64) > second {
            second = *v as f64;
        }
    }
    let peak = grid[bi][ti] as f64;
    let ncells = (grid.len() * n) as f64;
    let pfa_cell = 1.0 - (1.0 - cfg.pfa).powf(1.0 / ncells);
    let threshold = gamma_q_inv(k, pfa_cell);
    // Doppler refinement: parabola through the three bins at the peak delay
    let mut doppler = bins[bi];
    if bi > 0 && bi + 1 < bins.len() {
        let (a, b, c) = (grid[bi - 1][ti] as f64, grid[bi][ti] as f64, grid[bi + 1][ti] as f64);
        let den = a - 2.0 * b + c;
        if den < 0.0 {
            let d = 0.5 * (a - c) / den;
            doppler += d.clamp(-0.5, 0.5) * cfg.bin_hz;
        }
    }
    // C/N0 from the peak: per block E|corr|^2 = A^2 + s2, with the
    // normalisation used in grid(), A^2/s2 = (C/N0) * T.
    let snr = (metric / k as f64 - 1.0).max(1e-3);
    let cn0 = 10.0 * (snr / (cfg.coherent_ms as f64 * 1e-3)).log10();
    let samples_per_code = fs * 1e-3;
    AcqResult {
        prn,
        detected: metric > threshold,
        doppler,
        doppler_bin: bins[bi],
        code_start: ti % (samples_per_code.round() as usize).max(1),
        metric,
        threshold,
        peak_ratio: peak / second.max(1e-30),
        cn0,
        blanked: 0,
        xcorr_of: None,
    }
}

/// C/A codes are only about 24 dB apart in cross-correlation, so a strong
/// satellite produces detectable side lobes in other PRNs' search grids, at
/// Doppler offsets that are whole multiples of the 1 kHz code repetition
/// rate. Flag a detection whose SNR is at least 10 dB below a stronger one
/// and whose Doppler differs from it by n x 1 kHz (within half a bin).
/// Flagged satellites are still tracked; the receiver discards them only if
/// their decoded data duplicate the stronger satellite's.
pub fn flag_cross_correlation(res: &mut [AcqResult], cfg: &AcqConfig) {
    let snr = |r: &AcqResult| (r.metric / cfg.noncoherent as f64 - 1.0).max(1e-6);
    let strong: Vec<(u8, f64, f64)> = res
        .iter()
        .filter(|r| r.detected)
        .map(|r| (r.prn, snr(r), r.doppler))
        .collect();
    for r in res.iter_mut().filter(|r| r.detected) {
        let me = snr(r);
        for (prn, s, dop) in &strong {
            if *prn == r.prn || *s < 10.0 * me {
                continue;
            }
            let d = (r.doppler - dop) / 1000.0;
            if (d - d.round()).abs() * 1000.0 <= cfg.bin_hz / 2.0 && d.round().abs() <= 10.0 {
                r.xcorr_of = Some(*prn);
                break;
            }
        }
    }
}

/// Search every PRN in `prns`, `threads` at a time.
pub fn acquire(sig: &Signal, prns: &[u8], cfg: &AcqConfig) -> Vec<AcqResult> {
    let s = Searcher::new(sig, cfg);
    let threads = cfg.threads.max(1);
    let mut out = Vec::new();
    std::thread::scope(|sc| {
        let chunk = prns.len().div_ceil(threads).max(1);
        let hs: Vec<_> = prns
            .chunks(chunk)
            .map(|ps| {
                let s = &s;
                sc.spawn(move || ps.iter().map(|p| s.search(*p)).collect::<Vec<_>>())
            })
            .collect();
        for h in hs {
            out.extend(h.join().unwrap());
        }
    });
    flag_cross_correlation(&mut out, cfg);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blanker_removes_bursts_only() {
        let mut rng = crate::util::Rng::new(1);
        let mut x: Vec<Complex32> = (0..10_000)
            .map(|_| Complex32::new(rng.gauss() as f32 * 100.0, rng.gauss() as f32 * 100.0))
            .collect();
        let clean = x.clone();
        assert_eq!(blank_pulses(&mut x, true), 0);
        assert_eq!(x, clean);
        for k in 500..508 {
            x[k] = Complex32::new(6000.0, -5000.0);
        }
        assert_eq!(blank_pulses(&mut x, true), 8);
        assert_eq!(x[503], Complex32::new(0.0, 0.0));
    }

    #[test]
    fn gamma_tail_matches_closed_forms() {
        // k = 1 is the exponential distribution
        for x in [0.1, 1.0, 5.0, 20.0] {
            assert!((gamma_q(1, x) - (-x).exp()).abs() < 1e-14);
        }
        // k = 2: exp(-x)(1 + x)
        assert!((gamma_q(2, 3.0) - (-3.0f64).exp() * 4.0).abs() < 1e-14);
        let g = gamma_q_inv(10, 1e-9);
        assert!((gamma_q(10, g) / 1e-9 - 1.0).abs() < 1e-6);
        assert!(g > 30.0 && g < 45.0, "{g}");
    }
}
