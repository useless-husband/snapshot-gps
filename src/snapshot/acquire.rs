//! Snapshot acquisition: which satellites to look for, where in frequency,
//! and the code phase of each one that is present.
//!
//! The coarse position and time plus broadcast ephemerides say which
//! satellites are above the horizon and roughly what Doppler each has, so
//! only a few frequency bins per satellite are searched (SnapperGPS does the
//! same). The front end's own frequency error is a per-device constant,
//! measured once by [`calibrate`] with a wide search.
//!
//! Each millisecond is correlated coherently and the milliseconds are summed
//! non-coherently, so a navigation-bit flip inside the snapshot costs
//! nothing. The detector is a CFAR test of peak / mean power.

use super::capture::Snapshot;
use super::corr::Correlate;
use super::ctn::{predicted_doppler, CodeObs, CtnConfig};
use crate::acq::gamma_q_inv;
use crate::coords::Vec3;
use crate::ephem::Ephemeris;

/// One ephemeris per PRN: healthy, and with the reference time closest to
/// `t` (within 4 h). Sorted by PRN.
pub fn select_ephemerides(all: &[Ephemeris], t: f64) -> Vec<Ephemeris> {
    let mut out: Vec<Ephemeris> = Vec::new();
    for prn in 1..=32u8 {
        let best = all
            .iter()
            .filter(|e| e.prn == prn && e.health == 0)
            .map(|e| (crate::consts::wrap_week(t - e.toe).abs(), e))
            .filter(|(d, _)| *d <= 4.0 * 3600.0)
            .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        if let Some((_, e)) = best {
            out.push(e.clone());
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Candidate {
    pub prn: u8,
    pub el_deg: f64,
    pub az_deg: f64,
    /// Predicted Doppler for a static receiver, Hz (front-end error not included).
    pub doppler_hz: f64,
}

/// Satellites above `mask_deg` seen from `prior` at time `t`, in PRN order.
pub fn candidates(ephs: &[Ephemeris], t: f64, prior: Vec3, mask_deg: f64) -> Vec<Candidate> {
    let cfg = CtnConfig {
        tropo: false,
        ..CtnConfig::default()
    };
    ephs.iter()
        .filter_map(|e| {
            let (d, g) = predicted_doppler(e, prior, t, &cfg);
            (g.el.to_degrees() > mask_deg).then(|| Candidate {
                prn: e.prn,
                el_deg: g.el.to_degrees(),
                az_deg: g.az.to_degrees(),
                doppler_hz: d,
            })
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct AcqSettings {
    /// Frequency bins per satellite (odd), centred on the prediction.
    pub bins: usize,
    pub bin_hz: f64,
    /// Front-end frequency error, Hz (added to every prediction).
    pub fe_offset_hz: f64,
    /// False-alarm probability per satellite search.
    pub pfa: f64,
    pub mask_deg: f64,
}

impl Default for AcqSettings {
    fn default() -> Self {
        Self {
            bins: 3,
            bin_hz: 250.0,
            fe_offset_hz: 0.0,
            pfa: 1e-3,
            mask_deg: 5.0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Detection {
    pub prn: u8,
    /// Searched frequency of the winning bin (includes the front-end error).
    pub freq_hz: f64,
    /// Peak sample index and interpolated code phase (samples, 0..S).
    pub peak: usize,
    pub code_phase: f64,
    /// Peak power / mean power of the winning bin, and the threshold.
    pub metric: f64,
    pub threshold: f64,
    pub detected: bool,
    pub el_deg: f64,
}

/// CFAR threshold on peak / mean for `chunks` non-coherent milliseconds and
/// `cells` searched cells: the noise-only power of one cell is
/// Gamma(chunks, mean / chunks).
pub fn threshold(chunks: usize, cells: usize, pfa: f64) -> f64 {
    gamma_q_inv(chunks, pfa / cells as f64) / chunks as f64
}

/// Sub-sample peak position from three powers around the peak, assuming a
/// triangular correlation amplitude (exact for an ideal triangle of any
/// width when all three points lie on it). Returns the offset in -0.5..0.5.
pub fn interpolate(pm: f64, p0: f64, pp: f64) -> f64 {
    let (am, a0, ap) = (pm.sqrt(), p0.sqrt(), pp.sqrt());
    let den = a0 - am.min(ap);
    if den <= 0.0 {
        return 0.0;
    }
    ((ap - am) / (2.0 * den)).clamp(-0.5, 0.5)
}

/// Peak index (first maximum), its value and the sum of a power grid.
pub fn peak_of(p: &[f64]) -> (usize, f64, f64) {
    let mut k = 0;
    let mut sum = 0.0;
    for (i, v) in p.iter().enumerate() {
        sum += v;
        if *v > p[k] {
            k = i;
        }
    }
    (k, p[k], sum)
}

/// Search one satellite over `bins` frequencies centred on `centre_hz`.
pub fn acquire_prn(snap: &Snapshot, corr: &dyn Correlate, prn: u8, centre_hz: f64, s: &AcqSettings) -> Detection {
    let spm = snap.samples_per_ms();
    let chunks = snap.n_ms();
    let half = (s.bins as f64 - 1.0) / 2.0;
    let mut best: Option<(f64, Vec<f64>, usize, f64, f64)> = None;
    for b in 0..s.bins {
        let f = centre_hz + (b as f64 - half) * s.bin_hz;
        let p = corr.power(snap, prn, f);
        let (k, v, sum) = peak_of(&p);
        if best.as_ref().is_none_or(|x| v > x.3) {
            best = Some((f, p, k, v, sum));
        }
    }
    let (f, p, k, v, sum) = best.expect("at least one bin");
    let mean = sum / spm as f64;
    let metric = if mean > 0.0 { v / mean } else { 0.0 };
    let thr = threshold(chunks, spm * s.bins, s.pfa);
    let d = interpolate(p[(k + spm - 1) % spm], v, p[(k + 1) % spm]);
    Detection {
        prn,
        freq_hz: f,
        peak: k,
        code_phase: (k as f64 + d).rem_euclid(spm as f64),
        metric,
        threshold: thr,
        detected: metric > thr,
        el_deg: 0.0,
    }
}

/// Search every candidate around its predicted Doppler.
pub fn acquire(snap: &Snapshot, corr: &dyn Correlate, cands: &[Candidate], s: &AcqSettings) -> Vec<Detection> {
    cands
        .iter()
        .map(|c| {
            let mut d = acquire_prn(snap, corr, c.prn, c.doppler_hz + s.fe_offset_hz, s);
            d.el_deg = c.el_deg;
            d
        })
        .collect()
}

/// Sample offset of the measurement epoch from the first sample: the middle
/// of the snapshot (start of the middle millisecond for an odd count). The
/// non-coherent peak is an average over the snapshot, so its middle is where
/// code Doppler and sample-clock drift bias it least.
pub fn epoch_offset(snap: &Snapshot) -> f64 {
    snap.samples_per_ms() as f64 * (snap.n_ms() as f64 - 1.0) / 2.0
}

/// Code phase -> sub-millisecond satellite time at the epoch.
pub fn to_obs(snap: &Snapshot, d: &Detection) -> CodeObs {
    let spm = snap.samples_per_ms() as f64;
    let frac = (epoch_offset(snap) - d.code_phase).rem_euclid(spm);
    CodeObs {
        prn: d.prn,
        phi: frac / snap.fs,
        metric: d.metric,
    }
}

/// Measure the front end's frequency error from one snapshot: search
/// +-`span_hz` around each candidate's predicted Doppler in 500 Hz steps,
/// refine the detected ones in 25 Hz steps, and return the median of
/// (measured - predicted) with the detections used.
pub fn calibrate(
    snap: &Snapshot,
    corr: &dyn Correlate,
    cands: &[Candidate],
    span_hz: f64,
) -> Option<(f64, Vec<(u8, f64)>)> {
    let coarse = AcqSettings {
        bins: 2 * (span_hz / 500.0).round() as usize + 1,
        bin_hz: 500.0,
        pfa: 1e-4,
        ..AcqSettings::default()
    };
    let mut offs = Vec::new();
    for c in cands {
        let d = acquire_prn(snap, corr, c.prn, c.doppler_hz, &coarse);
        if !d.detected {
            continue;
        }
        let fine = AcqSettings {
            bins: 25,
            bin_hz: 25.0,
            ..coarse.clone()
        };
        let d2 = acquire_prn(snap, corr, c.prn, d.freq_hz, &fine);
        offs.push((c.prn, d2.freq_hz - c.doppler_hz));
    }
    if offs.len() < 3 {
        return None;
    }
    let mut v: Vec<f64> = offs.iter().map(|o| o.1).collect();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = if v.len() % 2 == 1 {
        v[v.len() / 2]
    } else {
        0.5 * (v[v.len() / 2 - 1] + v[v.len() / 2])
    };
    Some((med, offs))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolation_is_exact_on_a_triangle() {
        for &delta in &[-0.49, -0.3, -0.1, 0.0, 0.2, 0.45] {
            let w = 3.91; // samples per chip at 4 MS/s
            let tri = |x: f64| (1.0 - (x - delta).abs() / w).max(0.0);
            let p = |x: f64| tri(x) * tri(x) * 1000.0;
            let est = interpolate(p(-1.0), p(0.0), p(1.0));
            assert!((est - delta).abs() < 1e-12, "{delta} -> {est}");
        }
        assert_eq!(interpolate(1.0, 1.0, 1.0), 0.0);
    }

    #[test]
    fn threshold_matches_exponential_case() {
        // one chunk: noise power is exponential, P(x > T) = exp(-T)
        let t = threshold(1, 12_000, 1e-3);
        assert!((t - (12_000.0f64 / 1e-3).ln()).abs() < 1e-6);
        // more chunks average the noise down: lower threshold
        let (t4, t12) = (threshold(4, 12_000, 1e-3), threshold(12, 12_000, 1e-3));
        assert!(t > t4 && t4 > t12 && t12 > 1.0, "{t} {t4} {t12}");
    }

    #[test]
    fn epoch_is_the_middle() {
        let s = Snapshot::from_samples(4e6, 0, vec![Default::default(); 12 * 4000], true);
        assert_eq!(epoch_offset(&s), 22_000.0);
        let d = Detection {
            prn: 1,
            freq_hz: 0.0,
            peak: 1000,
            code_phase: 1000.25,
            metric: 10.0,
            threshold: 1.0,
            detected: true,
            el_deg: 0.0,
        };
        // 22000 - 1000.25 = 20999.75 = 5 * 4000 + 999.75 samples
        assert!((to_obs(&s, &d).phi - 999.75 / 4e6).abs() < 1e-15);
    }
}
