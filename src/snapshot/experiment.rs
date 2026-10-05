//! The snapshot experiment: many snapshots cut from the real recording,
//! each solved on its own, compared with the full receiver.
//!
//! Ground truth comes from the full receiver (`snapshot-gps run`, written to
//! `out/real/fixes.csv`): its mean position over 100 s, and the true GPS time
//! of every sample (receiver clock minus its solved clock bias, fitted with a
//! straight line). The GNSS-SDR track shipped with the recording is a second,
//! horizontal-only reference.

use super::acquire::{epoch_offset, AcqSettings};
use super::capture::Snapshot;
use super::corr::{Correlate, FloatCorrelator, HwModel};
use super::ctn::CtnConfig;
use super::process;
use crate::consts::C;
use crate::coords::{ecef_to_enu, ecef_to_geodetic, geodetic_to_ecef, norm, sub, Geodetic, Vec3};
use crate::ephem::Ephemeris;
use crate::io::Signal;
use crate::util::Rng;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Reference {
    /// Mean of the full receiver's fixes.
    pub full: Vec3,
    /// GNSS-SDR reference point (horizontal; height taken from `full`).
    pub gnss_sdr: Vec3,
    /// true GPS time = a + b * sample
    pub a: f64,
    pub b: f64,
    /// RMS of the straight-line fit of the true time, s.
    pub fit_rms_s: f64,
    pub n_fixes: usize,
}

impl Reference {
    /// Read `fixes.csv` written by `snapshot-gps run`.
    pub fn load(fixes_csv: &Path, gnss_sdr_lat_lon: (f64, f64)) -> Result<Self, String> {
        let text = std::fs::read_to_string(fixes_csv).map_err(|e| format!("{}: {e}", fixes_csv.display()))?;
        let mut lines = text.lines();
        let head: Vec<&str> = lines.next().ok_or("empty fixes.csv")?.split(',').collect();
        let col = |name: &str| {
            head.iter()
                .position(|h| *h == name)
                .ok_or(format!("fixes.csv has no column {name} (re-run `make real`)"))
        };
        let (ct, cx, cb, cs) = (col("t_rcv_sow")?, col("x")?, col("clock_bias_m")?, col("sample")?);
        let mut pts = Vec::new();
        let mut sum = [0.0; 3];
        for l in lines {
            let v: Vec<f64> = l.split(',').map(|s| s.parse::<f64>().unwrap_or(f64::NAN)).collect();
            if v.len() < head.len() {
                continue;
            }
            for k in 0..3 {
                sum[k] += v[cx + k];
            }
            // receiver clock minus its bias = GPS time
            pts.push((v[cs], v[ct] - v[cb] / C));
        }
        let n = pts.len();
        if n < 10 {
            return Err("too few fixes in fixes.csv".into());
        }
        let full = [sum[0] / n as f64, sum[1] / n as f64, sum[2] / n as f64];
        // straight line, centred for precision
        let mx = pts.iter().map(|p| p.0).sum::<f64>() / n as f64;
        let my = pts.iter().map(|p| p.1).sum::<f64>() / n as f64;
        let (mut sxy, mut sxx) = (0.0, 0.0);
        for p in &pts {
            sxy += (p.0 - mx) * (p.1 - my);
            sxx += (p.0 - mx) * (p.0 - mx);
        }
        let b = sxy / sxx;
        let a = my - b * mx;
        let fit_rms_s = (pts.iter().map(|p| (p.1 - a - b * p.0).powi(2)).sum::<f64>() / n as f64).sqrt();
        let g = ecef_to_geodetic(full);
        let gnss_sdr = geodetic_to_ecef(Geodetic::from_deg(gnss_sdr_lat_lon.0, gnss_sdr_lat_lon.1, g.h));
        Ok(Self {
            full,
            gnss_sdr,
            a,
            b,
            fit_rms_s,
            n_fixes: n,
        })
    }

    pub fn true_time(&self, sample: f64) -> f64 {
        self.a + self.b * sample
    }
}

/// A prior `dist_m` from `truth` in a horizontal direction `az` (radians
/// from north), at height 0: a coarse position such as a city centre.
pub fn displaced_prior(truth: Vec3, dist_m: f64, az: f64) -> Vec3 {
    let g = ecef_to_geodetic(truth);
    let m = crate::coords::enu_matrix(g);
    let (e, n) = (dist_m * az.sin(), dist_m * az.cos());
    let p = [
        truth[0] + e * m[0][0] + n * m[1][0],
        truth[1] + e * m[0][1] + n * m[1][1],
        truth[2] + e * m[0][2] + n * m[1][2],
    ];
    let mut gp = ecef_to_geodetic(p);
    gp.h = 0.0;
    geodetic_to_ecef(gp)
}

#[derive(Clone, Debug)]
pub struct Case {
    pub name: String,
    pub ms: usize,
    pub one_bit: bool,
    /// Use the accelerator's bit-exact model instead of the float correlator.
    pub hw: bool,
    pub prior_km: f64,
    pub time_err_s: f64,
    pub max_sats: Option<usize>,
    /// Override the number of frequency bins per satellite.
    pub bins: Option<usize>,
}

#[derive(Clone, Debug)]
pub struct Row {
    pub case: String,
    pub start_s: f64,
    pub candidates: usize,
    pub detected: usize,
    pub used: usize,
    pub ok: bool,
    /// East and north of the fix relative to the full receiver, m.
    pub east: f64,
    pub north: f64,
    pub err_h: f64,
    pub err_3d: f64,
    pub err_h_sdr: f64,
    pub dt_err_ms: f64,
    pub hdop: f64,
    pub rms: f64,
    pub dropped: String,
    pub prns: String,
}

pub struct Setup<'a> {
    pub sig: &'a Signal,
    pub ephs: &'a [Ephemeris],
    pub reference: &'a Reference,
    pub acq: AcqSettings,
    pub ctn: CtnConfig,
    pub starts_s: Vec<f64>,
    pub seed: u64,
}

/// Run one case over every start time; `threads` workers.
pub fn run_case(s: &Setup, case: &Case, threads: usize) -> Vec<Row> {
    let spm = (s.sig.fe.fs / 1000.0).round() as usize;
    let float = FloatCorrelator::new(spm);
    let hw = HwModel::new(spm);
    let corr: &dyn Correlate = if case.hw { &hw } else { &float };
    let idx: Vec<usize> = (0..s.starts_s.len()).collect();
    let mut rows: Vec<(usize, Row)> = Vec::new();
    std::thread::scope(|sc| {
        let handles: Vec<_> = idx
            .chunks(idx.len().div_ceil(threads.max(1)))
            .map(|part| {
                let part = part.to_vec();
                sc.spawn(move || {
                    part.iter()
                        .filter_map(|&i| one(s, case, corr, i).map(|r| (i, r)))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        for h in handles {
            rows.extend(h.join().expect("worker panicked"));
        }
    });
    rows.sort_by_key(|r| r.0);
    rows.into_iter().map(|r| r.1).collect()
}

fn one(s: &Setup, case: &Case, corr: &dyn Correlate, i: usize) -> Option<Row> {
    let start_s = s.starts_s[i];
    let start = (start_s * s.sig.fe.fs).round() as usize;
    let snap = Snapshot::capture(s.sig, start, case.ms, case.one_bit)?;
    let n_epoch = start as f64 + epoch_offset(&snap);
    let t_true = s.reference.true_time(n_epoch);
    // per-snapshot randomness, independent of the case's other settings
    let mut rng = Rng::new(s.seed ^ (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let az = rng.uniform() * 2.0 * std::f64::consts::PI;
    let sign = if rng.uniform() < 0.5 { -1.0 } else { 1.0 };
    let prior = displaced_prior(s.reference.full, case.prior_km * 1e3, az);
    let t_c = t_true + sign * case.time_err_s;
    let mut acq = s.acq.clone();
    if let Some(b) = case.bins {
        acq.bins = b;
    }
    let r = process(&snap, corr, s.ephs, t_c, prior, &acq, &s.ctn, case.max_sats);
    let detected = r.detections.iter().filter(|d| d.detected).count();
    let mut row = Row {
        case: case.name.clone(),
        start_s,
        candidates: r.candidates.len(),
        detected,
        used: 0,
        ok: false,
        east: f64::NAN,
        north: f64::NAN,
        err_h: f64::NAN,
        err_3d: f64::NAN,
        err_h_sdr: f64::NAN,
        dt_err_ms: f64::NAN,
        hdop: f64::NAN,
        rms: f64::NAN,
        dropped: String::new(),
        prns: String::new(),
    };
    if let Some(f) = &r.fix {
        let e = ecef_to_enu(f.pos, s.reference.full);
        let e2 = ecef_to_enu(f.pos, s.reference.gnss_sdr);
        row.used = f.prns.len();
        row.ok = f.ok;
        row.east = e[0];
        row.north = e[1];
        row.err_h = (e[0] * e[0] + e[1] * e[1]).sqrt();
        row.err_3d = norm(sub(f.pos, s.reference.full));
        row.err_h_sdr = (e2[0] * e2[0] + e2[1] * e2[1]).sqrt();
        row.dt_err_ms = (t_c + f.dt_s - t_true) * 1e3;
        row.hdop = f.hdop;
        row.rms = f.rms_m;
        row.dropped = join(&f.dropped);
        row.prns = join(&f.prns);
    }
    Some(row)
}

fn join(v: &[u8]) -> String {
    v.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ")
}

/// Statistics of one case. A run "succeeds" if the solver accepted its fix
/// and the fix is within `good_m` horizontally of the full receiver
/// (SnapperGPS's 200 m criterion); an accepted fix further away is a false
/// fix. Percentiles are over accepted fixes.
#[derive(Clone, Debug)]
pub struct Stats {
    pub n: usize,
    pub accepted: usize,
    pub success: usize,
    pub false_fixes: usize,
    pub median_h: f64,
    pub p68_h: f64,
    pub p95_h: f64,
    pub median_3d: f64,
    pub median_h_sdr: f64,
    pub median_dt_ms: f64,
    pub mean_detected: f64,
    pub mean_used: f64,
}

pub fn percentile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let r = p / 100.0 * (sorted.len() - 1) as f64;
    let (lo, hi) = (r.floor() as usize, r.ceil() as usize);
    sorted[lo] + (sorted[hi] - sorted[lo]) * (r - lo as f64)
}

pub fn stats(rows: &[Row], good_m: f64) -> Stats {
    let acc: Vec<&Row> = rows.iter().filter(|r| r.ok).collect();
    let sorted = |f: &dyn Fn(&Row) -> f64| {
        let mut v: Vec<f64> = acc.iter().map(|r| f(r)).collect();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v
    };
    let h = sorted(&|r| r.err_h);
    let n = rows.len().max(1) as f64;
    Stats {
        n: rows.len(),
        accepted: acc.len(),
        success: acc.iter().filter(|r| r.err_h < good_m).count(),
        false_fixes: acc.iter().filter(|r| r.err_h >= good_m).count(),
        median_h: percentile(&h, 50.0),
        p68_h: percentile(&h, 68.0),
        p95_h: percentile(&h, 95.0),
        median_3d: percentile(&sorted(&|r| r.err_3d), 50.0),
        median_h_sdr: percentile(&sorted(&|r| r.err_h_sdr), 50.0),
        median_dt_ms: percentile(&sorted(&|r| r.dt_err_ms.abs()), 50.0),
        mean_detected: rows.iter().map(|r| r.detected as f64).sum::<f64>() / n,
        mean_used: rows.iter().map(|r| r.used as f64).sum::<f64>() / n,
    }
}

pub const CSV_HEADER: &str =
    "case,start_s,candidates,detected,used,ok,east_m,north_m,err_h_m,err_3d_m,err_h_gnss_sdr_m,time_err_ms,hdop,rms_m,dropped,prns";

pub fn csv_row(r: &Row) -> String {
    format!(
        "{},{:.2},{},{},{},{},{:.2},{:.2},{:.2},{:.2},{:.2},{:.4},{:.2},{:.2},{},{}",
        r.case,
        r.start_s,
        r.candidates,
        r.detected,
        r.used,
        r.ok as u8,
        r.east,
        r.north,
        r.err_h,
        r.err_3d,
        r.err_h_sdr,
        r.dt_err_ms,
        r.hdop,
        r.rms,
        r.dropped,
        r.prns
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prior_is_at_the_requested_distance() {
        let truth = geodetic_to_ecef(Geodetic::from_deg(41.27, 1.99, 72.0));
        for az in [0.0, 1.0, 4.0] {
            let p = displaced_prior(truth, 50e3, az);
            let e = ecef_to_enu(p, truth);
            let d = (e[0] * e[0] + e[1] * e[1]).sqrt();
            assert!((d - 50e3).abs() < 300.0, "{d}");
            assert!(ecef_to_geodetic(p).h.abs() < 1e-3);
        }
    }

    #[test]
    fn percentiles() {
        let v = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(percentile(&v, 50.0), 3.0);
        assert_eq!(percentile(&v, 100.0), 5.0);
        assert!((percentile(&v, 68.0) - 3.72).abs() < 1e-12);
        assert!(percentile(&[], 50.0).is_nan());
    }
}
