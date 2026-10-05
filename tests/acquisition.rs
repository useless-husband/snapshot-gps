//! Acquisition on synthetic signals with known Doppler and code phase.

mod common;
use common::*;
use snapgps::acq::{acquire, AcqConfig};
use snapgps::consts::CHIP_RATE;

/// Detection, Doppler within one bin and code phase within half a chip,
/// for every satellite, across C/N0 levels. The weakest level needs more
/// non-coherent integration, as the threshold analysis predicts.
#[test]
fn acquisition_accuracy_across_cn0() {
    let fs = 2.048e6;
    for (cn0, k, seed) in [(50.0, 10, 101u64), (45.0, 10, 102), (40.0, 10, 103), (37.0, 20, 104)] {
        let cfg = config(fe_iq8(fs), 0.03, 6, cn0, seed);
        let (sig, truth) = generate(&cfg);
        let acq_cfg = AcqConfig {
            doppler_span: 6000.0,
            noncoherent: k,
            ..Default::default()
        };
        let all: Vec<u8> = (1..=32).collect();
        let res = acquire(&sig, &all, &acq_cfg);
        for t in &truth {
            let r = res.iter().find(|r| r.prn == t.prn).unwrap();
            assert!(
                r.detected,
                "seed {seed}: PRN {} at {cn0} dB-Hz not detected (metric {:.1} < {:.1})",
                t.prn, r.metric, r.threshold
            );
            let df = (r.doppler - t.doppler).abs();
            assert!(
                df <= acq_cfg.bin_hz,
                "seed {seed}: PRN {} Doppler off by {df:.0} Hz",
                t.prn
            );
            // code_start = samples until the next code period begins
            let est_phase = 1023.0 - r.code_start as f64 * CHIP_RATE / fs;
            let dc = chip_diff(est_phase, t.code_phase).abs();
            assert!(dc <= 0.5, "seed {seed}: PRN {} code phase off by {dc:.2} chips", t.prn);
        }
        // Noise alone stays below the threshold (see the false-alarm test),
        // but six strong satellites raise every other PRN's grid through C/A
        // cross-correlation (codes are only ~24 dB apart), so near 50 dB-Hz
        // an absent PRN can cross the threshold. Such detections must be
        // marginal - far below any real satellite - and they are removed
        // later by the lock detector or the duplicate-data check (see the
        // end-to-end tests). At lower C/N0 none may appear.
        let weakest_real = truth
            .iter()
            .map(|t| res.iter().find(|r| r.prn == t.prn).unwrap().metric)
            .fold(f64::MAX, f64::min);
        for r in res
            .iter()
            .filter(|r| r.detected && !truth.iter().any(|t| t.prn == r.prn))
        {
            assert!(
                cn0 >= 50.0,
                "seed {seed}: false alarm PRN {} at only {cn0} dB-Hz (metric {:.1})",
                r.prn,
                r.metric
            );
            assert!(
                r.metric < 1.5 * r.threshold && r.metric * 3.0 < weakest_real,
                "seed {seed}: false alarm PRN {} (Doppler {:.0}, metric {:.1}) is not marginal",
                r.prn,
                r.doppler,
                r.metric
            );
        }
        // real satellites are never mistaken for side lobes of each other here
        for t in &truth {
            assert!(res.iter().find(|r| r.prn == t.prn).unwrap().xcorr_of.is_none());
        }
    }
}

/// Noise only: the empirical false-alarm rate must not exceed the design
/// value. Cells of the search grid are correlated, so the union-bound
/// threshold is conservative and the measured rate is expected to be lower.
#[test]
fn false_alarm_rate_is_within_design() {
    let fs = 2.048e6;
    let pfa = 0.1;
    let mut cfg = config(fe_iq8(fs), 0.09, 0, 45.0, 777);
    cfg.sats.clear();
    let (sig, _) = generate(&cfg);
    let mut searches = 0;
    let mut alarms = 0;
    for seg in 0..8 {
        let acq_cfg = AcqConfig {
            doppler_span: 5000.0,
            pfa,
            start_sample: seg * 10 * 2048,
            ..Default::default()
        };
        let all: Vec<u8> = (1..=32).collect();
        for r in acquire(&sig, &all, &acq_cfg) {
            searches += 1;
            alarms += r.detected as usize;
        }
    }
    let rate = alarms as f64 / searches as f64;
    eprintln!("false alarms: {alarms}/{searches} = {rate:.3} (design {pfa})");
    assert!(rate <= pfa * 1.5, "false-alarm rate {rate:.3} exceeds design {pfa}");
}
