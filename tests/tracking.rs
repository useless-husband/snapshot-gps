//! Tracking on synthetic signals: lock, C/N0 estimate and code-phase error
//! against the generator's exact signal timing, across a noise sweep.

mod common;
use common::*;
use softgps::consts::{C, CHIP_RATE};
use softgps::track::{track, TrackConfig, TrackStart};

#[test]
fn tracking_lock_and_accuracy_across_cn0() {
    let fs = 2.048e6;
    let seconds = 4.0;
    let mut report = Vec::new();
    for (cn0, seed) in [(45.0, 201u64), (40.0, 202), (35.0, 203), (33.0, 204)] {
        let cfg = config(fe_iq8(fs), seconds, 1, cn0, seed);
        let (sig, truth) = generate(&cfg);
        let t = &truth[0];
        // hand over from "acquisition" with realistic errors: 100 Hz and a
        // quarter chip, the worst case the acquisition test allows
        let samples_to_epoch = (1023.0 - t.code_phase) / 1023.0 * 1e-3 * fs;
        let start = TrackStart {
            prn: t.prn,
            sample: (samples_to_epoch + 0.25 * fs / CHIP_RATE).round() as usize,
            doppler: t.doppler + 100.0,
        };
        let tr = track(&sig, start, &TrackConfig::default());
        let ep = &tr.epochs;
        assert!(ep.len() as f64 > (seconds - 0.1) * 1000.0);
        let after = &ep[1000..];
        let locked = after.iter().filter(|e| e.locked).count() as f64 / after.len() as f64;
        let cn0_est = after.iter().map(|e| e.cn0 as f64).sum::<f64>() / after.len() as f64;
        // code-phase error: true satellite time at the start of each tracked
        // code period should be a whole millisecond
        let errs: Vec<f64> = after
            .iter()
            .step_by(50)
            .map(|e| {
                let tsv = cfg.true_t_sv(0, e.sample) * 1000.0;
                let mut d = tsv - tsv.round();
                if d > 0.5 {
                    d -= 1.0;
                }
                d * 1e-3 * C
            })
            .collect();
        let mean = errs.iter().sum::<f64>() / errs.len() as f64;
        let rms = (errs.iter().map(|x| x * x).sum::<f64>() / errs.len() as f64).sqrt();
        let cos2 = after.iter().map(|e| e.cos2phi as f64).sum::<f64>() / after.len() as f64;
        let pll_rms =
            (after.iter().map(|e| (e.pll_disc as f64).powi(2)).sum::<f64>() / after.len() as f64).sqrt() * 360.0;
        eprintln!("{cn0} dB-Hz: locked {:.1}%, C/N0 est {cn0_est:.1}, cos2phi {cos2:.2}, PLL disc rms {pll_rms:.1} deg, code error mean {mean:+.2} m rms {rms:.2} m", locked * 100.0);
        report.push(format!(
            "{cn0} dB-Hz: locked {:.1}%, C/N0 est {cn0_est:.1}, code error mean {mean:+.2} m rms {rms:.2} m",
            locked * 100.0
        ));
        // 33 dB-Hz is near the 1 ms Costas PLL threshold (3-sigma jitter of a
        // 15 Hz loop reaches the 15 degree rule of thumb around 31-32 dB-Hz)
        let need = if cn0 >= 35.0 { 0.95 } else { 0.8 };
        assert!(
            locked > need,
            "seed {seed}: {cn0} dB-Hz locked only {:.1}%",
            locked * 100.0
        );
        let tol = if cn0 >= 35.0 { 1.0 } else { 2.0 };
        assert!(
            (cn0_est - cn0).abs() < tol,
            "seed {seed}: C/N0 estimate {cn0_est:.1} vs {cn0}"
        );
        // DLL noise grows as C/N0 drops; ~1.3 m (1 sigma) at 45 dB-Hz with Bn = 1 Hz
        let max_rms = match cn0 as i32 {
            45 => 2.5,
            40 => 4.0,
            35 => 7.0,
            _ => 12.0,
        };
        assert!(rms < max_rms, "seed {seed}: {cn0} dB-Hz code error rms {rms:.2} m");
        assert!(mean.abs() < max_rms / 2.0, "seed {seed}: code bias {mean:.2} m");
    }
    eprintln!("{}", report.join("\n"));
}

/// Far below the tracking threshold the channel must report loss of lock
/// instead of producing measurements.
#[test]
fn hopeless_signal_is_dropped() {
    let fs = 2.048e6;
    let cfg = config(fe_iq8(fs), 2.5, 1, 15.0, 301);
    let (sig, truth) = generate(&cfg);
    let t = &truth[0];
    let start = TrackStart {
        prn: t.prn,
        sample: ((1023.0 - t.code_phase) / 1023.0 * 1e-3 * fs).round() as usize,
        doppler: t.doppler,
    };
    let tr = track(&sig, start, &TrackConfig::default());
    let locked = tr.epochs.iter().filter(|e| e.locked).count();
    assert!(
        locked < tr.epochs.len() / 10,
        "{locked} of {} locked at 15 dB-Hz",
        tr.epochs.len()
    );
}
