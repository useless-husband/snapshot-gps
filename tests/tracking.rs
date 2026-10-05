//! Tracking on synthetic signals: lock, C/N0 estimate and code-phase error
//! against the generator's exact signal timing, across a noise sweep.

mod common;
use common::*;
use snapgps::consts::{C, CHIP_RATE};
use snapgps::io::Signal;
use snapgps::synth::{SatTruth, SynthConfig};
use snapgps::track::{track, Epoch, TrackConfig, TrackStart};

const FS: f64 = 2.048e6;

/// Hand over from "acquisition" with the worst errors the acquisition test
/// allows: 100 Hz and a quarter chip.
fn start(t: &SatTruth) -> TrackStart {
    let samples_to_epoch = (1023.0 - t.code_phase) / 1023.0 * 1e-3 * FS;
    TrackStart {
        prn: t.prn,
        sample: (samples_to_epoch + 0.25 * FS / CHIP_RATE).round() as usize,
        doppler: t.doppler + 100.0,
    }
}

/// Code-phase error (m) of each tracked code period: the true satellite time
/// at the start of a tracked period should be a whole millisecond.
fn code_errors(cfg: &SynthConfig, ep: &[Epoch]) -> Vec<f64> {
    ep.iter()
        .step_by(10)
        .map(|e| {
            let v = cfg.true_t_sv(0, e.sample) * 1000.0;
            let mut d = v - v.round();
            if d > 0.5 {
                d -= 1.0;
            }
            d * 1e-3 * C
        })
        .collect()
}

/// Thermal-noise code jitter of a non-coherent early-minus-late DLL
/// (Kaplan & Hegarty eq. 8.62 form), in metres, for this receiver's
/// settings: Bn = 1 Hz, one chip early-late spacing, T = 1 ms.
fn dll_theory_m(cn0_dbhz: f64) -> f64 {
    let cn0 = 10f64.powf(cn0_dbhz / 10.0);
    let (bn, d, t) = (1.0, 1.0, 1e-3);
    let chips = (bn * d / (2.0 * cn0) * (1.0 + 2.0 / ((2.0 - d) * t * cn0))).sqrt();
    chips * C / CHIP_RATE
}

struct Outcome {
    locked: f64,
    cn0_est: f64,
    mean: f64,
    rms: f64,
}

fn run_one(cn0: f64, seed: u64, seconds: f64) -> Outcome {
    let cfg = config(fe_iq8(FS), seconds, 1, cn0, seed);
    let (sig, truth): (Signal, _) = generate(&cfg);
    let tr = track(&sig, start(&truth[0]), &TrackConfig::default());
    // skip pull-in (0.5 s) and the DLL transient from the quarter-chip
    // hand-over error (time constant 1/(4 Bn) = 0.25 s)
    let skip = 1500;
    let expected = (seconds * 1000.0) as usize - skip - 10;
    let after = if tr.epochs.len() > skip {
        &tr.epochs[skip..]
    } else {
        &[][..]
    };
    let locked = after.iter().filter(|e| e.locked).count() as f64 / after.len().max(expected) as f64;
    let n = after.len().max(1) as f64;
    let cn0_est = after.iter().map(|e| e.cn0 as f64).sum::<f64>() / n;
    let errs = code_errors(&cfg, after);
    let m = errs.len().max(1) as f64;
    Outcome {
        locked,
        cn0_est,
        mean: errs.iter().sum::<f64>() / m,
        rms: (errs.iter().map(|x| x * x).sum::<f64>() / m).sqrt(),
    }
}

#[test]
fn tracking_lock_and_accuracy_across_cn0() {
    for cn0 in [45.0, 40.0, 37.0, 35.0] {
        for seed in [1u64, 2] {
            let seed = seed * 100 + cn0 as u64;
            let o = run_one(cn0, seed, 5.0);
            let th = dll_theory_m(cn0);
            eprintln!(
                "{cn0} dB-Hz seed {seed}: locked {:.1}%, C/N0 est {:.1}, code error mean {:+.2} m rms {:.2} m (theory {th:.2} m)",
                o.locked * 100.0,
                o.cn0_est,
                o.mean,
                o.rms
            );
            assert!(
                o.locked > 0.95,
                "seed {seed}: {cn0} dB-Hz locked only {:.1}%",
                o.locked * 100.0
            );
            assert!(
                (o.cn0_est - cn0).abs() < 1.0,
                "seed {seed}: C/N0 estimate {:.1} vs {cn0}",
                o.cn0_est
            );
            // ~350 correlated samples (about 14 independent): allow 1.7x theory
            assert!(
                o.rms < 1.7 * th,
                "seed {seed}: {cn0} dB-Hz code error rms {:.2} m, theory {th:.2} m",
                o.rms
            );
            assert!(o.mean.abs() < th, "seed {seed}: {cn0} dB-Hz code bias {:.2} m", o.mean);
        }
    }
}

/// Lock probability and code noise from 29 to 45 dB-Hz, 8 seeds each. Not
/// part of the normal run (about 30 s); the table in docs/report.md comes
/// from `cargo test --release --test tracking -- --ignored --nocapture`.
#[test]
#[ignore]
fn tracking_threshold_sweep() {
    eprintln!("C/N0  locked runs  median rms (m)  theory (m)");
    for cn0 in [29.0, 31.0, 33.0, 35.0, 37.0, 40.0, 45.0] {
        let mut ok = 0;
        let mut rms = Vec::new();
        for seed in 0..8u64 {
            let o = run_one(cn0, 5000 + seed * 31 + cn0 as u64, 5.0);
            if o.locked > 0.95 {
                ok += 1;
                rms.push(o.rms);
            }
        }
        rms.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let med = rms.get(rms.len() / 2).copied().unwrap_or(f64::NAN);
        eprintln!(
            "{cn0:4.0}  {ok}/8          {med:6.2}          {:6.2}",
            dll_theory_m(cn0)
        );
    }
}

/// Far below the tracking threshold the channel must report loss of lock
/// instead of producing measurements.
#[test]
fn hopeless_signal_is_dropped() {
    let cfg = config(fe_iq8(FS), 2.5, 1, 15.0, 301);
    let (sig, truth) = generate(&cfg);
    let t = &truth[0];
    let s = TrackStart {
        prn: t.prn,
        sample: ((1023.0 - t.code_phase) / 1023.0 * 1e-3 * FS).round() as usize,
        doppler: t.doppler,
    };
    let tr = track(&sig, s, &TrackConfig::default());
    let locked = tr.epochs.iter().filter(|e| e.locked).count();
    assert!(
        locked < tr.epochs.len() / 10,
        "{locked} of {} locked at 15 dB-Hz",
        tr.epochs.len()
    );
}
