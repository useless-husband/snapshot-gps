//! The snapshot receiver on signals and observations with exact truth.
//! Every random choice is seeded; seeds appear in the assertion messages.

mod common;

use common::{rx, START_SOW, WEEK};
use snapgps::consts::C;
use snapgps::coords::{ecef_to_enu, geodetic_to_ecef, norm, sub, Vec3};
use snapgps::ephem::Ephemeris;
use snapgps::io::{FrontEnd, SampleFormat, Signal};
use snapgps::snapshot::acquire::{acquire_prn, epoch_offset, AcqSettings};
use snapgps::snapshot::capture::Snapshot;
use snapgps::snapshot::corr::{Correlate, FloatCorrelator, HwModel};
use snapgps::snapshot::ctn::{self, sat_geom, wrap_ms, CodeObs, CtnConfig, RxFrame, MS};
use snapgps::snapshot::experiment::displaced_prior;
use snapgps::snapshot::process;
use snapgps::synth::{default_iono, visible_constellation, SynthConfig, SynthSat};
use snapgps::util::Rng;

const FS: f64 = 4e6;
const BIAS: f64 = 2.5e-4;

fn horiz(a: Vec3, b: Vec3) -> f64 {
    let e = ecef_to_enu(a, b);
    (e[0] * e[0] + e[1] * e[1]).sqrt()
}

/// Code-phase observations computed from the solver's own signal model.
fn exact_obs(ephs: &[Ephemeris], truth: Vec3, t: f64, cfg: &CtnConfig) -> Vec<CodeObs> {
    ephs.iter()
        .map(|e| {
            let g = sat_geom(e, &RxFrame::new(truth), t, cfg);
            // g.t_sv is ~4e5 s, where one f64 step is ~2 cm of light travel:
            // build phi from small terms instead (the rounding of t_frac is
            // common to all satellites)
            let t_frac = t - (t / MS).floor() * MS;
            CodeObs {
                prn: e.prn,
                phi: (t_frac - (g.range + g.atm) / C + g.clk).rem_euclid(MS),
                metric: 10.0 + e.prn as f64,
            }
        })
        .collect()
}

fn cfg() -> CtnConfig {
    CtnConfig {
        iono: Some(default_iono()),
        ..CtnConfig::default()
    }
}

#[test]
fn ctn_recovers_position_and_time_from_exact_code_phases() {
    let truth = geodetic_to_ecef(rx());
    let ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    let refs: Vec<&Ephemeris> = ephs.iter().collect();
    let t = START_SOW + 0.123_456;
    let obs = exact_obs(&ephs, truth, t, &cfg());
    let seed = 99;
    let mut rng = Rng::new(seed);
    for trial in 0..25 {
        let km = 150.0 * rng.uniform();
        let dt = 120.0 * (rng.uniform() - 0.5);
        let prior = displaced_prior(truth, km * 1e3, rng.uniform() * 6.3);
        let f = ctn::solve(&obs, &refs, t + dt, prior, &cfg()).expect("solves");
        let err = norm(sub(f.pos, truth));
        let terr = t + dt + f.dt_s - t;
        assert!(
            f.ok && f.dropped.is_empty(),
            "seed {seed} trial {trial}: {km:.0} km {dt:.1} s rejected: rms {} err {} dropped {:?} dt {}",
            f.rms_m,
            norm(sub(f.pos, truth)),
            f.dropped,
            f.dt_s
        );
        assert!(
            err < 1e-3,
            "seed {seed} trial {trial}: {km:.0} km, {dt:.1} s -> {err} m"
        );
        assert!(terr.abs() < 1e-6, "seed {seed} trial {trial}: time error {terr} s");
        assert!(f.rms_m < 1e-3);
    }
}

#[test]
fn ctn_drops_a_wrong_code_phase() {
    let truth = geodetic_to_ecef(rx());
    let ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    assert!(ephs.len() >= 7, "need 7 satellites for this test");
    let refs: Vec<&Ephemeris> = ephs.iter().collect();
    let t = START_SOW + 3.0;
    for bad in [0, 3] {
        let mut obs = exact_obs(&ephs, truth, t, &cfg());
        // a false peak 0.3 ms (90 km) away; for bad = 0 it is also the
        // strongest, so the reference satellite itself must be replaced
        obs[bad].phi = (obs[bad].phi + 0.3e-3).rem_euclid(MS);
        obs[bad].metric = 100.0;
        let prior = displaced_prior(truth, 20e3, 1.0);
        let f = ctn::solve(&obs, &refs, t + 4.0, prior, &cfg()).expect("solves");
        assert!(f.ok, "bad sat {bad}");
        assert_eq!(f.dropped, vec![ephs[bad].prn]);
        assert!(norm(sub(f.pos, truth)) < 1e-3);
    }
}

#[test]
fn sat_geom_agrees_with_the_signal_generator() {
    // The generator computes the light time independently, in an inertial
    // frame with exact orbit evaluations (src/synth.rs); with the atmosphere
    // switched off in both, the transmit times must agree to a millimetre.
    let (sig_cfg, ephs) = {
        let (_, sc) = synthetic(45.0, 3);
        let ephs: Vec<Ephemeris> = sc.sats.iter().map(|s| s.eph.clone()).collect();
        (
            SynthConfig {
                iono: None,
                tropo: false,
                ..sc
            },
            ephs,
        )
    };
    let truth = geodetic_to_ecef(rx());
    let no_atm = CtnConfig {
        iono: None,
        tropo: false,
        ..CtnConfig::default()
    };
    for n in [0.0, 30_000.0] {
        let t = true_time(n);
        for (i, e) in ephs.iter().enumerate() {
            let g = sat_geom(e, &RxFrame::new(truth), t, &no_atm);
            let d = (g.t_sv - sig_cfg.true_t_sv(i, n)) * C;
            assert!(d.abs() < 1e-3, "PRN {} at sample {n}: {d} m", e.prn);
        }
    }
}

#[test]
fn ctn_needs_five_satellites() {
    let truth = geodetic_to_ecef(rx());
    let ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    let refs: Vec<&Ephemeris> = ephs.iter().take(4).collect();
    let obs = exact_obs(&ephs[..4], truth, START_SOW, &cfg());
    assert!(ctn::solve(&obs, &refs, START_SOW, truth, &cfg()).is_none());
}

#[test]
fn whole_milliseconds_differ_between_satellites() {
    // the test above would be trivial if every satellite had the same
    // whole-millisecond count; check it does not
    let truth = geodetic_to_ecef(rx());
    let ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    let t = START_SOW;
    let ms: Vec<i64> = ephs
        .iter()
        .map(|e| ((t - sat_geom(e, &RxFrame::new(truth), t, &cfg()).t_sv) / MS).floor() as i64)
        .collect();
    let spread = ms.iter().max().unwrap() - ms.iter().min().unwrap();
    assert!(spread >= 5, "flight times span only {spread} ms");
    assert!(wrap_ms(0.9e-3).abs() < 0.5e-3);
}

/// A 14 ms synthetic recording at 4 MS/s with exact truth.
fn synthetic(cn0: f64, seed: u64) -> (Signal, SynthConfig) {
    let mut ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    ephs.truncate(8);
    let cfg = SynthConfig {
        fe: FrontEnd {
            format: SampleFormat::I8Iq,
            fs: FS,
            f_if: 0.0,
        },
        duration: 0.014,
        start_sow: START_SOW,
        week: WEEK,
        rx: rx(),
        clock_bias: BIAS,
        clock_drift: 0.0,
        noise_sigma: 12.0,
        seed,
        iono: Some(default_iono()),
        tropo: true,
        sats: ephs.into_iter().map(|eph| SynthSat { eph, cn0 }).collect(),
    };
    let (bytes, _) = cfg.generate_bytes(2);
    (Signal::from_bytes(bytes, cfg.fe), cfg)
}

fn true_time(sample: f64) -> f64 {
    START_SOW + sample / FS - BIAS
}

#[test]
fn synthetic_snapshots_give_fixes_with_both_correlators() {
    let truth = geodetic_to_ecef(rx());
    for seed in [1u64, 2] {
        let (sig, sc) = synthetic(45.0, seed);
        let ephs: Vec<Ephemeris> = sc.sats.iter().map(|s| s.eph.clone()).collect();
        for (ms, one_bit) in [(12, true), (12, false), (4, true)] {
            let snap = Snapshot::capture(&sig, 4000, ms, one_bit).unwrap();
            let n_ep = 4000.0 + epoch_offset(&snap);
            let t_c = true_time(n_ep) + 7.0;
            let prior = displaced_prior(truth, 40e3, 2.0);
            let float = FloatCorrelator::new(4000);
            let hw = HwModel::new(4000);
            let corrs: Vec<(&str, &dyn Correlate)> = if one_bit {
                vec![("float", &float), ("hw", &hw)]
            } else {
                vec![("float", &float)]
            };
            for (name, corr) in corrs {
                let r = process(&snap, corr, &ephs, t_c, prior, &AcqSettings::default(), &cfg(), None);
                let found = r.detections.iter().filter(|d| d.detected).count();
                assert_eq!(found, 8, "seed {seed} {ms} ms {name}: found {found}");
                // every code phase within 0.3 samples (22 m) of the truth
                for o in &r.obs {
                    let idx = sc.sats.iter().position(|s| s.eph.prn == o.prn).unwrap();
                    let phi_true = sc.true_t_sv(idx, n_ep).rem_euclid(MS);
                    let err_m = wrap_ms(o.phi - phi_true) * C;
                    assert!(
                        err_m.abs() < 22.5,
                        "seed {seed} {ms} ms {name} PRN {}: {err_m:.1} m",
                        o.prn
                    );
                }
                let f = r.fix.expect("fix");
                let e = horiz(f.pos, truth);
                assert!(f.ok, "seed {seed} {ms} ms {name}: rejected");
                assert!(e < 25.0, "seed {seed} {ms} ms {name}: {e:.1} m");
                let terr = t_c + f.dt_s - true_time(n_ep);
                assert!(terr.abs() < 0.05, "seed {seed}: time error {terr} s");
            }
        }
    }
}

#[test]
fn noise_only_false_alarms_match_the_cfar_design() {
    // pure noise, one bit, 4 ms, 3 bins: per-satellite Pfa 1e-3, so 32 PRNs
    // x 16 snapshots = 512 searches should give about 0.5 false alarms
    let seed = 5u64;
    let mut rng = Rng::new(seed);
    let hw = HwModel::new(4000);
    let mut alarms = 0;
    for _ in 0..16 {
        let x = (0..4 * 4000)
            .map(|_| rustfft::num_complex::Complex32::new(rng.gauss() as f32, rng.gauss() as f32))
            .collect();
        let snap = Snapshot::from_samples(FS, 0, x, true);
        for prn in 1..=32u8 {
            let d = acquire_prn(&snap, &hw, prn, 1234.0, &AcqSettings::default());
            alarms += d.detected as usize;
        }
    }
    eprintln!("noise only: {alarms} false alarms in 512 searches (0.5 expected)");
    assert!(alarms <= 3, "seed {seed}: {alarms} false alarms in 512 searches");
}
