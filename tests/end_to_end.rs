//! The whole receiver on synthetic recordings with known truth: position,
//! receiver clock, decoded ephemerides and velocity. Also a real-IF 8-bit
//! front end, the format of many hardware SDR captures.

mod common;
use common::*;
use snapgps::coords::{ecef_to_enu, geodetic_to_ecef, norm};
use snapgps::io::{FrontEnd, SampleFormat, Signal};
use snapgps::receiver::{run, ReceiverConfig};

fn check(fe: FrontEnd, seed: u64, label: &str) {
    let seconds = 27.0;
    let cfg = config(fe, seconds, 8, 45.0, seed);
    // write to a real file so the memory-mapped reader is exercised too
    let dir = std::env::temp_dir().join(format!("snapgps-e2e-{}-{seed}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("rec.bin");
    {
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        cfg.generate(&mut f, 4).unwrap();
    }
    let sig = Signal::open(&path, fe, 0).unwrap();
    let mut rc = ReceiverConfig::default();
    rc.acq.doppler_span = 6000.0;
    rc.acq.doppler_center = 0.0;
    let r = run(&sig, &rc);
    std::fs::remove_dir_all(&dir).ok();

    // every satellite acquired, tracked, decoded; ephemeris exactly as sent.
    // Extra channels (cross-correlation side lobes) may exist but must never
    // carry an ephemeris into the solution.
    for c in &r.channels {
        if !cfg.sats.iter().any(|s| s.eph.prn == c.acq.prn) {
            assert!(
                c.eph.is_none() || c.rejected.is_some(),
                "{label}: spurious PRN {} has an ephemeris",
                c.acq.prn
            );
        }
    }
    for sat in &cfg.sats {
        let ch = r
            .channels
            .iter()
            .find(|c| c.acq.prn == sat.eph.prn)
            .unwrap_or_else(|| panic!("{label}: PRN {} missing", sat.eph.prn));
        assert!(
            ch.eph_from_signal,
            "{label} seed {seed}: PRN {} ephemeris not decoded",
            sat.eph.prn
        );
        assert_eq!(
            ch.eph.as_ref().unwrap(),
            &sat.eph,
            "{label}: PRN {} ephemeris differs",
            sat.eph.prn
        );
        assert_eq!(ch.parity_failures, 0, "{label}: parity failures on PRN {}", sat.eph.prn);
    }
    assert!(r.iono_from_signal, "{label}: Klobuchar parameters not decoded");
    assert_eq!(r.week, Some(WEEK));

    for f in &r.fixes {
        for s in f.sats.iter().filter(|s| s.used) {
            assert!(
                cfg.sats.iter().any(|t| t.eph.prn == s.prn),
                "{label}: PRN {} used but absent",
                s.prn
            );
        }
    }
    // position: error of the mean and spread of single fixes
    assert!(r.fixes.len() > 200, "{label}: only {} fixes", r.fixes.len());
    let truth = geodetic_to_ecef(rx());
    let n = r.fixes.len() as f64;
    let enu: Vec<[f64; 3]> = r.fixes.iter().map(|f| ecef_to_enu(f.pos, truth)).collect();
    let mean = [0, 1, 2].map(|k| enu.iter().map(|e| e[k]).sum::<f64>() / n);
    let rms3 = (enu.iter().map(|e| e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sum::<f64>() / n).sqrt();
    let err_mean = norm(mean);
    eprintln!("{label} seed {seed}: {} fixes, mean offset E {:+.2} N {:+.2} U {:+.2} m (|{err_mean:.2}| m), single-fix RMS {rms3:.2} m", r.fixes.len(), mean[0], mean[1], mean[2]);
    assert!(
        err_mean < 1.5,
        "{label} seed {seed}: mean position error {err_mean:.2} m"
    );
    assert!(rms3 < 8.0, "{label} seed {seed}: single-fix RMS {rms3:.2} m");

    // receiver clock: GPS time of the first sample
    let t0 = r.t0_gps.unwrap();
    let want = START_SOW - cfg.clock_bias;
    assert!(
        (t0 - want).abs() < 60e-9,
        "{label}: time of first sample off by {:.1} ns",
        (t0 - want) * 1e9
    );

    // static receiver: Doppler velocity near zero
    let speeds: Vec<f64> = r.fixes.iter().filter_map(|f| f.velocity.map(|v| norm(v.vel))).collect();
    let ms = speeds.iter().sum::<f64>() / speeds.len() as f64;
    assert!(ms < 0.3, "{label}: mean speed {ms:.3} m/s for a static receiver");
}

#[test]
fn complex_baseband_int8() {
    check(
        FrontEnd {
            format: SampleFormat::I8Iq,
            fs: 2.048e6,
            f_if: 0.0,
        },
        11,
        "i8 IQ 2.048 MHz",
    );
}

#[test]
fn real_if_int8() {
    check(
        FrontEnd {
            format: SampleFormat::I8Real,
            fs: 5.0e6,
            f_if: 1.25e6,
        },
        12,
        "i8 real 5 MHz, IF 1.25 MHz",
    );
}
