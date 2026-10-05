//! Snapshots of the real recording (GNSS-SDR sample data, CTTC rooftop,
//! 2013-04-04) with the IGS broadcast ephemerides of that day. Both files
//! come from `make data` and are never committed; without them the test
//! prints why it is skipped and passes.

use snapgps::coords::{ecef_to_enu, geodetic_to_ecef, Geodetic};
use snapgps::io::{FrontEnd, SampleFormat, Signal};
use snapgps::navmsg::IonoParams;
use snapgps::rinex::{parse_rinex_iono, parse_rinex_nav};
use snapgps::snapshot::acquire::{calibrate, candidates, epoch_offset, select_ephemerides, AcqSettings};
use snapgps::snapshot::capture::Snapshot;
use snapgps::snapshot::corr::{FloatCorrelator, HwModel};
use snapgps::snapshot::ctn::CtnConfig;
use snapgps::snapshot::experiment::displaced_prior;
use snapgps::snapshot::process;
use std::path::Path;

/// Point SNAPGPS_CTTC at the .dat file to use another location.
const REC: &str = "data/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN.dat";
const NAV: &str = "data/brdc0940.13n";
/// The full receiver's mean position over the 100 s (`make real`).
const FULL: (f64, f64, f64) = (41.274_835, 1.987_697, 72.4);
/// Receiver clock at the first sample, rounded down to the second: the
/// snapshot receiver is given the time only to about a second.
const T0_COARSE: f64 = 368_603.0;

#[test]
fn real_snapshots_one_bit() {
    let rec = std::env::var("SNAPGPS_CTTC").unwrap_or_else(|_| REC.to_string());
    if !Path::new(&rec).exists() || !Path::new(NAV).exists() {
        eprintln!("SKIPPED: {rec} or {NAV} not found (run `make data`)");
        return;
    }
    let fe = FrontEnd {
        format: SampleFormat::I16Iq,
        fs: 4e6,
        f_if: 0.0,
    };
    let sig = Signal::open(Path::new(&rec), fe, 0).unwrap();
    let text = std::fs::read_to_string(NAV).unwrap();
    let all = parse_rinex_nav(&text);
    let iono = parse_rinex_iono(&text).map(|(alpha, beta)| IonoParams { alpha, beta });
    let truth = geodetic_to_ecef(Geodetic::from_deg(FULL.0, FULL.1, FULL.2));

    // the front end's frequency error, measured from the signal
    let cal = Snapshot::capture(&sig, 2_000_000, 12, false).unwrap();
    let t_cal = T0_COARSE + (2_000_000.0 + epoch_offset(&cal)) / 4e6;
    let ephs = select_ephemerides(&all, t_cal);
    let cands = candidates(&ephs, t_cal, truth, 5.0);
    let (fe_off, _) = calibrate(&cal, &FloatCorrelator::new(4000), &cands, 15_000.0).expect("calibrates");
    assert!((fe_off - 8290.0).abs() < 100.0, "front-end offset {fe_off} Hz");

    let acq = AcqSettings {
        fe_offset_hz: fe_off,
        ..AcqSettings::default()
    };
    let ctn = CtnConfig {
        iono,
        ..CtnConfig::default()
    };
    let hw = HwModel::new(4000);
    for (k, start_s) in [5.0, 23.5, 47.0, 71.0, 96.5].into_iter().enumerate() {
        let start = (start_s * 4e6) as usize;
        let snap = Snapshot::capture(&sig, start, 12, true).unwrap();
        let t_c = T0_COARSE + (start as f64 + epoch_offset(&snap)) / 4e6;
        let prior = displaced_prior(truth, 50e3, k as f64);
        let r = process(&snap, &hw, &ephs, t_c, prior, &acq, &ctn, None);
        let f = r.fix.expect("fix");
        let e = ecef_to_enu(f.pos, truth);
        let h = (e[0] * e[0] + e[1] * e[1]).sqrt();
        assert!(f.ok && h < 60.0, "snapshot at {start_s} s: {h:.1} m, ok {}", f.ok);
        eprintln!(
            "snapshot at {start_s:5.1} s: {} satellites, {h:5.1} m from the full receiver",
            f.prns.len()
        );
    }
}
