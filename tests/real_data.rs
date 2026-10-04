//! The real recording (GNSS-SDR sample data, CTTC rooftop, 2013-04-04).
//! It is 1.6 GB and is never committed: `make data` downloads it and checks
//! its SHA-256. Without it the test prints why it is skipped and passes.
//!
//! Point SOFTGPS_CTTC at the .dat file to use another location.

use softgps::coords::{ecef_to_enu, geodetic_to_ecef, Geodetic};
use softgps::io::{FrontEnd, SampleFormat, Signal};
use softgps::receiver::{run, ReceiverConfig};
use softgps::rinex::parse_rinex_nav;
use softgps::verify::{compare_ephemeris, find_reference};
use std::path::PathBuf;

const DEFAULT: &str = "data/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN.dat";
/// Reference: mean of the GNSS-SDR position track shipped in the same archive
/// (.kml/.nmea). Horizontal only; see docs/report.md for its uncertainty.
const REF_LAT: f64 = 41.274_801_1;
const REF_LON: f64 = 1.987_538_2;

#[test]
fn cttc_recording_position() {
    let path = std::env::var("SOFTGPS_CTTC")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from(DEFAULT));
    if !path.exists() {
        eprintln!(
            "SKIPPED: {} not found (run `make data` to download the 1.1 GB archive)",
            path.display()
        );
        return;
    }
    let fe = FrontEnd {
        format: SampleFormat::I16Iq,
        fs: 4e6,
        f_if: 0.0,
    };
    let sig = Signal::open(&path, fe, 0).unwrap();
    let mut cfg = ReceiverConfig::default();
    cfg.acq.doppler_span = 15_000.0;
    cfg.track.max_ms = Some(60_000);
    let r = run(&sig, &cfg);
    let decoded: Vec<_> = r.channels.iter().filter(|c| c.eph_from_signal).collect();
    assert!(decoded.len() >= 6, "only {} satellites decoded", decoded.len());
    // decoded ephemerides equal the IGS broadcast records
    let refs = parse_rinex_nav(include_str!("data/brdc0940_excerpt.13n"));
    for c in &decoded {
        let e = c.eph.as_ref().unwrap();
        let re = find_reference(e, &refs).unwrap_or_else(|| panic!("PRN {} IODE {} not in excerpt", e.prn, e.iode));
        let (lsb, f) = compare_ephemeris(e, re);
        assert!(lsb < 0.01, "PRN {}: {lsb} LSB in {f}", e.prn);
    }
    assert!(r.fixes.len() > 500);
    let g = Geodetic::from_deg(REF_LAT, REF_LON, 70.0);
    let t = geodetic_to_ecef(g);
    let n = r.fixes.len() as f64;
    let e = r.fixes.iter().map(|f| ecef_to_enu(f.pos, t)[0]).sum::<f64>() / n;
    let nn = r.fixes.iter().map(|f| ecef_to_enu(f.pos, t)[1]).sum::<f64>() / n;
    let h = (e * e + nn * nn).sqrt();
    eprintln!(
        "CTTC: {} fixes, mean horizontal offset from reference E {e:+.1} N {nn:+.1} = {h:.1} m",
        r.fixes.len()
    );
    // the reference itself is another software receiver's 5-satellite fix
    assert!(h < 25.0, "horizontal offset {h:.1} m");
    let speed = r
        .fixes
        .iter()
        .filter_map(|f| f.velocity.map(|v| softgps::coords::norm(v.vel)))
        .sum::<f64>()
        / n;
    assert!(speed < 0.3, "static antenna moving at {speed:.2} m/s");
}
