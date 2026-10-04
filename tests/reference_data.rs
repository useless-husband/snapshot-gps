//! Checks against independent public reference data committed as small
//! excerpts in tests/data:
//!
//! * brdc0940_excerpt.13n - broadcast ephemerides logged by IGS stations on
//!   2013-04-04 (IGS daily merged RINEX navigation file);
//! * igs17344_excerpt.sp3 - IGS final precise orbits for the same day
//!   (combination of the IGS analysis centres, accurate to a few cm).
//!
//! The satellite position computed from the broadcast ephemeris by
//! `Ephemeris::position` must agree with the precise orbit to within the
//! known accuracy of broadcast orbits plus the antenna offset (a few metres).
//! An error in any term of IS-GPS-200 Table 20-IV shows up as kilometres.

use softgps::consts::{wrap_week, C};
use softgps::coords::{norm, sub};
use softgps::rinex::{parse_rinex_nav, parse_sp3, sp3_interpolate};

const NAV: &str = include_str!("data/brdc0940_excerpt.13n");
const SP3: &str = include_str!("data/igs17344_excerpt.sp3");

#[test]
fn broadcast_orbits_match_igs_precise_orbits() {
    let ephs = parse_rinex_nav(NAV);
    let sp3 = parse_sp3(SP3);
    assert!(sp3.len() > 40);
    let sow0 = 4.0 * 86_400.0 + 6.0 * 3600.0; // 06:00
    let mut worst = 0.0f64;
    let mut checked = 0;
    for prn in [1u8, 11, 17, 20, 32] {
        for k in 0..7 {
            let t = sow0 + 900.0 * k as f64 - 1800.0 + 450.0; // 05:37:30 .. 07:07:30
            let eph = ephs
                .iter()
                .filter(|e| e.prn == prn)
                .min_by(|a, b| wrap_week(a.toe - t).abs().partial_cmp(&wrap_week(b.toe - t).abs()).unwrap())
                .unwrap();
            let (p, clk) = sp3_interpolate(&sp3, prn, t, 8).expect("sp3 coverage");
            let d = norm(sub(eph.position(t).pos, p));
            assert!(d < 6.0, "PRN {prn} at {t}: broadcast vs precise {d:.2} m");
            worst = worst.max(d);
            // broadcast clock polynomial vs IGS clock: a few ns
            let dt = wrap_week(t - eph.toc);
            let poly = eph.af0 + eph.af1 * dt + eph.af2 * dt * dt;
            assert!(((poly - clk) * C).abs() < 15.0, "PRN {prn}: clock {:.2} m", (poly - clk) * C);
            checked += 1;
        }
    }
    assert_eq!(checked, 35);
    eprintln!("worst broadcast-vs-precise orbit difference: {worst:.2} m");
}

#[test]
fn sp3_interpolation_reproduces_tabulated_points() {
    // leave-one-out: interpolate at a tabulated epoch from its neighbours
    let sp3 = parse_sp3(SP3);
    let pts: Vec<_> = sp3.iter().filter(|p| p.prn == 11).cloned().collect();
    let mid = pts[pts.len() / 2];
    let others: Vec<_> = sp3.iter().filter(|p| !(p.prn == 11 && p.sow == mid.sow)).cloned().collect();
    let (p, _) = sp3_interpolate(&others, 11, mid.sow, 8).unwrap();
    let d = norm(sub(p, mid.pos));
    assert!(d < 0.05, "{d}");
}
