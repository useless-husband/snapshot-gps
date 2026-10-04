//! Cross-checks against independent public data: the broadcast ephemerides
//! that IGS stations logged (RINEX) and the IGS final precise orbits (SP3).

use crate::coords::{norm, sub};
use crate::ephem::Ephemeris;
use crate::output::J;
use crate::rinex::{sp3_interpolate, Sp3Point};

/// Field-by-field comparison of a decoded ephemeris with a reference record
/// of the same issue (IODE). Returns the largest difference in units of the
/// broadcast quantisation step (LSB) and the field it occurred in.
pub fn compare_ephemeris(dec: &Ephemeris, refe: &Ephemeris) -> (f64, &'static str) {
    use crate::consts::GPS_PI as P;
    let fields: [(&str, f64, f64, f64); 21] = [
        ("toe", dec.toe, refe.toe, 16.0),
        ("toc", dec.toc, refe.toc, 16.0),
        ("af0", dec.af0, refe.af0, 2f64.powi(-31)),
        ("af1", dec.af1, refe.af1, 2f64.powi(-43)),
        ("af2", dec.af2, refe.af2, 2f64.powi(-55)),
        ("tgd", dec.tgd, refe.tgd, 2f64.powi(-31)),
        ("crs", dec.crs, refe.crs, 2f64.powi(-5)),
        ("crc", dec.crc, refe.crc, 2f64.powi(-5)),
        ("cuc", dec.cuc, refe.cuc, 2f64.powi(-29)),
        ("cus", dec.cus, refe.cus, 2f64.powi(-29)),
        ("cic", dec.cic, refe.cic, 2f64.powi(-29)),
        ("cis", dec.cis, refe.cis, 2f64.powi(-29)),
        ("dn", dec.dn, refe.dn, 2f64.powi(-43) * P),
        ("m0", dec.m0, refe.m0, 2f64.powi(-31) * P),
        ("e", dec.e, refe.e, 2f64.powi(-33)),
        ("sqrt_a", dec.sqrt_a, refe.sqrt_a, 2f64.powi(-19)),
        ("omega0", dec.omega0, refe.omega0, 2f64.powi(-31) * P),
        ("i0", dec.i0, refe.i0, 2f64.powi(-31) * P),
        ("omega", dec.omega, refe.omega, 2f64.powi(-31) * P),
        ("omega_dot", dec.omega_dot, refe.omega_dot, 2f64.powi(-43) * P),
        ("idot", dec.idot, refe.idot, 2f64.powi(-43) * P),
    ];
    let mut worst = (0.0, "none");
    for (name, a, b, lsb) in fields {
        let d = (a - b).abs() / lsb;
        if d > worst.0 {
            worst = (d, name);
        }
    }
    worst
}

/// Find the RINEX record matching a decoded ephemeris (same PRN and IODE and toe).
pub fn find_reference<'a>(dec: &Ephemeris, refs: &'a [Ephemeris]) -> Option<&'a Ephemeris> {
    refs.iter()
        .find(|r| r.prn == dec.prn && r.iode == dec.iode && (r.toe - dec.toe).abs() < 1.0)
}

/// Broadcast-vs-precise orbit and clock difference at GPS time `t`.
/// Returns (3-D position difference m, clock difference m) where the clock
/// difference uses the broadcast polynomial without the relativistic and
/// T_GD terms, which is the convention of IGS clock products.
pub fn compare_with_sp3(eph: &Ephemeris, sp3: &[Sp3Point], t: f64) -> Option<(f64, f64)> {
    let (p, clk) = sp3_interpolate(sp3, eph.prn, t, 8)?;
    let b = eph.position(t).pos;
    let dt = crate::consts::wrap_week(t - eph.toc);
    let poly = eph.af0 + eph.af1 * dt + eph.af2 * dt * dt;
    Some((norm(sub(b, p)), (poly - clk) * crate::consts::C))
}

pub fn ephemeris_json(e: &Ephemeris) -> J {
    J::obj(vec![
        ("prn", J::n(e.prn as f64)),
        ("week", J::n(e.week as f64)),
        ("iodc", J::n(e.iodc as f64)),
        ("iode", J::n(e.iode as f64)),
        ("health", J::n(e.health as f64)),
        ("ura", J::n(e.ura as f64)),
        ("toe", J::n(e.toe)),
        ("toc", J::n(e.toc)),
        ("af0", J::n(e.af0)),
        ("af1", J::n(e.af1)),
        ("af2", J::n(e.af2)),
        ("tgd", J::n(e.tgd)),
        ("sqrt_a", J::n(e.sqrt_a)),
        ("e", J::n(e.e)),
        ("i0", J::n(e.i0)),
        ("omega0", J::n(e.omega0)),
        ("omega", J::n(e.omega)),
        ("m0", J::n(e.m0)),
        ("dn", J::n(e.dn)),
        ("omega_dot", J::n(e.omega_dot)),
        ("idot", J::n(e.idot)),
        ("cuc", J::n(e.cuc)),
        ("cus", J::n(e.cus)),
        ("crc", J::n(e.crc)),
        ("crs", J::n(e.crs)),
        ("cic", J::n(e.cic)),
        ("cis", J::n(e.cis)),
    ])
}
