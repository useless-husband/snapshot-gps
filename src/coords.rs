//! Coordinate frames: WGS-84 ECEF <-> geodetic, local east-north-up, and
//! azimuth/elevation of a satellite seen from a receiver.

use crate::consts::{WGS84_A, WGS84_F};

pub type Vec3 = [f64; 3];

/// Geodetic coordinates: latitude and longitude in radians, height above the
/// WGS-84 ellipsoid in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geodetic {
    pub lat: f64,
    pub lon: f64,
    pub h: f64,
}

impl Geodetic {
    pub fn from_deg(lat_deg: f64, lon_deg: f64, h: f64) -> Self {
        Self {
            lat: lat_deg.to_radians(),
            lon: lon_deg.to_radians(),
            h,
        }
    }
}

fn e2() -> f64 {
    WGS84_F * (2.0 - WGS84_F)
}

/// Geodetic to ECEF (closed form).
pub fn geodetic_to_ecef(g: Geodetic) -> Vec3 {
    let (sl, cl) = g.lat.sin_cos();
    let (so, co) = g.lon.sin_cos();
    let n = WGS84_A / (1.0 - e2() * sl * sl).sqrt();
    [
        (n + g.h) * cl * co,
        (n + g.h) * cl * so,
        (n * (1.0 - e2()) + g.h) * sl,
    ]
}

/// ECEF to geodetic. Fixed-point iteration on latitude (Bowring's starting
/// value); converges to well under a millimetre in 3-4 steps for any point
/// near the Earth, including the poles because the height formula never
/// divides by cos(lat).
pub fn ecef_to_geodetic(r: Vec3) -> Geodetic {
    let [x, y, z] = r;
    let e2 = e2();
    let p = (x * x + y * y).sqrt();
    let lon = y.atan2(x);
    let mut lat = z.atan2(p * (1.0 - e2));
    let mut h = 0.0;
    for _ in 0..10 {
        let s = lat.sin();
        let n = WGS84_A / (1.0 - e2 * s * s).sqrt();
        h = p * lat.cos() + (z + e2 * n * s) * s - n;
        let new_lat = z.atan2(p * (1.0 - e2 * n / (n + h)));
        let done = (new_lat - lat).abs() < 1e-14;
        lat = new_lat;
        if done {
            break;
        }
    }
    Geodetic { lat, lon, h }
}

/// Rotation from ECEF difference vectors to local east, north, up at `g`.
pub fn enu_matrix(g: Geodetic) -> [[f64; 3]; 3] {
    let (sl, cl) = g.lat.sin_cos();
    let (so, co) = g.lon.sin_cos();
    [
        [-so, co, 0.0],
        [-sl * co, -sl * so, cl],
        [cl * co, cl * so, sl],
    ]
}

/// East, north, up of `r` relative to the reference point `r0`.
pub fn ecef_to_enu(r: Vec3, r0: Vec3) -> Vec3 {
    let m = enu_matrix(ecef_to_geodetic(r0));
    let d = sub(r, r0);
    [dot(m[0], d), dot(m[1], d), dot(m[2], d)]
}

/// Azimuth (rad, clockwise from north, 0..2pi) and elevation (rad) of the
/// satellite at `sat` seen from the receiver at `rx` (both ECEF).
pub fn az_el(rx: Vec3, sat: Vec3) -> (f64, f64) {
    let e = ecef_to_enu(sat, rx);
    let horiz = (e[0] * e[0] + e[1] * e[1]).sqrt();
    let mut az = e[0].atan2(e[1]);
    if az < 0.0 {
        az += 2.0 * std::f64::consts::PI;
    }
    (az, e[2].atan2(horiz))
}

pub fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn epsg_guidance_note_7_2_example() {
        // IOGP Guidance Note 7-2, geographic/geocentric conversion example
        // (WGS 84): 53deg48'33.820"N, 2deg07'46.380"E, h = 73.000 m
        // -> X = 3771793.968, Y = 140253.342, Z = 5124304.349 m.
        let lat = 53.0 + 48.0 / 60.0 + 33.820 / 3600.0;
        let lon = 2.0 + 7.0 / 60.0 + 46.380 / 3600.0;
        let r = geodetic_to_ecef(Geodetic::from_deg(lat, lon, 73.0));
        let want = [3_771_793.968, 140_253.342, 5_124_304.349];
        for i in 0..3 {
            assert!((r[i] - want[i]).abs() < 1.5e-3, "axis {i}: {} vs {}", r[i], want[i]);
        }
        let g = ecef_to_geodetic(want);
        assert!((g.lat.to_degrees() - lat).abs() * 111_000.0 < 2e-3);
        assert!((g.lon.to_degrees() - lon).abs() * 66_000.0 < 2e-3);
        assert!((g.h - 73.0).abs() < 2e-3);
    }

    #[test]
    fn equator_and_pole() {
        let r = geodetic_to_ecef(Geodetic::from_deg(0.0, 0.0, 0.0));
        assert!((r[0] - WGS84_A).abs() < 1e-9 && r[1].abs() < 1e-9 && r[2].abs() < 1e-9);
        let b = WGS84_A * (1.0 - WGS84_F);
        let g = ecef_to_geodetic([0.0, 0.0, b + 10.0]);
        assert!((g.lat.to_degrees() - 90.0).abs() < 1e-9);
        assert!((g.h - 10.0).abs() < 1e-6);
    }

    #[test]
    fn round_trip_randomised() {
        // fixed-seed sweep over the globe and from -500 m to GPS orbit height
        let mut rng = crate::util::Rng::new(0x5eed_c00d);
        for _ in 0..20_000 {
            let lat = (rng.uniform() * 2.0 - 1.0) * 90.0;
            let lon = (rng.uniform() * 2.0 - 1.0) * 180.0;
            let h = -500.0 + rng.uniform() * 2.0e7;
            let g = Geodetic::from_deg(lat, lon, h);
            let back = ecef_to_geodetic(geodetic_to_ecef(g));
            let r1 = geodetic_to_ecef(g);
            let r2 = geodetic_to_ecef(back);
            let d = norm(sub(r1, r2));
            assert!(d < 1e-6, "lat {lat} lon {lon} h {h}: {d} m");
            assert!((back.h - h).abs() < 1e-6);
        }
    }

    #[test]
    fn enu_and_azimuth() {
        let g = Geodetic::from_deg(41.0, 2.0, 50.0);
        let r0 = geodetic_to_ecef(g);
        // a point 100 m up
        let up = geodetic_to_ecef(Geodetic { h: 150.0, ..g });
        let e = ecef_to_enu(up, r0);
        assert!(e[0].abs() < 1e-6 && e[1].abs() < 1e-6 && (e[2] - 100.0).abs() < 1e-6);
        let (_, el) = az_el(r0, up);
        assert!((el.to_degrees() - 90.0).abs() < 1e-6);
        // a point slightly north is at azimuth 0
        let n = geodetic_to_ecef(Geodetic::from_deg(41.01, 2.0, 50.0));
        let (az, _) = az_el(r0, n);
        assert!(az.to_degrees() < 0.01 || az.to_degrees() > 359.99);
        // and slightly east at azimuth 90
        let east = geodetic_to_ecef(Geodetic::from_deg(41.0, 2.01, 50.0));
        let (az, _) = az_el(r0, east);
        assert!((az.to_degrees() - 90.0).abs() < 0.01);
    }
}
