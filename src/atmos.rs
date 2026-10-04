//! Atmospheric delay models for single-frequency positioning.
//!
//! * Ionosphere: the Klobuchar model broadcast in subframe 4 page 18
//!   (IS-GPS-200 20.3.3.5.2.5, Figure 20-4). It removes roughly half of the
//!   ionospheric delay on average.
//! * Troposphere: Saastamoinen zenith delay for a standard atmosphere with
//!   50% relative humidity, mapped with 1/sin(elevation) (the form used by
//!   many single-point solvers).

use crate::consts::{C, GPS_PI};
use crate::coords::Geodetic;
use crate::navmsg::IonoParams;

/// Ionospheric L1 delay in metres.
/// `az`, `el` in radians, `t` GPS time of week in seconds.
pub fn klobuchar(iono: &IonoParams, rx: Geodetic, az: f64, el: f64, t: f64) -> f64 {
    // everything in semicircles, as in the specification
    let phi_u = rx.lat / GPS_PI;
    let lam_u = rx.lon / GPS_PI;
    let e = el / GPS_PI;
    let psi = 0.0137 / (e + 0.11) - 0.022;
    let phi_i = (phi_u + psi * az.cos()).clamp(-0.416, 0.416);
    let lam_i = lam_u + psi * az.sin() / (phi_i * GPS_PI).cos();
    let phi_m = phi_i + 0.064 * ((lam_i - 1.617) * GPS_PI).cos();
    let mut tl = 4.32e4 * lam_i + t;
    tl = tl.rem_euclid(86_400.0);
    let f = 1.0 + 16.0 * (0.53 - e).powi(3);
    let poly = |c: &[f64; 4]| c[0] + phi_m * (c[1] + phi_m * (c[2] + phi_m * c[3]));
    let per = poly(&iono.beta).max(72_000.0);
    let amp = poly(&iono.alpha).max(0.0);
    let x = 2.0 * GPS_PI * (tl - 50_400.0) / per;
    let delay = if x.abs() < 1.57 {
        f * (5e-9 + amp * (1.0 - x * x / 2.0 + x.powi(4) / 24.0))
    } else {
        f * 5e-9
    };
    delay * C
}

/// Tropospheric delay in metres (Saastamoinen, standard atmosphere).
pub fn troposphere(rx: Geodetic, el: f64) -> f64 {
    if rx.h < -1000.0 || rx.h > 1.0e4 || el <= 0.0 {
        return 0.0;
    }
    let h = rx.h.max(0.0);
    let pres = 1013.25 * (1.0 - 2.2557e-5 * h).powf(5.2568);
    let temp = 15.0 - 6.5e-3 * h + 273.16;
    let humi = 0.5;
    let e = 6.108 * humi * ((17.15 * temp - 4684.0) / (temp - 38.45)).exp();
    let z = std::f64::consts::FRAC_PI_2 - el;
    let dry = 0.002_276_8 * pres / (1.0 - 0.002_66 * (2.0 * rx.lat).cos() - 0.000_28 * h / 1e3) / z.cos();
    let wet = 0.002_277 * (1255.0 / temp + 0.05) * e / z.cos();
    dry + wet
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tropo_zenith_is_about_2_4_m_at_sea_level() {
        let g = Geodetic::from_deg(45.0, 0.0, 0.0);
        let z = troposphere(g, std::f64::consts::FRAC_PI_2);
        assert!(z > 2.3 && z < 2.5, "{z}");
        let low = troposphere(g, 10f64.to_radians());
        assert!(low > 12.0 && low < 15.0, "{low}"); // ~ zenith / sin(10 deg)
                                                    // less atmosphere above a mountain
        assert!(troposphere(Geodetic::from_deg(45.0, 0.0, 3000.0), 1.5) < z * 0.75);
    }

    /// The model's cosine has its maximum at 14:00 local time at the
    /// ionospheric pierce point (IS-GPS-200 Figure 20-4): search the day for
    /// the largest zenith delay and check when it occurs.
    #[test]
    fn klobuchar_peaks_at_1400_local_time() {
        let iono = IonoParams {
            alpha: [2.142e-8, 1.49e-8, -1.192e-7, -5.96e-8],
            beta: [1.208e5, 3.277e4, -2.621e5, 1.311e5],
        };
        for lon in [-120.0, 0.0, 121.5] {
            let g = Geodetic::from_deg(25.0, lon, 0.0);
            let zen = std::f64::consts::FRAC_PI_2;
            let (mut best_t, mut best) = (0.0, 0.0);
            for k in 0..(86_400 / 60) {
                let t = k as f64 * 60.0;
                let d = klobuchar(&iono, g, 0.0, zen, t);
                if d > best {
                    best = d;
                    best_t = t;
                }
            }
            // local time of the pierce point (zenith: same longitude)
            let local = (best_t + lon / 180.0 * 43_200.0).rem_euclid(86_400.0);
            assert!(
                (local - 50_400.0).abs() <= 120.0,
                "lon {lon}: peak at local {:.2} h",
                local / 3600.0
            );
        }
    }

    #[test]
    fn klobuchar_night_floor_and_day_peak() {
        let iono = IonoParams {
            alpha: [2.142e-8, 1.49e-8, -1.192e-7, -5.96e-8],
            beta: [1.208e5, 3.277e4, -2.621e5, 1.311e5],
        };
        let g = Geodetic::from_deg(41.27, 1.99, 50.0);
        let zen = std::f64::consts::FRAC_PI_2;
        // local midnight: only the 5 ns night-time constant, times the obliquity
        // factor F, which is 1.0 + 16 (0.53 - 0.5)^3 at the zenith
        let lon_s = 1.99 / 180.0 * 4.32e4;
        let midnight = (86_400.0f64 - lon_s).rem_euclid(86_400.0);
        let night = klobuchar(&iono, g, 0.0, zen, midnight);
        let f = 1.0 + 16.0 * 0.03f64.powi(3);
        assert!((night - f * 5e-9 * C).abs() < 1e-6, "{night}");
        // 14:00 local is the peak of the cosine and must be larger
        let peak = klobuchar(&iono, g, 0.0, zen, (50_400.0f64 - lon_s).rem_euclid(86_400.0));
        assert!(peak > night * 1.5 && peak < 30.0, "{peak}");
        // low elevation multiplies the delay (obliquity factor up to ~3)
        let low = klobuchar(&iono, g, 0.0, 10f64.to_radians(), 50_400.0 - lon_s);
        assert!(low > 2.0 * peak, "{low} vs {peak}");
    }
}
