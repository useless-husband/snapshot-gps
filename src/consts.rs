//! Physical and interface constants, with the source of each value.

/// Speed of light in vacuum, m/s (IS-GPS-200, 20.3.4.3).
pub const C: f64 = 299_792_458.0;
/// WGS-84 Earth gravitational constant used by GPS, m^3/s^2 (IS-GPS-200 Table 20-IV).
pub const MU: f64 = 3.986_005e14;
/// WGS-84 Earth rotation rate, rad/s (IS-GPS-200 Table 20-IV).
pub const OMEGA_E: f64 = 7.292_115_146_7e-5;
/// Relativistic clock correction constant F = -2 sqrt(mu) / c^2, s/m^(1/2) (IS-GPS-200 20.3.3.3.3.1).
pub const F_REL: f64 = -4.442_807_633e-10;
/// The value of pi that IS-GPS-200 tells receivers to use for semicircle conversions.
#[allow(clippy::approx_constant)] // the truncated value is what the specification mandates
pub const GPS_PI: f64 = 3.141_592_653_589_8;

/// L1 carrier frequency, Hz.
pub const F_L1: f64 = 1_575.42e6;
/// C/A code chipping rate, chips/s.
pub const CHIP_RATE: f64 = 1.023e6;
/// C/A code length, chips (one code period is 1 ms).
pub const CODE_LEN: usize = 1023;
/// Navigation data bit period, s (50 bit/s).
pub const BIT_PERIOD: f64 = 0.020;

/// WGS-84 semi-major axis, m.
pub const WGS84_A: f64 = 6_378_137.0;
/// WGS-84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// Seconds in a GPS week.
pub const WEEK_S: f64 = 604_800.0;

/// Wrap a time difference into [-302400, 302400) s to handle week crossovers
/// (IS-GPS-200 20.3.3.4.3 note on t_k).
pub fn wrap_week(dt: f64) -> f64 {
    if dt > WEEK_S / 2.0 {
        dt - WEEK_S
    } else if dt < -WEEK_S / 2.0 {
        dt + WEEK_S
    } else {
        dt
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn f_rel_matches_definition() {
        let f = -2.0 * MU.sqrt() / (C * C);
        assert!((f - F_REL).abs() < 1e-18, "{f:e}");
    }

    #[test]
    fn week_wrap() {
        assert_eq!(wrap_week(10.0), 10.0);
        assert_eq!(wrap_week(WEEK_S - 10.0), -10.0);
        assert_eq!(wrap_week(-WEEK_S + 10.0), 10.0);
    }
}
