//! Broadcast ephemeris and satellite clock model, IS-GPS-200 20.3.3.3 and
//! Table 20-IV. Angles are stored in radians (the navigation message sends
//! semicircles; the decoder converts with the specification's value of pi).

use crate::consts::{wrap_week, F_REL, MU, OMEGA_E};
use crate::coords::Vec3;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ephemeris {
    pub prn: u8,
    /// GPS week number (full, rollover resolved by the caller).
    pub week: u32,
    pub iodc: u16,
    pub iode: u8,
    pub ura: u8,
    pub health: u8,
    /// L1-L2 group delay differential, s.
    pub tgd: f64,
    /// Clock reference time, s of week.
    pub toc: f64,
    pub af0: f64,
    pub af1: f64,
    pub af2: f64,
    pub crs: f64,
    /// Mean motion difference, rad/s.
    pub dn: f64,
    pub m0: f64,
    pub cuc: f64,
    pub e: f64,
    pub cus: f64,
    pub sqrt_a: f64,
    /// Ephemeris reference time, s of week.
    pub toe: f64,
    pub cic: f64,
    pub omega0: f64,
    pub cis: f64,
    pub i0: f64,
    pub crc: f64,
    pub omega: f64,
    pub omega_dot: f64,
    pub idot: f64,
    pub fit_flag: u8,
}

/// Satellite state at one instant.
#[derive(Clone, Copy, Debug)]
pub struct SatState {
    /// ECEF position at the time of transmission, in the ECEF frame *of that
    /// instant* (the receiver must still rotate it for Earth rotation during
    /// the signal flight time).
    pub pos: Vec3,
    /// Eccentric anomaly, used by the relativistic clock term.
    pub ecc_anomaly: f64,
}

impl Ephemeris {
    /// Solve Kepler's equation and apply the harmonic corrections.
    /// `t` is GPS time (s of week) of transmission.
    pub fn position(&self, t: f64) -> SatState {
        let a = self.sqrt_a * self.sqrt_a;
        let n0 = (MU / (a * a * a)).sqrt();
        let tk = wrap_week(t - self.toe);
        let n = n0 + self.dn;
        let mk = self.m0 + n * tk;
        let mut ek = mk;
        for _ in 0..30 {
            let next = mk + self.e * ek.sin();
            if (next - ek).abs() < 1e-14 {
                ek = next;
                break;
            }
            ek = next;
        }
        let (se, ce) = ek.sin_cos();
        let nu = ((1.0 - self.e * self.e).sqrt() * se).atan2(ce - self.e);
        let phi = nu + self.omega;
        let (s2, c2) = (2.0 * phi).sin_cos();
        let du = self.cus * s2 + self.cuc * c2;
        let dr = self.crs * s2 + self.crc * c2;
        let di = self.cis * s2 + self.cic * c2;
        let u = phi + du;
        let r = a * (1.0 - self.e * ce) + dr;
        let i = self.i0 + di + self.idot * tk;
        let (xp, yp) = (r * u.cos(), r * u.sin());
        let om = self.omega0 + (self.omega_dot - OMEGA_E) * tk - OMEGA_E * self.toe;
        let (so, co) = om.sin_cos();
        let (si, ci) = i.sin_cos();
        SatState {
            pos: [xp * co - yp * ci * so, xp * so + yp * ci * co, yp * si],
            ecc_anomaly: ek,
        }
    }

    /// Position and ECEF velocity at GPS time `t`, for the snapshot solver
    /// (and, line by line, the firmware in fw/gnss.c). Kepler's equation is
    /// solved by Newton's method (3-4 steps to a 1e-14 rad change) and the
    /// velocity is the time derivative of the IS-GPS-200 orbit equations.
    pub fn position_velocity(&self, t: f64) -> (SatState, Vec3) {
        let a = self.sqrt_a * self.sqrt_a;
        let n0 = (MU / (a * a * a)).sqrt();
        let tk = wrap_week(t - self.toe);
        let n = n0 + self.dn;
        let mk = self.m0 + n * tk;
        let mut ek = mk;
        for _ in 0..30 {
            let (se, ce) = ek.sin_cos();
            let d = (ek - self.e * se - mk) / (1.0 - self.e * ce);
            ek -= d;
            if d.abs() < 1e-14 {
                break;
            }
        }
        let (se, ce) = ek.sin_cos();
        let sq = (1.0 - self.e * self.e).sqrt();
        let nu = (sq * se).atan2(ce - self.e);
        let phi = nu + self.omega;
        let (s2, c2) = (2.0 * phi).sin_cos();
        let du = self.cus * s2 + self.cuc * c2;
        let dr = self.crs * s2 + self.crc * c2;
        let di = self.cis * s2 + self.cic * c2;
        let u = phi + du;
        let r = a * (1.0 - self.e * ce) + dr;
        let i = self.i0 + di + self.idot * tk;
        let (su, cu) = u.sin_cos();
        let (xp, yp) = (r * cu, r * su);
        let om = self.omega0 + (self.omega_dot - OMEGA_E) * tk - OMEGA_E * self.toe;
        let (so, co) = om.sin_cos();
        let (si, ci) = i.sin_cos();
        let pos = [xp * co - yp * ci * so, xp * so + yp * ci * co, yp * si];
        let one_e = 1.0 - self.e * ce;
        let ek_dot = n / one_e;
        let nu_dot = ek_dot * sq / one_e;
        let u_dot = nu_dot * (1.0 + 2.0 * (self.cus * c2 - self.cuc * s2));
        let r_dot = a * self.e * se * ek_dot + 2.0 * nu_dot * (self.crs * c2 - self.crc * s2);
        let i_dot = self.idot + 2.0 * nu_dot * (self.cis * c2 - self.cic * s2);
        let om_dot = self.omega_dot - OMEGA_E;
        let xp_dot = r_dot * cu - r * u_dot * su;
        let yp_dot = r_dot * su + r * u_dot * cu;
        let vel = [
            xp_dot * co - yp_dot * ci * so + yp * si * so * i_dot - pos[1] * om_dot,
            xp_dot * so + yp_dot * ci * co - yp * si * co * i_dot + pos[0] * om_dot,
            yp_dot * si + yp * ci * i_dot,
        ];
        (SatState { pos, ecc_anomaly: ek }, vel)
    }

    /// Satellite clock offset for an L1 C/A user, s: the polynomial, the
    /// relativistic eccentricity term and minus T_GD (IS-GPS-200 20.3.3.3.3.2).
    /// `t` is GPS time of transmission.
    pub fn clock_offset(&self, t: f64) -> f64 {
        let dt = wrap_week(t - self.toc);
        let ek = self.position(t).ecc_anomaly;
        let rel = F_REL * self.e * self.sqrt_a * ek.sin();
        self.af0 + self.af1 * dt + self.af2 * dt * dt + rel - self.tgd
    }

    /// Convert the satellite's own clock reading (the transmit time read off
    /// the signal) to GPS time: t = t_sv - dt_sv(t), solved by iteration.
    pub fn sv_time_to_gps(&self, t_sv: f64) -> f64 {
        let mut t = t_sv;
        for _ in 0..3 {
            t = t_sv - self.clock_offset(t);
        }
        t
    }
}

/// Days from 1970-01-01 to a proleptic Gregorian date (Howard Hinnant's algorithm).
fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = if y >= 0 { y } else { y - 399 } / 400;
    let yoe = y - era * 400;
    let mp = (m + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// Calendar date and time (GPS time scale) to (GPS week, seconds of week).
pub fn gps_week_sow(y: i64, mo: i64, d: i64, h: i64, mi: i64, s: f64) -> (u32, f64) {
    let days = days_from_civil(y, mo, d) - days_from_civil(1980, 1, 6);
    let week = days.div_euclid(7);
    let dow = days.rem_euclid(7);
    (week as u32, dow as f64 * 86_400.0 + (h * 3600 + mi * 60) as f64 + s)
}

/// GPS week and seconds of week back to a calendar string (GPS time scale).
pub fn gps_to_calendar(week: u32, sow: f64) -> String {
    let total = week as i64 * 7 * 86_400 + sow.floor() as i64;
    let days = total.div_euclid(86_400) + days_from_civil(1980, 1, 6);
    let secs = total.rem_euclid(86_400);
    // civil_from_days
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if m <= 2 { 1 } else { 0 };
    let frac = sow - sow.floor();
    format!(
        "{y:04}-{m:02}-{d:02} {:02}:{:02}:{:06.3}",
        secs / 3600,
        (secs / 60) % 60,
        (secs % 60) as f64 + frac
    )
}

#[cfg(test)]
pub(crate) use tests::sample_eph;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coords::norm;

    #[test]
    fn position_velocity_matches_position_and_its_derivative() {
        let e = sample_eph();
        for k in 0..50 {
            let t = e.toe - 7000.0 + 280.0 * k as f64;
            let (st, v) = e.position_velocity(t);
            let p = e.position(t).pos;
            assert!(norm(crate::coords::sub(st.pos, p)) < 1e-6, "t {t}");
            let h = 1e-3;
            let d = crate::coords::sub(e.position(t + h).pos, e.position(t - h).pos);
            let fd = [d[0] / (2.0 * h), d[1] / (2.0 * h), d[2] / (2.0 * h)];
            assert!(norm(crate::coords::sub(v, fd)) < 1e-4, "t {t}: {v:?} vs {fd:?}");
        }
    }

    pub(crate) fn sample_eph() -> Ephemeris {
        // A plausible GPS orbit (values in the range of a real broadcast set).
        Ephemeris {
            prn: 1,
            week: 1734,
            toe: 367_200.0,
            toc: 367_200.0,
            sqrt_a: 5153.6,
            e: 0.0065,
            i0: 0.96,
            omega0: -1.2,
            omega: 0.6,
            m0: 1.1,
            dn: 4.5e-9,
            omega_dot: -8.0e-9,
            idot: 1.0e-10,
            cuc: 1.0e-6,
            cus: 8.0e-6,
            crc: 200.0,
            crs: 20.0,
            cic: 1.0e-7,
            cis: -5.0e-8,
            af0: 1.0e-4,
            af1: 1.0e-12,
            tgd: -5.0e-9,
            ..Default::default()
        }
    }

    #[test]
    fn orbit_radius_and_speed_are_physical() {
        let eph = sample_eph();
        let p0 = eph.position(eph.toe).pos;
        let p1 = eph.position(eph.toe + 1.0).pos;
        let r = norm(p0);
        assert!(r > 2.5e7 && r < 2.7e7, "{r}");
        // ECEF speed of a GPS satellite is roughly 3 km/s
        let v = norm(crate::coords::sub(p1, p0));
        assert!(v > 1500.0 && v < 4500.0, "{v}");
    }

    #[test]
    fn kepler_solution_is_consistent() {
        let mut eph = sample_eph();
        eph.e = 0.02;
        let st = eph.position(eph.toe + 1234.0);
        let a = eph.sqrt_a * eph.sqrt_a;
        let n = (MU / (a * a * a)).sqrt() + eph.dn;
        let mk = eph.m0 + n * 1234.0;
        assert!((st.ecc_anomaly - eph.e * st.ecc_anomaly.sin() - mk).abs() < 1e-12);
    }

    /// IS-GPS-200 gives the relativistic correction both as F e sqrt(A) sin(E)
    /// and as -2 (r . v) / c^2. The second form, computed here from positions
    /// alone, checks the first (and its sign) independently.
    #[test]
    fn relativistic_term_matches_position_velocity_form() {
        use crate::consts::C;
        let mut eph = sample_eph();
        eph.e = 0.015;
        eph.af0 = 0.0;
        eph.af1 = 0.0;
        eph.tgd = 0.0;
        for k in 0..12 {
            let t = eph.toe + 1200.0 * k as f64;
            let r = eph.position(t).pos;
            // inertial velocity: difference of positions rotated into one frame
            let rot = |p: Vec3, dt: f64| {
                let a = OMEGA_E * dt;
                [p[0] * a.cos() - p[1] * a.sin(), p[0] * a.sin() + p[1] * a.cos(), p[2]]
            };
            let p1 = rot(eph.position(t + 0.5).pos, 0.5);
            let p0 = rot(eph.position(t - 0.5).pos, -0.5);
            let v = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
            let alt = -2.0 * (r[0] * v[0] + r[1] * v[1] + r[2] * v[2]) / (C * C);
            let ours = eph.clock_offset(t);
            assert!((ours - alt).abs() < 0.05e-9, "t {t}: {ours:e} vs {alt:e}");
            assert!(alt.abs() < 5e-8);
        }
    }

    /// IS-GPS-200 20.3.3.3.3.2: an L1-only user applies (dt_sv)_L1 = dt_sv - T_GD.
    #[test]
    fn group_delay_convention() {
        let eph = Ephemeris {
            tgd: 1.0e-8,
            sqrt_a: 5153.0,
            ..Default::default()
        };
        assert!((eph.clock_offset(0.0) + 1.0e-8).abs() < 1e-15);
    }

    #[test]
    fn clock_inverse() {
        let eph = sample_eph();
        let t_sv = eph.toc + 100.0;
        let t = eph.sv_time_to_gps(t_sv);
        assert!((t + eph.clock_offset(t) - t_sv).abs() < 1e-12);
    }

    #[test]
    fn calendar_conversions() {
        // GPS epoch
        assert_eq!(gps_week_sow(1980, 1, 6, 0, 0, 0.0), (0, 0.0));
        // 2013-04-04 is the Thursday of GPS week 1734 (IGS product igs17344)
        let (w, s) = gps_week_sow(2013, 4, 4, 6, 15, 0.0);
        assert_eq!(w, 1734);
        assert_eq!(s, 4.0 * 86_400.0 + 6.0 * 3600.0 + 15.0 * 60.0);
        assert_eq!(gps_to_calendar(w, s), "2013-04-04 06:15:00.000");
        // week rollover dates
        assert_eq!(gps_week_sow(1999, 8, 22, 0, 0, 0.0).0, 1024);
        assert_eq!(gps_week_sow(2019, 4, 7, 0, 0, 0.0).0, 2048);
    }
}
