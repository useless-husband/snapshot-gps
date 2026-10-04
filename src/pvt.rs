//! Position and receiver clock from pseudoranges by iterative least squares.
//!
//! For each satellite: raw pseudorange rho = c (t_rcv - t_sv); the satellite
//! position at the GPS time of transmission; Earth rotation during the
//! flight (Sagnac: rotate the satellite about z by w_e * tau); the satellite
//! clock (polynomial + relativistic term - T_GD); Klobuchar ionosphere and
//! Saastamoinen troposphere once the position is near the ground. Then
//! linearise rho_i = |r_i - x| + b around the current x and iterate.

use crate::atmos::{klobuchar, troposphere};
use crate::consts::{C, OMEGA_E};
use crate::coords::{az_el, ecef_to_geodetic, enu_matrix, norm, sub, Vec3};
use crate::ephem::Ephemeris;
use crate::navmsg::IonoParams;
use crate::util::least_squares4;

/// One pseudorange observation.
#[derive(Clone, Copy, Debug)]
pub struct Obs {
    pub prn: u8,
    /// Transmit time read from the signal (satellite clock), s of week.
    pub t_sv: f64,
    pub cn0: f64,
}

#[derive(Clone, Debug)]
pub struct SatSolution {
    pub prn: u8,
    pub az_deg: f64,
    pub el_deg: f64,
    pub pseudorange: f64,
    pub residual: f64,
    pub iono: f64,
    pub tropo: f64,
    pub sat_clock: f64,
    pub used: bool,
}

#[derive(Clone, Debug)]
pub struct Fix {
    /// Receiver clock reading at the measurement, s of week.
    pub t_rcv: f64,
    /// Velocity and clock drift from Doppler, if computed.
    pub velocity: Option<Velocity>,
    pub pos: Vec3,
    /// Receiver clock bias, m (multiply by 1/c for seconds).
    pub clock_bias: f64,
    pub gdop: f64,
    pub pdop: f64,
    pub hdop: f64,
    pub vdop: f64,
    pub tdop: f64,
    pub sats: Vec<SatSolution>,
    pub iterations: usize,
}

#[derive(Clone, Debug)]
pub struct PvtOptions {
    pub elevation_mask_deg: f64,
    pub sagnac: bool,
    pub iono: bool,
    pub tropo: bool,
}

impl Default for PvtOptions {
    fn default() -> Self {
        Self {
            elevation_mask_deg: 5.0,
            sagnac: true,
            iono: true,
            tropo: true,
        }
    }
}

/// Earth-rotation (Sagnac) correction: express the satellite position,
/// computed in the ECEF frame of the transmit instant, in the ECEF frame of
/// the receive instant by rotating it about z by -w_e * tau.
pub fn earth_rotation(sat: Vec3, tau: f64) -> Vec3 {
    let a = OMEGA_E * tau;
    let (s, c) = a.sin_cos();
    [c * sat[0] + s * sat[1], -s * sat[0] + c * sat[1], sat[2]]
}

/// Solve one epoch. `x0` is the starting point (use [0,0,0] without a prior).
pub fn solve(
    obs: &[Obs],
    ephs: &dyn Fn(u8) -> Option<Ephemeris>,
    iono: Option<&IonoParams>,
    t_rcv: f64,
    x0: [f64; 4],
    opt: &PvtOptions,
) -> Option<Fix> {
    struct Prep {
        prn: u8,
        sat: Vec3,
        clk: f64,
        rho: f64,
    }
    let mut prep = Vec::new();
    for o in obs {
        let Some(eph) = ephs(o.prn) else { continue };
        let t = eph.sv_time_to_gps(o.t_sv);
        let st = eph.position(t);
        prep.push(Prep {
            prn: o.prn,
            sat: st.pos,
            clk: eph.clock_offset(t),
            rho: C * (t_rcv - o.t_sv),
        });
    }
    if prep.len() < 4 {
        return None;
    }
    let mut x = x0;
    let mut iterations = 0;
    let mut sols: Vec<SatSolution> = Vec::new();
    let mut q = [[0.0; 4]; 4];
    let mut converged = false;
    for it in 0..20 {
        iterations = it + 1;
        let rx: Vec3 = [x[0], x[1], x[2]];
        let near_ground = norm(rx) > 6.0e6;
        let geo = ecef_to_geodetic(rx);
        let mut h = Vec::new();
        let mut y = Vec::new();
        sols.clear();
        for p in &prep {
            let tau = if near_ground { norm(sub(p.sat, rx)) / C } else { 0.075 };
            let sat = if opt.sagnac { earth_rotation(p.sat, tau) } else { p.sat };
            let d = sub(sat, rx);
            let r = norm(d);
            let (az, el) = if near_ground {
                az_el(rx, sat)
            } else {
                (0.0, std::f64::consts::FRAC_PI_2)
            };
            let (mut i_m, mut t_m) = (0.0, 0.0);
            if near_ground {
                if opt.iono {
                    if let Some(io) = iono {
                        i_m = klobuchar(io, geo, az, el, t_rcv - x[3] / C);
                    }
                }
                if opt.tropo {
                    t_m = troposphere(geo, el);
                }
            }
            let used = !near_ground || el.to_degrees() >= opt.elevation_mask_deg;
            let corrected = p.rho + C * p.clk - i_m - t_m;
            let res = corrected - (r + x[3]);
            if used {
                h.push([-d[0] / r, -d[1] / r, -d[2] / r, 1.0]);
                y.push(res);
            }
            sols.push(SatSolution {
                prn: p.prn,
                az_deg: az.to_degrees(),
                el_deg: el.to_degrees(),
                pseudorange: p.rho,
                residual: res,
                iono: i_m,
                tropo: t_m,
                sat_clock: C * p.clk,
                used,
            });
        }
        if h.len() < 4 {
            return None;
        }
        let (dx, qq) = least_squares4(&h, &y)?;
        q = qq;
        for k in 0..4 {
            x[k] += dx[k];
        }
        if (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]).sqrt() < 1e-4 && near_ground {
            converged = true;
            break;
        }
    }
    if !converged {
        return None;
    }
    // residuals at the final point (the loop's are from before the last step)
    let rx: Vec3 = [x[0], x[1], x[2]];
    for s in sols.iter_mut() {
        let p = prep.iter().find(|p| p.prn == s.prn).unwrap();
        let tau = norm(sub(p.sat, rx)) / C;
        let sat = if opt.sagnac { earth_rotation(p.sat, tau) } else { p.sat };
        let r = norm(sub(sat, rx));
        s.residual = p.rho + C * p.clk - s.iono - s.tropo - (r + x[3]);
    }
    // DOP in local east-north-up
    let m = enu_matrix(ecef_to_geodetic(rx));
    let mut qe = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut v = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    v += m[i][a] * q[a][b] * m[j][b];
                }
            }
            qe[i][j] = v;
        }
    }
    let (e, n, u, t) = (qe[0][0], qe[1][1], qe[2][2], q[3][3]);
    Some(Fix {
        t_rcv,
        velocity: None,
        pos: rx,
        clock_bias: x[3],
        gdop: (e + n + u + t).sqrt(),
        pdop: (e + n + u).sqrt(),
        hdop: (e + n).sqrt(),
        vdop: u.sqrt(),
        tdop: t.sqrt(),
        sats: sols,
        iterations,
    })
}

/// Receiver velocity (ECEF, m/s) and clock drift (m/s, i.e. c times s/s)
/// from carrier Doppler, given a position fix.
///
/// Model: -c f_D / f_L1 = (v_sat - v_rx) . e + c (drift_rx - drift_sat),
/// with e the unit line-of-sight vector. Satellite velocity comes from
/// differencing the ephemeris positions over +-0.5 s, its clock drift from
/// differencing the clock model.
#[derive(Clone, Copy, Debug)]
pub struct Velocity {
    pub vel: Vec3,
    pub drift: f64,
    pub rms_residual: f64,
}

pub fn solve_velocity(
    fix: &Fix,
    dopplers: &[(u8, f64)],
    ephs: &dyn Fn(u8) -> Option<Ephemeris>,
    obs: &[Obs],
) -> Option<Velocity> {
    use crate::consts::F_L1;
    let mut h = Vec::new();
    let mut y = Vec::new();
    for (prn, fd) in dopplers {
        let Some(s) = fix.sats.iter().find(|s| s.prn == *prn && s.used) else {
            continue;
        };
        let Some(eph) = ephs(*prn) else { continue };
        let Some(o) = obs.iter().find(|o| o.prn == *prn) else {
            continue;
        };
        let t = eph.sv_time_to_gps(o.t_sv);
        let p0 = eph.position(t - 0.5).pos;
        let p1 = eph.position(t + 0.5).pos;
        let vs = sub(p1, p0);
        let ds = eph.clock_offset(t + 0.5) - eph.clock_offset(t - 0.5);
        let pos = eph.position(t).pos;
        let tau = norm(sub(pos, fix.pos)) / C;
        let d = sub(earth_rotation(pos, tau), fix.pos);
        let r = norm(d);
        let e = [d[0] / r, d[1] / r, d[2] / r];
        let _ = s;
        // y = -c fD/fL1 - vs.e + c ds  =  -vr.e + drift
        let yy = -C * fd / F_L1 - (vs[0] * e[0] + vs[1] * e[1] + vs[2] * e[2]) + C * ds;
        h.push([-e[0], -e[1], -e[2], 1.0]);
        y.push(yy);
    }
    if h.len() < 4 {
        return None;
    }
    let (x, _) = crate::util::least_squares4(&h, &y)?;
    let res: f64 = h
        .iter()
        .zip(&y)
        .map(|(r, yy)| {
            let m = r[0] * x[0] + r[1] * x[1] + r[2] * x[2] + x[3];
            (yy - m) * (yy - m)
        })
        .sum::<f64>()
        / h.len() as f64;
    Some(Velocity {
        vel: [x[0], x[1], x[2]],
        drift: x[3],
        rms_residual: res.sqrt(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coords::{geodetic_to_ecef, Geodetic};
    use crate::synth::visible_constellation;

    /// Exact pseudoranges built with the inertial-frame light-time solution
    /// must give back the receiver position and clock.
    #[test]
    fn recovers_position_from_perfect_pseudoranges() {
        let g = Geodetic::from_deg(25.03, 121.56, 30.0);
        let rx = geodetic_to_ecef(g);
        let t_rx = 300_000.0;
        let bias = 1.5e-3; // receiver clock ahead of GPS by 1.5 ms
        let ephs = visible_constellation(g, 2000, t_rx, 10.0, 9);
        assert!(ephs.len() >= 5);
        let mut obs = Vec::new();
        for e in &ephs {
            // light time in the inertial frame of the receive instant
            let mut tau = 0.07;
            for _ in 0..8 {
                let sat = e.position(t_rx - tau).pos;
                let s_i = {
                    let a = -OMEGA_E * tau;
                    let (s, c) = a.sin_cos();
                    [c * sat[0] - s * sat[1], s * sat[0] + c * sat[1], sat[2]]
                };
                tau = norm(sub(s_i, rx)) / C;
            }
            let t_tx = t_rx - tau;
            obs.push(Obs {
                prn: e.prn,
                t_sv: t_tx + e.clock_offset(t_tx),
                cn0: 45.0,
            });
        }
        let lookup = |p: u8| ephs.iter().find(|e| e.prn == p).cloned();
        let opt = PvtOptions {
            iono: false,
            tropo: false,
            ..Default::default()
        };
        let fix = solve(&obs, &lookup, None, t_rx + bias, [0.0; 4], &opt).unwrap();
        let err = norm(sub(fix.pos, rx));
        // Times are f64 seconds of week; one ulp at 3e5 s is 58 ps = 1.7 cm of
        // range, so centimetres are the floor of this representation.
        assert!(err < 0.1, "position error {err} m");
        assert!((fix.clock_bias / C - bias).abs() < 1e-9);
        assert!(fix.gdop > 1.0 && fix.gdop < 10.0);
        for s in &fix.sats {
            assert!(s.residual.abs() < 0.05);
        }
        // without the Earth-rotation correction the same data are off by metres
        let bad = solve(
            &obs,
            &lookup,
            None,
            t_rx + bias,
            [0.0; 4],
            &PvtOptions { sagnac: false, ..opt },
        )
        .unwrap();
        assert!(norm(sub(bad.pos, rx)) > 5.0);
    }
}
