//! Coarse-time navigation (CTN): a position from code phases alone.
//!
//! A snapshot gives, for each satellite, only the sub-millisecond part of the
//! satellite clock time at which the signal arriving at the epoch sample was
//! sent (`phi`, 0..1 ms). The whole milliseconds, the receive time and the
//! position are all unknown. Following van Diggelen ("A-GPS", ch. 4) and
//! SnapperGPS (Beuchert & Rogers 2021, sec. 3.4):
//!
//! 1. Predict each satellite's transmit time from a coarse position and a
//!    coarse time. Pick the strongest satellite as the reference and choose
//!    the whole milliseconds of every other satellite so that its pseudorange
//!    agrees with the prediction *relative to the reference*. This is right as
//!    long as the prior errors move the relative ranges by less than half a
//!    millisecond of light travel (150 km).
//! 2. Solve five unknowns by Gauss-Newton: position (3), a common bias `b`
//!    (metres; it absorbs the receiver's unknown sub-millisecond clock and the
//!    reference's whole-millisecond guess) and the coarse-time error `dt`
//!    (seconds; it is observable because each satellite moves at a different
//!    range rate, up to ~800 m/s).
//! 3. Redo step 1 from the new state until the whole milliseconds stop
//!    changing, then check the residuals. If they are too large, drop one or
//!    two satellites (every combination) and keep the plausible subset with
//!    the smallest residuals.
//!
//! The firmware in `fw/` is a line-by-line port of this file; keep them in
//! step.

use crate::atmos::klobuchar;
use crate::consts::{wrap_week, C, F_REL};
use crate::coords::{dot, ecef_to_geodetic, enu_matrix, norm, sub, Geodetic, Vec3};
use crate::ephem::Ephemeris;
use crate::navmsg::IonoParams;
use crate::pvt::earth_rotation;
use crate::util::invert;

/// One millisecond, the C/A code period.
pub const MS: f64 = 1e-3;

/// Code-phase observation of one satellite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CodeObs {
    pub prn: u8,
    /// Satellite clock time of the signal at the epoch, modulo 1 ms, s.
    pub phi: f64,
    /// Detection strength (peak / mean); the strongest is the reference.
    pub metric: f64,
}

#[derive(Clone, Debug)]
pub struct CtnConfig {
    pub iono: Option<IonoParams>,
    pub tropo: bool,
    /// Largest acceptable RMS residual for a fix with redundancy, m.
    pub max_rms_m: f64,
    /// A fix further than this from the prior is implausible, m.
    pub max_offset_m: f64,
    /// A coarse-time correction larger than this is implausible, s.
    pub max_dt_s: f64,
    /// Fewest satellites in a solution (5 unknowns).
    pub min_sats: usize,
    /// Most satellites the outlier search may drop.
    pub max_drop: usize,
}

impl Default for CtnConfig {
    fn default() -> Self {
        Self {
            iono: None,
            tropo: true,
            max_rms_m: 60.0,
            max_offset_m: 400e3,
            max_dt_s: 600.0,
            min_sats: 5,
            max_drop: 2,
        }
    }
}

#[derive(Clone, Debug)]
pub struct CtnFix {
    pub pos: Vec3,
    pub bias_m: f64,
    /// Estimated correction to the coarse time, s.
    pub dt_s: f64,
    pub prns: Vec<u8>,
    pub residuals: Vec<f64>,
    pub rms_m: f64,
    pub hdop: f64,
    pub iterations: usize,
    /// Passed the residual and plausibility checks.
    pub ok: bool,
    /// Satellites dropped by the outlier search.
    pub dropped: Vec<u8>,
}

/// Geometry of one satellite for a receiver at `p` and true time `t`.
#[derive(Clone, Copy, Debug)]
pub struct SatGeom {
    /// Predicted satellite clock time of transmission, s of week.
    pub t_sv: f64,
    /// Unit vector receiver -> satellite.
    pub los: Vec3,
    pub range: f64,
    /// Range rate for a static receiver, m/s.
    pub range_rate: f64,
    /// Ionosphere + troposphere, m.
    pub atm: f64,
    /// Satellite clock offset, s.
    pub clk: f64,
    pub el: f64,
    pub az: f64,
}

/// Simple elevation-only troposphere: 2.47 m at zenith, 1/(sin e + 0.0121)
/// mapping. Snapshot heights are unknown until solved, so a height-dependent
/// model buys little here.
pub fn tropo_simple(el: f64) -> f64 {
    if el <= 0.0 {
        0.0
    } else {
        2.47 / (el.sin() + 0.0121)
    }
}

/// The receiver point with its geodetic coordinates and local frame,
/// computed once per iteration and shared by all satellites.
#[derive(Clone, Copy, Debug)]
pub struct RxFrame {
    pub p: Vec3,
    pub geo: Geodetic,
    pub enu: [[f64; 3]; 3],
    /// Atmospheric corrections only make sense near the ground.
    pub near_ground: bool,
}

impl RxFrame {
    pub fn new(p: Vec3) -> Self {
        let geo = ecef_to_geodetic(p);
        Self {
            p,
            geo,
            enu: enu_matrix(geo),
            near_ground: norm(p) > 6.0e6,
        }
    }
}

/// Satellite geometry seen from `rx` at GPS time `t`. The orbit is
/// evaluated once, 75 ms before `t`, with its velocity; the light time is
/// then found by three fixed-point steps that move the satellite linearly
/// along that velocity (the flight time lies within 10 ms of 75 ms, so the
/// neglected acceleration term is under 0.1 mm) and rotate it for the Earth's
/// rotation during the flight. Azimuth and elevation are taken in the
/// receiver's local frame; the satellite clock uses the eccentric anomaly of
/// the same orbit evaluation; the range rate is velocity . line of sight.
pub fn sat_geom(eph: &Ephemeris, rx: &RxFrame, t: f64, cfg: &CtnConfig) -> SatGeom {
    const TAU0: f64 = 0.075;
    let p = rx.p;
    let (st, vel) = eph.position_velocity(t - TAU0);
    let mut tau = TAU0;
    let mut sat = [0.0; 3];
    for _ in 0..3 {
        let dtau = tau - TAU0;
        let pos = [
            st.pos[0] - vel[0] * dtau,
            st.pos[1] - vel[1] * dtau,
            st.pos[2] - vel[2] * dtau,
        ];
        sat = earth_rotation(pos, tau);
        tau = norm(sub(sat, p)) / C;
    }
    let d = sub(sat, p);
    let range = norm(d);
    let los = [d[0] / range, d[1] / range, d[2] / range];
    let m = &rx.enu;
    let (e, n, u) = (dot(m[0], d), dot(m[1], d), dot(m[2], d));
    let mut az = e.atan2(n);
    if az < 0.0 {
        az += 2.0 * std::f64::consts::PI;
    }
    let el = u.atan2((e * e + n * n).sqrt());
    let mut atm = 0.0;
    if rx.near_ground {
        if let Some(io) = &cfg.iono {
            atm += klobuchar(io, rx.geo, az, el, t);
        }
        if cfg.tropo {
            atm += tropo_simple(el);
        }
    }
    let t_tx = t - (range + atm) / C;
    let dtc = wrap_week(t_tx - eph.toc);
    let clk =
        eph.af0 + eph.af1 * dtc + eph.af2 * dtc * dtc + F_REL * eph.e * eph.sqrt_a * st.ecc_anomaly.sin() - eph.tgd;
    let range_rate = vel[0] * los[0] + vel[1] * los[1] + vel[2] * los[2];
    SatGeom {
        t_sv: t_tx + clk,
        los,
        range,
        range_rate,
        atm,
        clk,
        el,
        az,
    }
}

/// Wrap a time difference to (-0.5, 0.5] ms.
pub fn wrap_ms(x: f64) -> f64 {
    x - (x / MS).round() * MS
}

/// Solve with exactly the observations `obs` (no outlier search).
/// `ephs[i]` belongs to `obs[i]`; `t_c` is the coarse time of the epoch.
/// The iteration starts from `init` (position, time correction) if given,
/// else from the prior; the plausibility checks always refer to the prior.
pub fn solve_set(
    obs: &[CodeObs],
    ephs: &[&Ephemeris],
    t_c: f64,
    prior: Vec3,
    init: Option<(Vec3, f64)>,
    cfg: &CtnConfig,
) -> Option<CtnFix> {
    let n = obs.len();
    if n < cfg.min_sats.max(5) {
        return None;
    }
    // reference: strongest (first on ties)
    let mut r = 0;
    for i in 1..n {
        if obs[i].metric > obs[r].metric {
            r = i;
        }
    }
    let (mut p, mut dt) = init.unwrap_or((prior, 0.0));
    let mut b = 0.0;
    let mut whole: Vec<i64> = Vec::new();
    let mut rho = vec![0.0; n];
    let mut iterations = 0;
    let mut q = [[0.0; 5]; 5];
    let mut res = vec![0.0; n];
    for _outer in 0..4 {
        // 1. whole milliseconds relative to the reference
        let rx = RxFrame::new(p);
        let geo: Vec<SatGeom> = (0..n).map(|i| sat_geom(ephs[i], &rx, t_c + dt, cfg)).collect();
        let off = wrap_ms(obs[r].phi - geo[r].t_sv);
        let new_whole: Vec<i64> = (0..n)
            .map(|i| ((geo[i].t_sv + off - obs[i].phi) / MS).round() as i64)
            .collect();
        if new_whole == whole {
            break;
        }
        whole = new_whole;
        // rho = c (t_c - whole * 1 ms - phi), formed from small numbers: t_c
        // is ~4e5 s, where one f64 step is ~2 cm of light travel. The
        // rounding of t_c_frac is common to all satellites and goes into b.
        let t_c_ms = (t_c / MS).floor();
        let t_c_frac = t_c - t_c_ms * MS;
        for i in 0..n {
            rho[i] = C * ((t_c_ms - whole[i] as f64) * MS + (t_c_frac - obs[i].phi));
        }
        b = -C * (dt + off);
        // 2. Gauss-Newton on (x, y, z, b, dt)
        for _ in 0..10 {
            iterations += 1;
            let mut hth = [[0.0; 5]; 5];
            let mut hty = [0.0; 5];
            let rx = RxFrame::new(p);
            for i in 0..n {
                let g = sat_geom(ephs[i], &rx, t_c + dt, cfg);
                res[i] = rho[i] - (g.range + g.atm - C * g.clk + b);
                let h = [-g.los[0], -g.los[1], -g.los[2], 1.0, g.range_rate];
                for j in 0..5 {
                    hty[j] += h[j] * res[i];
                    for k in 0..5 {
                        hth[j][k] += h[j] * h[k];
                    }
                }
            }
            q = invert(hth)?;
            let mut dx = [0.0; 5];
            for j in 0..5 {
                for k in 0..5 {
                    dx[j] += q[j][k] * hty[k];
                }
            }
            p = [p[0] + dx[0], p[1] + dx[1], p[2] + dx[2]];
            b += dx[3];
            dt += dx[4];
            if !(p[0].is_finite() && p[1].is_finite() && p[2].is_finite() && dt.is_finite()) || norm(p) > 1e8 {
                return None;
            }
            let step = (dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2] + dx[3] * dx[3]).sqrt() + 1e3 * dx[4].abs();
            if step < 1e-4 {
                break;
            }
        }
    }
    // final residuals at the solution
    let mut ss = 0.0;
    let rx = RxFrame::new(p);
    for i in 0..n {
        let g = sat_geom(ephs[i], &rx, t_c + dt, cfg);
        res[i] = rho[i] - (g.range + g.atm - C * g.clk + b);
        ss += res[i] * res[i];
    }
    let rms = (ss / n as f64).sqrt();
    let geo = rx.geo;
    let m = rx.enu;
    let mut qe = [[0.0; 3]; 3];
    for a in 0..3 {
        for c in 0..3 {
            let mut s = 0.0;
            for j in 0..3 {
                for k in 0..3 {
                    s += m[a][j] * q[j][k] * m[c][k];
                }
            }
            qe[a][c] = s;
        }
    }
    let hdop = (qe[0][0] + qe[1][1]).max(0.0).sqrt();
    let plausible =
        geo.h > -500.0 && geo.h < 10_000.0 && norm(sub(p, prior)) <= cfg.max_offset_m && dt.abs() <= cfg.max_dt_s;
    let ok = plausible && (n == 5 || rms <= cfg.max_rms_m);
    Some(CtnFix {
        pos: p,
        bias_m: b,
        dt_s: dt,
        prns: obs.iter().map(|o| o.prn).collect(),
        residuals: res,
        rms_m: rms,
        hdop,
        iterations,
        ok,
        dropped: Vec::new(),
    })
}

/// Solve with outlier search. All satellites first; if that fails the
/// checks, every subset with one satellite dropped, then two, keeping the
/// passing subset with the smallest RMS. Then, as in SnapperGPS's LS-SAC,
/// try all satellites again starting from that subset's solution: a
/// satellite whose whole milliseconds were only guessed wrong from the
/// prior fits now and is kept. Returns the all-satellite attempt (with
/// `ok == false`) if nothing passes.
pub fn solve(obs: &[CodeObs], ephs: &[&Ephemeris], t_c: f64, prior: Vec3, cfg: &CtnConfig) -> Option<CtnFix> {
    let n = obs.len();
    let first = solve_set(obs, ephs, t_c, prior, None, cfg);
    if first.as_ref().is_some_and(|f| f.ok) {
        return first;
    }
    for drop in 1..=cfg.max_drop {
        if n < drop + cfg.min_sats.max(5) {
            break;
        }
        let mut best: Option<CtnFix> = None;
        for_each_subset(n, drop, &mut |out: &[usize]| {
            let keep: Vec<usize> = (0..n).filter(|i| !out.contains(i)).collect();
            let o: Vec<CodeObs> = keep.iter().map(|&i| obs[i]).collect();
            let e: Vec<&Ephemeris> = keep.iter().map(|&i| ephs[i]).collect();
            if let Some(mut f) = solve_set(&o, &e, t_c, prior, None, cfg) {
                if f.ok && best.as_ref().is_none_or(|b| f.rms_m < b.rms_m) {
                    f.dropped = out.iter().map(|&i| obs[i].prn).collect();
                    best = Some(f);
                }
            }
        });
        if let Some(b) = best {
            if let Some(all) = solve_set(obs, ephs, t_c, prior, Some((b.pos, b.dt_s)), cfg) {
                if all.ok {
                    return Some(all);
                }
            }
            return Some(b);
        }
    }
    first
}

/// Call `f` with every `k`-element subset of 0..n in lexicographic order.
pub fn for_each_subset(n: usize, k: usize, f: &mut dyn FnMut(&[usize])) {
    let mut idx: Vec<usize> = (0..k).collect();
    if k == 0 || k > n {
        return;
    }
    loop {
        f(&idx);
        let mut i = k;
        while i > 0 && idx[i - 1] == n - k + i - 1 {
            i -= 1;
        }
        if i == 0 {
            return;
        }
        idx[i - 1] += 1;
        for j in i..k {
            idx[j] = idx[j - 1] + 1;
        }
    }
}

/// Doppler (Hz) a static receiver at `p` sees at time `t`.
pub fn predicted_doppler(eph: &Ephemeris, p: Vec3, t: f64, cfg: &CtnConfig) -> (f64, SatGeom) {
    let g = sat_geom(eph, &RxFrame::new(p), t, cfg);
    (-g.range_rate * crate::consts::F_L1 / C, g)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subsets_in_order() {
        let mut v = Vec::new();
        for_each_subset(4, 2, &mut |s| v.push(s.to_vec()));
        assert_eq!(
            v,
            vec![vec![0, 1], vec![0, 2], vec![0, 3], vec![1, 2], vec![1, 3], vec![2, 3]]
        );
        let mut count = 0;
        for_each_subset(9, 2, &mut |_| count += 1);
        assert_eq!(count, 36);
    }

    #[test]
    fn wrap_is_symmetric() {
        assert!((wrap_ms(0.7e-3) + 0.3e-3).abs() < 1e-15);
        assert!((wrap_ms(-0.7e-3) - 0.3e-3).abs() < 1e-15);
        assert!((wrap_ms(5.2e-3) - 0.2e-3).abs() < 1e-12);
    }
}
