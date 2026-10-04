//! Readers for two public reference formats, used only to *check* the
//! receiver against independent data:
//!
//! * RINEX 2 GPS navigation files (broadcast ephemerides logged by IGS
//!   stations) — the receiver's own decoded ephemeris must match them;
//! * SP3-c precise orbits (IGS final product) — satellite positions computed
//!   from the broadcast ephemeris must agree with them to a few metres.

use crate::ephem::{gps_week_sow, Ephemeris};

fn num(s: &str) -> f64 {
    let t = s.trim().replace(['D', 'd'], "E");
    if t.is_empty() {
        0.0
    } else {
        t.parse().unwrap_or(f64::NAN)
    }
}

fn field(line: &str, a: usize, b: usize) -> &str {
    let b = b.min(line.len());
    if a >= b {
        ""
    } else {
        &line[a..b]
    }
}

/// Parse a RINEX 2.x GPS navigation file into ephemerides.
pub fn parse_rinex_nav(text: &str) -> Vec<Ephemeris> {
    let mut lines = text.lines();
    for l in lines.by_ref() {
        if l.contains("END OF HEADER") {
            break;
        }
    }
    let body: Vec<&str> = lines.collect();
    let mut out = Vec::new();
    for rec in body.chunks(8) {
        if rec.len() < 8 {
            break;
        }
        let l0 = rec[0];
        let prn = field(l0, 0, 2).trim().parse::<u8>().unwrap_or(0);
        let yy = field(l0, 2, 5).trim().parse::<i64>().unwrap_or(0);
        let mo = field(l0, 5, 8).trim().parse::<i64>().unwrap_or(0);
        let dd = field(l0, 8, 11).trim().parse::<i64>().unwrap_or(0);
        let hh = field(l0, 11, 14).trim().parse::<i64>().unwrap_or(0);
        let mi = field(l0, 14, 17).trim().parse::<i64>().unwrap_or(0);
        let ss = num(field(l0, 17, 22));
        let year = if yy < 80 { 2000 + yy } else { 1900 + yy };
        let (_, toc) = gps_week_sow(year, mo, dd, hh, mi, ss);
        let v = |l: usize, k: usize| -> f64 {
            let line = rec[l];
            num(field(line, 3 + 19 * k, 22 + 19 * k))
        };
        let e = Ephemeris {
            prn,
            toc,
            af0: num(field(l0, 22, 41)),
            af1: num(field(l0, 41, 60)),
            af2: num(field(l0, 60, 79)),
            iode: v(1, 0) as u8,
            crs: v(1, 1),
            dn: v(1, 2),
            m0: v(1, 3),
            cuc: v(2, 0),
            e: v(2, 1),
            cus: v(2, 2),
            sqrt_a: v(2, 3),
            toe: v(3, 0),
            cic: v(3, 1),
            omega0: v(3, 2),
            cis: v(3, 3),
            i0: v(4, 0),
            crc: v(4, 1),
            omega: v(4, 2),
            omega_dot: v(4, 3),
            idot: v(5, 0),
            week: v(5, 2) as u32,
            ura: 0,
            health: v(6, 1) as u8,
            tgd: v(6, 2),
            iodc: v(6, 3) as u16,
            fit_flag: 0,
        };
        out.push(e);
    }
    out
}

/// Ionosphere coefficients from a RINEX 2 navigation header, if present.
pub fn parse_rinex_iono(text: &str) -> Option<([f64; 4], [f64; 4])> {
    let mut a = None;
    let mut b = None;
    for l in text.lines() {
        let vals = || [0, 1, 2, 3].map(|k| num(field(l, 2 + 12 * k, 14 + 12 * k)));
        if l.contains("ION ALPHA") {
            a = Some(vals());
        } else if l.contains("ION BETA") {
            b = Some(vals());
        } else if l.contains("END OF HEADER") {
            break;
        }
    }
    Some((a?, b?))
}

/// One SP3 record: satellite position (m, ECEF, centre of mass) and clock (s).
#[derive(Clone, Copy, Debug)]
pub struct Sp3Point {
    pub prn: u8,
    pub sow: f64,
    pub pos: [f64; 3],
    pub clock: f64,
}

/// Parse GPS satellites from an SP3-c file.
pub fn parse_sp3(text: &str) -> Vec<Sp3Point> {
    let mut out = Vec::new();
    let mut sow = f64::NAN;
    for l in text.lines() {
        if let Some(rest) = l.strip_prefix("* ") {
            let p: Vec<f64> = rest.split_whitespace().map(num).collect();
            if p.len() >= 6 {
                sow = gps_week_sow(
                    p[0] as i64,
                    p[1] as i64,
                    p[2] as i64,
                    p[3] as i64,
                    p[4] as i64,
                    p[5],
                )
                .1;
            }
        } else if l.starts_with("PG") && !sow.is_nan() {
            let prn = field(l, 2, 4).trim().parse::<u8>().unwrap_or(0);
            let x = num(field(l, 4, 18)) * 1e3;
            let y = num(field(l, 18, 32)) * 1e3;
            let z = num(field(l, 32, 46)) * 1e3;
            let c = num(field(l, 46, 60)) * 1e-6;
            out.push(Sp3Point {
                prn,
                sow,
                pos: [x, y, z],
                clock: c,
            });
        }
    }
    out
}

/// Lagrange interpolation of SP3 positions (and clock) for `prn` at `sow`,
/// using `order + 1` points centred on the request.
pub fn sp3_interpolate(points: &[Sp3Point], prn: u8, sow: f64, order: usize) -> Option<([f64; 3], f64)> {
    let pts: Vec<&Sp3Point> = points.iter().filter(|p| p.prn == prn).collect();
    if pts.len() < order + 1 {
        return None;
    }
    let idx = pts.iter().position(|p| p.sow >= sow)?;
    let start = idx.saturating_sub(order.div_ceil(2)).min(pts.len() - order - 1);
    let win = &pts[start..start + order + 1];
    let mut pos = [0.0; 3];
    let mut clk = 0.0;
    for (j, pj) in win.iter().enumerate() {
        let mut l = 1.0;
        for (m, pm) in win.iter().enumerate() {
            if m != j {
                l *= (sow - pm.sow) / (pj.sow - pm.sow);
            }
        }
        for k in 0..3 {
            pos[k] += l * pj.pos[k];
        }
        clk += l * pj.clock;
    }
    Some((pos, clk))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_rinex_record() {
        // A real excerpt of the IGS broadcast file brdc0940.13n (2013-04-04).
        let text = include_str!("../tests/data/brdc0940_excerpt.13n");
        let ephs = parse_rinex_nav(text);
        assert_eq!(ephs.len(), 10);
        // " 1 13  4  4  8  0  0.0 1.312186941500D-05 3.410605131650D-12 ..."
        let e = ephs.iter().find(|e| e.prn == 1 && e.toc == 4.0 * 86_400.0 + 8.0 * 3600.0).unwrap();
        assert_eq!(e.af0, 1.312186941500e-5);
        assert_eq!(e.af1, 3.410605131650e-12);
        assert_eq!(e.week, 1734);
        assert!(e.sqrt_a > 5150.0 && e.sqrt_a < 5160.0);
        assert!(e.e > 0.0 && e.e < 0.03);
        let (a, b) = parse_rinex_iono(text).unwrap();
        assert_eq!(a, [2.142e-8, 1.49e-8, -1.192e-7, -5.96e-8]);
        assert_eq!(b, [1.208e5, 3.277e4, -2.621e5, 1.311e5]);
    }

    #[test]
    fn sp3_interpolation_of_a_line() {
        let pts: Vec<Sp3Point> = (0..10)
            .map(|i| Sp3Point {
                prn: 5,
                sow: i as f64 * 900.0,
                pos: [i as f64, 2.0 * i as f64, (i * i) as f64],
                clock: 0.0,
            })
            .collect();
        let (p, _) = sp3_interpolate(&pts, 5, 1350.0, 8).unwrap();
        assert!((p[0] - 1.5).abs() < 1e-9 && (p[2] - 2.25).abs() < 1e-9);
    }
}
