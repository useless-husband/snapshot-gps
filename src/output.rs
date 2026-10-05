//! Result files: a tiny JSON writer (no serde) and CSV dumps for the plots.

use crate::coords::{ecef_to_enu, ecef_to_geodetic, geodetic_to_ecef, Geodetic, Vec3};
use crate::receiver::RunResult;
use crate::util::mean_std;
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;

/// Minimal JSON value.
pub enum J {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn obj(kv: Vec<(&str, J)>) -> J {
        J::Obj(kv.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
    }
    pub fn s(v: &str) -> J {
        J::Str(v.to_string())
    }
    pub fn n(v: f64) -> J {
        if v.is_finite() {
            J::Num(v)
        } else {
            J::Null
        }
    }
    pub fn render(&self, out: &mut String, indent: usize) {
        let pad = |o: &mut String, n: usize| o.push_str(&" ".repeat(n));
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Num(v) => {
                if v.fract() == 0.0 && v.abs() < 1e15 {
                    let _ = write!(out, "{}", *v as i64);
                } else {
                    let _ = write!(out, "{}", v);
                }
            }
            J::Str(s) => {
                out.push('"');
                for c in s.chars() {
                    match c {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        c if (c as u32) < 0x20 => {
                            let _ = write!(out, "\\u{:04x}", c as u32);
                        }
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            J::Arr(v) => {
                let simple = v.iter().all(|x| matches!(x, J::Num(_) | J::Null | J::Bool(_)));
                out.push('[');
                for (i, x) in v.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    if !simple {
                        out.push('\n');
                        pad(out, indent + 2);
                    }
                    x.render(out, indent + 2);
                }
                if !simple && !v.is_empty() {
                    out.push('\n');
                    pad(out, indent);
                }
                out.push(']');
            }
            J::Obj(kv) => {
                out.push('{');
                for (i, (k, v)) in kv.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push('\n');
                    pad(out, indent + 2);
                    J::Str(k.clone()).render(out, indent + 2);
                    out.push_str(": ");
                    v.render(out, indent + 2);
                }
                if !kv.is_empty() {
                    out.push('\n');
                    pad(out, indent);
                }
                out.push('}');
            }
        }
    }
    pub fn to_string_pretty(&self) -> String {
        let mut s = String::new();
        self.render(&mut s, 0);
        s.push('\n');
        s
    }
}

/// Position statistics over all fixes.
pub struct Summary {
    pub mean: Vec3,
    pub mean_geo: Geodetic,
    /// Horizontal and vertical standard deviation about the mean, m.
    pub std_enu: [f64; 3],
    /// Mean east/north/up offset of the fixes from the truth, m.
    pub bias_enu: Option<[f64; 3]>,
    /// RMS horizontal / vertical / 3-D error of the individual fixes vs truth.
    pub rms_h: Option<f64>,
    pub rms_v: Option<f64>,
    pub rms_3d: Option<f64>,
    pub mean_h: Option<f64>,
    pub err_of_mean_3d: Option<f64>,
}

pub fn summarise(r: &RunResult, truth: Option<Geodetic>) -> Option<Summary> {
    if r.fixes.is_empty() {
        return None;
    }
    let n = r.fixes.len() as f64;
    let mut mean = [0.0; 3];
    for f in &r.fixes {
        for k in 0..3 {
            mean[k] += f.pos[k] / n;
        }
    }
    let enu_m: Vec<Vec3> = r.fixes.iter().map(|f| ecef_to_enu(f.pos, mean)).collect();
    let std_enu = [0, 1, 2].map(|k| mean_std(&enu_m.iter().map(|e| e[k]).collect::<Vec<_>>()).1);
    let mut s = Summary {
        mean,
        mean_geo: ecef_to_geodetic(mean),
        std_enu,
        bias_enu: None,
        rms_h: None,
        rms_v: None,
        rms_3d: None,
        mean_h: None,
        err_of_mean_3d: None,
    };
    if let Some(mut g) = truth {
        let horizontal_only = g.h.is_nan();
        if horizontal_only {
            g.h = s.mean_geo.h;
        }
        let t = geodetic_to_ecef(g);
        let enu: Vec<Vec3> = r.fixes.iter().map(|f| ecef_to_enu(f.pos, t)).collect();
        let b = [0, 1, 2].map(|k| enu.iter().map(|e| e[k]).sum::<f64>() / n);
        let h2: f64 = enu.iter().map(|e| e[0] * e[0] + e[1] * e[1]).sum::<f64>() / n;
        let v2: f64 = enu.iter().map(|e| e[2] * e[2]).sum::<f64>() / n;
        s.bias_enu = Some(b);
        s.rms_h = Some(h2.sqrt());
        s.rms_v = Some(v2.sqrt());
        s.rms_3d = Some((h2 + v2).sqrt());
        s.mean_h = Some(enu.iter().map(|e| (e[0] * e[0] + e[1] * e[1]).sqrt()).sum::<f64>() / n);
        s.err_of_mean_3d = Some((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt());
        if horizontal_only {
            s.rms_v = None;
            s.rms_3d = None;
            s.err_of_mean_3d = None;
            s.bias_enu = Some([b[0], b[1], f64::NAN]);
        }
    }
    Some(s)
}

/// Rotate an ECEF vector into east/north/up at `at`.
pub fn enu_vec(v: Vec3, at: Vec3) -> Vec3 {
    let m = crate::coords::enu_matrix(ecef_to_geodetic(at));
    [0, 1, 2].map(|i| m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2])
}

fn create(dir: &Path, name: &str) -> std::io::Result<std::io::BufWriter<std::fs::File>> {
    std::fs::create_dir_all(dir)?;
    Ok(std::io::BufWriter::new(std::fs::File::create(dir.join(name))?))
}

/// Write fixes.csv, tracking CSVs (decimated), acq.csv and summary.json.
pub fn write_all(dir: &Path, r: &RunResult, truth: Option<Geodetic>, extra: Vec<(&str, J)>) -> std::io::Result<()> {
    let mean_h = summarise(r, None).map(|s| s.mean_geo.h).unwrap_or(0.0);
    let truth_filled = truth.map(|g| if g.h.is_nan() { Geodetic { h: mean_h, ..g } } else { g });
    let tref = truth_filled
        .map(geodetic_to_ecef)
        .or_else(|| summarise(r, None).map(|s| s.mean));
    // fixes
    let mut w = create(dir, "fixes.csv")?;
    writeln!(w, "t_rel_s,t_rcv_sow,x,y,z,lat_deg,lon_deg,h_m,east_m,north_m,up_m,clock_bias_m,nsat,gdop,pdop,hdop,vdop,tdop,rms_residual_m,v_east,v_north,v_up,clock_drift_ppm,sample")?;
    let fs_t0 = r.fix_samples.first().copied().unwrap_or(0.0);
    for (f, ns) in r.fixes.iter().zip(&r.fix_samples) {
        let g = ecef_to_geodetic(f.pos);
        let e = tref.map(|t| ecef_to_enu(f.pos, t)).unwrap_or([0.0; 3]);
        let used: Vec<f64> = f.sats.iter().filter(|s| s.used).map(|s| s.residual).collect();
        let rms = (used.iter().map(|x| x * x).sum::<f64>() / used.len() as f64).sqrt();
        let (ve, dr) = match &f.velocity {
            Some(v) => (enu_vec(v.vel, f.pos), v.drift / crate::consts::C * 1e6),
            None => ([f64::NAN; 3], f64::NAN),
        };
        writeln!(
            w,
            "{:.4},{:.6},{:.3},{:.3},{:.3},{:.9},{:.9},{:.3},{:.3},{:.3},{:.3},{:.3},{},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.4},{:.4},{:.4},{:.5},{:.1}",
            (ns - fs_t0) / r.fs,
            f.t_rcv,
            f.pos[0],
            f.pos[1],
            f.pos[2],
            g.lat.to_degrees(),
            g.lon.to_degrees(),
            g.h,
            e[0],
            e[1],
            e[2],
            f.clock_bias,
            used.len(),
            f.gdop,
            f.pdop,
            f.hdop,
            f.vdop,
            f.tdop,
            rms,
            ve[0],
            ve[1],
            ve[2],
            dr,
            ns
        )?;
    }
    // per-satellite residuals over time
    let mut w = create(dir, "residuals.csv")?;
    writeln!(w, "fix,prn,az_deg,el_deg,residual_m,iono_m,tropo_m,sat_clock_m,used")?;
    for (i, f) in r.fixes.iter().enumerate() {
        for s in &f.sats {
            writeln!(
                w,
                "{i},{},{:.2},{:.2},{:.3},{:.3},{:.3},{:.3},{}",
                s.prn, s.az_deg, s.el_deg, s.residual, s.iono, s.tropo, s.sat_clock, s.used as u8
            )?;
        }
    }
    // acquisition
    let mut w = create(dir, "acq.csv")?;
    writeln!(
        w,
        "prn,detected,metric,threshold,doppler_hz,code_start_samples,peak_ratio,cn0_dbhz,xcorr_of"
    )?;
    let mut acq = r.acq.clone();
    acq.sort_by_key(|a| a.prn);
    for a in &acq {
        writeln!(
            w,
            "{},{},{:.2},{:.2},{:.1},{},{:.3},{:.1},{}",
            a.prn,
            a.detected as u8,
            a.metric,
            a.threshold,
            a.doppler,
            a.code_start,
            a.peak_ratio,
            a.cn0,
            a.xcorr_of.map(|p| p.to_string()).unwrap_or_default()
        )?;
    }
    // tracking: every millisecond for the first 2 s, then every 10 ms
    for ch in &r.channels {
        let mut w = create(dir, &format!("track_prn{:02}.csv", ch.acq.prn))?;
        writeln!(
            w,
            "ms,ip,qp,e,l,doppler_hz,pll_disc_cyc,fll_disc_hz,dll_disc_chip,cn0_dbhz,cos2phi,locked"
        )?;
        for (k, e) in ch.track.epochs.iter().enumerate() {
            if k < 2000 || k % 10 == 0 {
                writeln!(
                    w,
                    "{k},{:.1},{:.1},{:.1},{:.1},{:.3},{:.5},{:.3},{:.5},{:.2},{:.3},{}",
                    e.ip,
                    e.qp,
                    e.e,
                    e.l,
                    e.doppler,
                    e.pll_disc,
                    e.fll_disc,
                    e.dll_disc,
                    e.cn0,
                    e.cos2phi,
                    e.locked as u8
                )?;
            }
        }
    }
    // summary
    let sum = summarise(r, truth);
    let chans: Vec<J> = r
        .channels
        .iter()
        .map(|c| {
            let ep = &c.track.epochs;
            let locked_ms = ep.iter().filter(|e| e.locked).count();
            let cn0s: Vec<f64> = ep.iter().filter(|e| e.locked).map(|e| e.cn0 as f64).collect();
            let last_fix = r.fixes.last().and_then(|f| f.sats.iter().find(|s| s.prn == c.acq.prn));
            J::obj(vec![
                ("prn", J::n(c.acq.prn as f64)),
                ("acq_metric", J::n(c.acq.metric)),
                ("acq_doppler_hz", J::n(c.acq.doppler)),
                ("tracked_ms", J::n(ep.len() as f64)),
                ("locked_ms", J::n(locked_ms as f64)),
                ("first_lock_ms", c.first_lock.map(|k| J::n(k as f64)).unwrap_or(J::Null)),
                ("track_end", J::s(&c.track.end)),
                ("mean_cn0_dbhz", J::n(mean_std(&cn0s).0)),
                (
                    "bit_sync_votes",
                    J::Arr(vec![J::n(c.bit_sync_votes.0 as f64), J::n(c.bit_sync_votes.1 as f64)]),
                ),
                ("polarity_inverted", J::Bool(c.polarity_inverted)),
                (
                    "subframes",
                    J::Arr(c.subframes.iter().map(|s| J::n(s.sf.id as f64)).collect()),
                ),
                (
                    "subframe_words_hex",
                    J::Arr(
                        c.subframes
                            .iter()
                            .map(|s| {
                                J::s(
                                    &s.sf
                                        .raw
                                        .iter()
                                        .map(|w| format!("{w:08x}"))
                                        .collect::<Vec<_>>()
                                        .join(" "),
                                )
                            })
                            .collect(),
                    ),
                ),
                ("parity_failures", J::n(c.parity_failures as f64)),
                (
                    "acq_xcorr_suspect_of",
                    c.acq.xcorr_of.map(|p| J::n(p as f64)).unwrap_or(J::Null),
                ),
                ("rejected", c.rejected.as_ref().map(|r| J::s(r)).unwrap_or(J::Null)),
                ("ephemeris_from_signal", J::Bool(c.eph_from_signal)),
                ("has_ephemeris", J::Bool(c.eph.is_some())),
                ("iode", c.eph.as_ref().map(|e| J::n(e.iode as f64)).unwrap_or(J::Null)),
                ("toe", c.eph.as_ref().map(|e| J::n(e.toe)).unwrap_or(J::Null)),
                ("az_deg", last_fix.map(|s| J::n(s.az_deg)).unwrap_or(J::Null)),
                ("el_deg", last_fix.map(|s| J::n(s.el_deg)).unwrap_or(J::Null)),
            ])
        })
        .collect();
    let mut kv: Vec<(&str, J)> = vec![
        ("signal_seconds", J::n(r.signal_seconds)),
        (
            "stage_seconds",
            J::obj(vec![
                ("acquisition", J::n(r.times.acquisition)),
                ("tracking", J::n(r.times.tracking)),
                ("decoding", J::n(r.times.decoding)),
                ("navigation", J::n(r.times.navigation)),
            ]),
        ),
        (
            "acquired_prns",
            J::Arr(
                r.acq
                    .iter()
                    .filter(|a| a.detected)
                    .map(|a| J::n(a.prn as f64))
                    .collect(),
            ),
        ),
        ("channels", J::Arr(chans)),
        ("fixes", J::n(r.fixes.len() as f64)),
        ("gps_week", r.week.map(|w| J::n(w as f64)).unwrap_or(J::Null)),
        ("leap_seconds", r.dt_ls.map(|w| J::n(w as f64)).unwrap_or(J::Null)),
        ("iono_from_signal", J::Bool(r.iono_from_signal)),
        (
            "iono_alpha",
            r.iono
                .map(|i| J::Arr(i.alpha.iter().map(|v| J::n(*v)).collect()))
                .unwrap_or(J::Null),
        ),
        (
            "iono_beta",
            r.iono
                .map(|i| J::Arr(i.beta.iter().map(|v| J::n(*v)).collect()))
                .unwrap_or(J::Null),
        ),
        ("t0_gps_sow", r.t0_gps.map(J::n).unwrap_or(J::Null)),
    ];
    if let Some(s) = &sum {
        let dops: Vec<f64> = r.fixes.iter().map(|f| f.hdop).collect();
        let pdops: Vec<f64> = r.fixes.iter().map(|f| f.pdop).collect();
        let gdops: Vec<f64> = r.fixes.iter().map(|f| f.gdop).collect();
        let vdops: Vec<f64> = r.fixes.iter().map(|f| f.vdop).collect();
        let res: Vec<f64> = r
            .fixes
            .iter()
            .flat_map(|f| f.sats.iter().filter(|s| s.used).map(|s| s.residual))
            .collect();
        let rms_res = (res.iter().map(|x| x * x).sum::<f64>() / res.len().max(1) as f64).sqrt();
        let speeds: Vec<f64> = r
            .fixes
            .iter()
            .filter_map(|f| f.velocity.map(|v| crate::coords::norm(v.vel)))
            .collect();
        let drifts: Vec<f64> = r
            .fixes
            .iter()
            .filter_map(|f| f.velocity.map(|v| v.drift / crate::consts::C * 1e6))
            .collect();
        let vres: Vec<f64> = r
            .fixes
            .iter()
            .filter_map(|f| f.velocity.map(|v| v.rms_residual))
            .collect();
        kv.push((
            "position",
            J::obj(vec![
                ("mean_lat_deg", J::n(s.mean_geo.lat.to_degrees())),
                ("mean_lon_deg", J::n(s.mean_geo.lon.to_degrees())),
                ("mean_h_m", J::n(s.mean_geo.h)),
                ("mean_ecef", J::Arr(s.mean.iter().map(|v| J::n(*v)).collect())),
                ("std_east_m", J::n(s.std_enu[0])),
                ("std_north_m", J::n(s.std_enu[1])),
                ("std_up_m", J::n(s.std_enu[2])),
                ("mean_gdop", J::n(mean_std(&gdops).0)),
                ("mean_pdop", J::n(mean_std(&pdops).0)),
                ("mean_hdop", J::n(mean_std(&dops).0)),
                ("mean_vdop", J::n(mean_std(&vdops).0)),
                ("rms_residual_m", J::n(rms_res)),
                ("mean_speed_m_s", J::n(mean_std(&speeds).0)),
                (
                    "rms_speed_m_s",
                    J::n((speeds.iter().map(|x| x * x).sum::<f64>() / speeds.len().max(1) as f64).sqrt()),
                ),
                ("mean_clock_drift_ppm", J::n(mean_std(&drifts).0)),
                ("rms_doppler_residual_m_s", J::n(mean_std(&vres).0)),
            ]),
        ));
        if let (Some(t), Some(b)) = (truth, s.bias_enu) {
            kv.push((
                "error_vs_truth",
                J::obj(vec![
                    ("truth_lat_deg", J::n(t.lat.to_degrees())),
                    ("truth_lon_deg", J::n(t.lon.to_degrees())),
                    ("truth_h_m", J::n(t.h)),
                    ("mean_offset_east_m", J::n(b[0])),
                    ("mean_offset_north_m", J::n(b[1])),
                    ("mean_offset_up_m", J::n(b[2])),
                    (
                        "error_of_mean_position_3d_m",
                        s.err_of_mean_3d.map(J::n).unwrap_or(J::Null),
                    ),
                    ("error_of_mean_position_h_m", J::n((b[0] * b[0] + b[1] * b[1]).sqrt())),
                    ("rms_horizontal_m", J::n(s.rms_h.unwrap())),
                    ("rms_vertical_m", s.rms_v.map(J::n).unwrap_or(J::Null)),
                    ("rms_3d_m", s.rms_3d.map(J::n).unwrap_or(J::Null)),
                ]),
            ));
        }
    }
    kv.extend(extra);
    let mut w = create(dir, "summary.json")?;
    w.write_all(J::obj(kv).to_string_pretty().as_bytes())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_rendering() {
        let j = J::obj(vec![
            ("a", J::n(1.0)),
            ("b", J::Arr(vec![J::n(0.5), J::n(f64::NAN)])),
            ("c", J::s("x\"y")),
        ]);
        let s = j.to_string_pretty();
        assert!(s.contains("\"a\": 1"));
        assert!(s.contains("[0.5,null]"));
        assert!(s.contains("\"x\\\"y\""));
    }
}
