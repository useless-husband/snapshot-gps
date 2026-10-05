//! Command-line front end of the snapshot receiver:
//! `snapshot-gps fix`, `snapshot-gps calibrate`, `snapshot-gps sweep`.

use crate::Args;
use snapgps::coords::{ecef_to_enu, ecef_to_geodetic, geodetic_to_ecef, norm, sub, Geodetic};
use snapgps::ephem::Ephemeris;
use snapgps::io::{FrontEnd, SampleFormat, Signal};
use snapgps::navmsg::IonoParams;
use snapgps::output::J;
use snapgps::rinex::{parse_rinex_iono, parse_rinex_nav};
use snapgps::snapshot::acquire::{calibrate, candidates, epoch_offset, select_ephemerides, AcqSettings};
use snapgps::snapshot::capture::Snapshot;
use snapgps::snapshot::corr::{Correlate, FloatCorrelator, HwModel};
use snapgps::snapshot::ctn::CtnConfig;
use snapgps::snapshot::experiment::{csv_row, run_case, stats, Case, Reference, Setup, CSV_HEADER};
use snapgps::snapshot::process;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

pub const USAGE: &str = "
snapshot commands:
  snapshot-gps fix       --input FILE --nav RINEX --time SOW --prior LAT,LON[,H] [options]
                         one position fix from one snapshot
  snapshot-gps calibrate --input FILE --nav RINEX --time SOW --prior LAT,LON[,H] [--start S]
                         measure the front end's frequency error (wide search)
  snapshot-gps sweep     --input FILE --nav RINEX --reference out/real/fixes.csv [--out DIR]
                         the experiment: many snapshots, many settings, vs the full receiver

  --format F --fs HZ  sample format and rate (default i16iq, 4e6)
  --start S           snapshot start in the recording, s (default 10)
  --ms N              snapshot length, 1..14 ms (default 12)
  --one-bit           keep only the sign of I and Q, like a one-bit front end
  --hw                use the accelerator's bit-exact correlator model
  --time SOW          coarse GPS time (s of week) of the snapshot's first sample
  --prior LAT,LON[,H] coarse position (H defaults to 0)
  --fe-offset HZ      front-end frequency error (from calibrate)  (default 0)
  --bins N --bin-hz HZ  frequency bins per satellite             (default 3, 250)
  --mask DEG          elevation mask for the search              (default 5)
  --no-iono --no-tropo
  snapshot-gps vectors  --out DIR [--seed N]
                         accelerator test vectors (one-bit samples, jobs, expected powers)

  snapshot-gps soc-prep  --out DIR (--synthetic SEED | --input FILE --nav RINEX --time SOW --prior ...)
                         RAM data and expected output for one SoC run
  snapshot-gps soc-check --dir DIR --log FILE [--tol M] [--truth LAT,LON,H] [--json FILE]
                         compare the firmware's console log with the host

  --threads N         sweep workers                              (default 4)
  --quick             sweep: every 4th start time only
";

fn latlon(s: &str) -> Result<Geodetic, String> {
    let v: Vec<f64> = s
        .split(',')
        .map(|x| x.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("not LAT,LON[,H]: {s}"))?;
    match v.len() {
        2 => Ok(Geodetic::from_deg(v[0], v[1], 0.0)),
        3 => Ok(Geodetic::from_deg(v[0], v[1], v[2])),
        _ => Err(format!("not LAT,LON[,H]: {s}")),
    }
}

/// --ms, limited to what the accelerator (and its model) can integrate.
fn snapshot_ms(a: &Args) -> Result<usize, String> {
    let ms = a.f64("ms", 12.0)?;
    let max = snapgps::snapshot::corr::MAX_CHUNKS;
    if ms.fract() != 0.0 || ms < 1.0 || ms > max as f64 {
        return Err(format!("--ms must be a whole number of milliseconds from 1 to {max}"));
    }
    Ok(ms as usize)
}

fn open(a: &Args) -> Result<Signal, String> {
    let path = a.get("input").ok_or("--input FILE is required")?;
    let fe = FrontEnd {
        format: SampleFormat::parse(a.get("format").unwrap_or("i16iq"))?,
        fs: a.f64("fs", 4e6)?,
        f_if: 0.0,
    };
    Signal::open(Path::new(path), fe, 0).map_err(|e| format!("{path}: {e}"))
}

pub fn load_nav(path: &str) -> Result<(Vec<Ephemeris>, Option<IonoParams>), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let ephs = parse_rinex_nav(&text);
    if ephs.is_empty() {
        return Err(format!("{path}: no ephemerides"));
    }
    let iono = parse_rinex_iono(&text).map(|(alpha, beta)| IonoParams { alpha, beta });
    Ok((ephs, iono))
}

fn settings(a: &Args, iono: Option<IonoParams>) -> Result<(AcqSettings, CtnConfig), String> {
    let acq = AcqSettings {
        bins: a.f64("bins", 3.0)? as usize,
        bin_hz: a.f64("bin-hz", 250.0)?,
        fe_offset_hz: a.f64("fe-offset", 0.0)?,
        mask_deg: a.f64("mask", 5.0)?,
        ..AcqSettings::default()
    };
    let ctn = CtnConfig {
        iono: if a.flag("no-iono") { None } else { iono },
        tropo: !a.flag("no-tropo"),
        ..CtnConfig::default()
    };
    Ok((acq, ctn))
}

pub fn cmd_fix(a: &Args) -> Result<(), String> {
    let sig = open(a)?;
    let (all, iono) = load_nav(a.get("nav").ok_or("--nav RINEX is required")?)?;
    let t0 = a.f64("time", f64::NAN)?;
    if !t0.is_finite() {
        return Err("--time SOW is required".into());
    }
    let prior = geodetic_to_ecef(latlon(a.get("prior").ok_or("--prior LAT,LON is required")?)?);
    let (acq, ctn) = settings(a, iono)?;
    let ms = snapshot_ms(a)?;
    let start = (a.f64("start", 10.0)? * sig.fe.fs).round() as usize;
    let snap = Snapshot::capture(&sig, start, ms, a.flag("one-bit")).ok_or("snapshot outside the recording")?;
    let t_epoch = t0 + epoch_offset(&snap) / sig.fe.fs;
    let ephs = select_ephemerides(&all, t_epoch);
    let spm = snap.samples_per_ms();
    let float = FloatCorrelator::new(spm);
    let hw = HwModel::new(spm);
    let corr: &dyn Correlate = if a.flag("hw") { &hw } else { &float };
    let t = Instant::now();
    let r = process(&snap, corr, &ephs, t_epoch, prior, &acq, &ctn, None);
    let took = t.elapsed().as_secs_f64();
    println!(
        "snapshot: {} ms at {:.3} s, {}, {} correlator",
        ms,
        start as f64 / sig.fe.fs,
        if snap.one_bit {
            "1 bit per I/Q"
        } else {
            "full resolution"
        },
        if a.flag("hw") { "accelerator-model" } else { "float" }
    );
    println!("PRN  elev  pred.Doppler  searched  code phase  peak/mean  thresh  found");
    for (c, d) in r.candidates.iter().zip(&r.detections) {
        println!(
            "{:3} {:5.1} {:12.0} {:9.0} {:11.2} {:10.1} {:7.1}  {}",
            c.prn,
            c.el_deg,
            c.doppler_hz,
            d.freq_hz,
            d.code_phase,
            d.metric,
            d.threshold,
            if d.detected { "yes" } else { "-" }
        );
    }
    match &r.fix {
        Some(f) => {
            let g = ecef_to_geodetic(f.pos);
            println!(
                "fix: {:.6} N {:.6} E {:.0} m  ({} sats{}, RMS {:.1} m, HDOP {:.1}, time correction {:+.3} s, {})",
                g.lat.to_degrees(),
                g.lon.to_degrees(),
                g.h,
                f.prns.len(),
                if f.dropped.is_empty() {
                    String::new()
                } else {
                    format!(", dropped {:?}", f.dropped)
                },
                f.rms_m,
                f.hdop,
                f.dt_s,
                if f.ok { "accepted" } else { "REJECTED by the checks" }
            );
            let d = norm(sub(f.pos, prior));
            println!(
                "moved {:.1} km from the prior; computed in {:.0} ms",
                d / 1e3,
                took * 1e3
            );
            if let Some(tr) = a.get("truth") {
                let tr = geodetic_to_ecef(latlon(tr)?);
                let e = ecef_to_enu(f.pos, tr);
                println!(
                    "error vs --truth: {:.1} m horizontal",
                    (e[0] * e[0] + e[1] * e[1]).sqrt()
                );
            }
        }
        None => println!("no fix: fewer than 5 satellites found"),
    }
    Ok(())
}

pub fn cmd_calibrate(a: &Args) -> Result<(), String> {
    let sig = open(a)?;
    let (all, _) = load_nav(a.get("nav").ok_or("--nav RINEX is required")?)?;
    let t0 = a.f64("time", f64::NAN)?;
    let prior = geodetic_to_ecef(latlon(a.get("prior").ok_or("--prior LAT,LON is required")?)?);
    let start = (a.f64("start", 0.5)? * sig.fe.fs).round() as usize;
    let snap = Snapshot::capture(&sig, start, 12, false).ok_or("snapshot outside the recording")?;
    let t_epoch = t0 + epoch_offset(&snap) / sig.fe.fs;
    let ephs = select_ephemerides(&all, t_epoch);
    let cands = candidates(&ephs, t_epoch, prior, 5.0);
    let corr = FloatCorrelator::new(snap.samples_per_ms());
    let (off, per) =
        calibrate(&snap, &corr, &cands, a.f64("span", 15_000.0)?).ok_or("fewer than 3 satellites found")?;
    for (prn, o) in &per {
        println!("PRN {prn:2}: measured - predicted = {o:+.0} Hz");
    }
    println!("front-end frequency error: {off:+.0} Hz  (pass --fe-offset {off:.0})");
    Ok(())
}

/// The cases of the experiment. Baseline: prior 10 km away at height 0,
/// clock 2 s off.
fn cases() -> Vec<Case> {
    let c = |name: &str, ms, one_bit, hw, prior_km, time_err_s, max_sats| Case {
        name: name.to_string(),
        ms,
        one_bit,
        hw,
        prior_km,
        time_err_s,
        max_sats,
        bins: None,
    };
    let mut v = Vec::new();
    for ms in [1, 2, 4, 12] {
        v.push(c(&format!("len{ms}_i16"), ms, false, false, 10.0, 2.0, None));
        v.push(c(&format!("len{ms}_1bit"), ms, true, false, 10.0, 2.0, None));
    }
    v.push(c("len4_1bit_hw", 4, true, true, 10.0, 2.0, None));
    v.push(c("len12_1bit_hw", 12, true, true, 10.0, 2.0, None));
    let mut one_bin = c("bins1", 12, true, false, 10.0, 2.0, None);
    one_bin.bins = Some(1);
    v.push(one_bin);
    for km in [1.0, 30.0, 60.0, 100.0, 150.0, 200.0, 250.0, 300.0] {
        v.push(c(&format!("prior{km}km"), 12, true, false, km, 2.0, None));
    }
    for s in [0.0, 10.0, 30.0, 60.0, 120.0, 180.0, 240.0, 300.0] {
        v.push(c(&format!("time{s}s"), 12, true, false, 10.0, s, None));
    }
    for k in [5, 6, 7] {
        v.push(c(&format!("sats{k}"), 12, true, false, 10.0, 2.0, Some(k)));
    }
    v
}

pub fn cmd_sweep(a: &Args) -> Result<(), String> {
    let sig = open(a)?;
    let (all, iono) = load_nav(a.get("nav").ok_or("--nav RINEX is required")?)?;
    let refp = PathBuf::from(a.get("reference").unwrap_or("out/real/fixes.csv"));
    let sdr = latlon(a.get("gnss-sdr").unwrap_or("41.2748011,1.9875382"))?;
    let reference = Reference::load(&refp, (sdr.lat.to_degrees(), sdr.lon.to_degrees()))?;
    let out = PathBuf::from(a.get("out").unwrap_or("out/snap"));
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let threads = a.f64("threads", 4.0)? as usize;
    let (mut acq, ctn) = settings(a, iono)?;

    // 1. front-end calibration on the first half second (true time and
    //    position are used only to pick satellites; the offset is measured)
    let cal_start = (0.5 * sig.fe.fs) as usize;
    let snap = Snapshot::capture(&sig, cal_start, 12, false).ok_or("recording too short")?;
    let n_ep = cal_start as f64 + epoch_offset(&snap);
    let t_ep = reference.true_time(n_ep);
    let ephs_cal = select_ephemerides(&all, t_ep);
    let cands = candidates(&ephs_cal, t_ep, reference.full, 5.0);
    let corr = FloatCorrelator::new(snap.samples_per_ms());
    let (fe_off, per) = calibrate(&snap, &corr, &cands, 15_000.0).ok_or("calibration failed")?;
    acq.fe_offset_hz = fe_off;
    println!(
        "front-end frequency error {fe_off:+.0} Hz from {} satellites; reference: {} fixes, time fit RMS {:.2} us",
        per.len(),
        reference.n_fixes,
        reference.fit_rms_s * 1e6
    );

    // 2. every case over every start time
    let step = if a.flag("quick") { 2.0 } else { 0.5 };
    let mut starts = Vec::new();
    let mut t = 1.0;
    while t <= 99.0 + 1e-9 {
        starts.push(t);
        t += step;
    }
    let ephs = select_ephemerides(&all, reference.true_time(50.0 * sig.fe.fs));
    let setup = Setup {
        sig: &sig,
        ephs: &ephs,
        reference: &reference,
        acq: acq.clone(),
        ctn: ctn.clone(),
        starts_s: starts.clone(),
        seed: 20130404,
    };
    let mut csv = std::fs::File::create(out.join("runs.csv")).map_err(|e| e.to_string())?;
    writeln!(csv, "{CSV_HEADER}").map_err(|e| e.to_string())?;
    let mut md = String::from(
        "| case | ms | bits | correlator | prior km | clock err s | max sats | freq bins | runs | accepted | success (<200 m) | false fixes | median h m | 68% h m | 95% h m | median 3D m | median h vs GNSS-SDR m | mean sats found | ms per snapshot |\n|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n",
    );
    let mut jcases = Vec::new();
    let only = a.get("cases");
    for case in cases() {
        if let Some(o) = only {
            if !o.split(',').any(|n| n == case.name) {
                continue;
            }
        }
        let t = Instant::now();
        let rows = run_case(&setup, &case, threads);
        let wall = t.elapsed().as_secs_f64();
        for r in &rows {
            writeln!(csv, "{}", csv_row(r)).map_err(|e| e.to_string())?;
        }
        let st = stats(&rows, 200.0);
        let per_snap_ms = wall * 1e3 * threads as f64 / rows.len().max(1) as f64;
        let pct = |k: usize| 100.0 * k as f64 / st.n.max(1) as f64;
        println!(
            "{:16} runs {:3}  accepted {:5.1}%  success {:5.1}%  false {:2}  median {:6.1} m  95% {:7.1} m  sats {:.1}",
            case.name,
            st.n,
            pct(st.accepted),
            pct(st.success),
            st.false_fixes,
            st.median_h,
            st.p95_h,
            st.mean_detected
        );
        md.push_str(&format!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {:.1}% | {:.1}% | {} | {:.1} | {:.1} | {:.1} | {:.1} | {:.1} | {:.1} | {:.0} |\n",
            case.name,
            case.ms,
            if case.one_bit { "1" } else { "16" },
            if case.hw { "accelerator model" } else { "float" },
            case.prior_km,
            case.time_err_s,
            case.max_sats.map(|k| k.to_string()).unwrap_or("all".into()),
            case.bins.unwrap_or(acq.bins),
            st.n,
            pct(st.accepted),
            pct(st.success),
            st.false_fixes,
            st.median_h,
            st.p68_h,
            st.p95_h,
            st.median_3d,
            st.median_h_sdr,
            st.mean_detected,
            per_snap_ms
        ));
        jcases.push(J::obj(vec![
            ("name", J::s(&case.name)),
            ("ms", J::n(case.ms as f64)),
            ("one_bit", J::Bool(case.one_bit)),
            ("hw_model", J::Bool(case.hw)),
            ("prior_km", J::n(case.prior_km)),
            ("time_err_s", J::n(case.time_err_s)),
            ("max_sats", case.max_sats.map(|k| J::n(k as f64)).unwrap_or(J::Null)),
            ("bins", J::n(case.bins.unwrap_or(acq.bins) as f64)),
            ("runs", J::n(st.n as f64)),
            ("accepted", J::n(st.accepted as f64)),
            ("success", J::n(st.success as f64)),
            ("false_fixes", J::n(st.false_fixes as f64)),
            ("median_h_m", J::n(st.median_h)),
            ("p68_h_m", J::n(st.p68_h)),
            ("p95_h_m", J::n(st.p95_h)),
            ("median_3d_m", J::n(st.median_3d)),
            ("median_h_gnss_sdr_m", J::n(st.median_h_sdr)),
            ("median_time_err_ms", J::n(st.median_dt_ms)),
            ("mean_detected", J::n(st.mean_detected)),
            ("mean_used", J::n(st.mean_used)),
            ("cpu_ms_per_snapshot", J::n(per_snap_ms)),
        ]));
    }
    let full_g = ecef_to_geodetic(reference.full);
    let e = ecef_to_enu(reference.gnss_sdr, reference.full);
    let summary = J::obj(vec![
        ("fe_offset_hz", J::n(fe_off)),
        (
            "calibration",
            J::Arr(
                per.iter()
                    .map(|(p, o)| J::obj(vec![("prn", J::n(*p as f64)), ("offset_hz", J::n(*o))]))
                    .collect(),
            ),
        ),
        ("reference_fixes", J::n(reference.n_fixes as f64)),
        ("time_fit_rms_us", J::n(reference.fit_rms_s * 1e6)),
        (
            "full_receiver_mean",
            J::obj(vec![
                ("lat_deg", J::n(full_g.lat.to_degrees())),
                ("lon_deg", J::n(full_g.lon.to_degrees())),
                ("h_m", J::n(full_g.h)),
            ]),
        ),
        ("gnss_sdr_vs_full_h_m", J::n((e[0] * e[0] + e[1] * e[1]).sqrt())),
        ("gnss_sdr_en_m", J::Arr(vec![J::n(e[0]), J::n(e[1])])),
        ("snapshots_per_case", J::n(starts.len() as f64)),
        ("start_step_s", J::n(step)),
        ("bins", J::n(acq.bins as f64)),
        ("bin_hz", J::n(acq.bin_hz)),
        ("pfa", J::n(acq.pfa)),
        ("mask_deg", J::n(acq.mask_deg)),
        ("max_rms_m", J::n(ctn.max_rms_m)),
        ("threads", J::n(threads as f64)),
        ("cases", J::Arr(jcases)),
    ]);
    std::fs::write(out.join("summary.json"), summary.to_string_pretty()).map_err(|e| e.to_string())?;
    std::fs::write(out.join("summary.md"), md).map_err(|e| e.to_string())?;
    println!("wrote {}/runs.csv, summary.json, summary.md", out.display());
    Ok(())
}

pub fn cmd_vectors(a: &Args) -> Result<(), String> {
    let dir = PathBuf::from(a.get("out").unwrap_or("build/vectors"));
    let seed = a.f64("seed", 1.0)? as u64;
    let n = snapgps::snapshot::blob::accel_vectors(&dir, seed).map_err(|e| e.to_string())?;
    println!("wrote {n} accelerator jobs to {} (seed {seed})", dir.display());
    Ok(())
}

/// The synthetic scene of the CI SoC test (same as tests/snapshot.rs):
/// 8 satellites at 45 dB-Hz seen from Taipei, 14 ms at 4 MS/s.
fn synthetic_scene(seed: u64) -> (Snapshot, Vec<snapgps::ephem::Ephemeris>, f64, Geodetic) {
    use snapgps::synth::{default_iono, visible_constellation, SynthConfig, SynthSat};
    let rx = Geodetic::from_deg(25.0174, 121.5398, 30.0);
    let (week, sow, bias) = (2400, 367_198.0, 2.5e-4);
    let mut ephs = visible_constellation(rx, week, sow, 10.0, 4);
    ephs.truncate(8);
    let cfg = SynthConfig {
        fe: FrontEnd {
            format: SampleFormat::I8Iq,
            fs: 4e6,
            f_if: 0.0,
        },
        duration: 0.014,
        start_sow: sow,
        week,
        rx,
        clock_bias: bias,
        clock_drift: 0.0,
        noise_sigma: 12.0,
        seed,
        iono: Some(default_iono()),
        tropo: true,
        sats: ephs
            .iter()
            .map(|eph| SynthSat {
                eph: eph.clone(),
                cn0: 45.0,
            })
            .collect(),
    };
    let (bytes, _) = cfg.generate_bytes(2);
    let sig = Signal::from_bytes(bytes, cfg.fe);
    let snap = Snapshot::capture(&sig, 4000, 12, true).expect("14 ms recorded");
    // true GPS time of the first snapshot sample
    let t_first = sow + 4000.0 / 4e6 - bias;
    ephs.sort_by_key(|e| e.prn);
    (snap, ephs, t_first, rx)
}

pub fn cmd_soc_prep(a: &Args) -> Result<(), String> {
    use snapgps::snapshot::experiment::displaced_prior;
    use snapgps::snapshot::soc::prepare;
    let dir = PathBuf::from(a.get("out").ok_or("--out DIR is required")?);
    let (snap, ephs, t_first, prior, acq, ctn, truth) = if let Some(seed) = a.get("synthetic") {
        let seed: u64 = seed.parse().map_err(|_| "--synthetic SEED")?;
        let (snap, ephs, t_true, rx) = synthetic_scene(seed);
        let truth = geodetic_to_ecef(rx);
        let ctn = CtnConfig {
            iono: Some(snapgps::synth::default_iono()),
            ..CtnConfig::default()
        };
        // coarse time 3 s off, prior 30 km away
        (
            snap,
            ephs,
            t_true + 3.0,
            displaced_prior(truth, 30e3, 2.0),
            AcqSettings::default(),
            ctn,
            truth,
        )
    } else {
        let sig = open(a)?;
        let (all, iono) = load_nav(a.get("nav").ok_or("--nav RINEX is required")?)?;
        let t0 = a.f64("time", f64::NAN)?;
        if !t0.is_finite() {
            return Err("--time SOW is required".into());
        }
        let prior = geodetic_to_ecef(latlon(a.get("prior").ok_or("--prior LAT,LON is required")?)?);
        let (acq, ctn) = settings(a, iono)?;
        let ms = snapshot_ms(a)?;
        let start_s = a.f64("start", 10.0)?;
        let start = (start_s * sig.fe.fs).round() as usize;
        let snap = Snapshot::capture(&sig, start, ms, true).ok_or("snapshot outside the recording")?;
        let t_first = t0 + start_s;
        let ephs = select_ephemerides(&all, t_first);
        let truth = match a.get("truth") {
            Some(t) => geodetic_to_ecef(latlon(t)?),
            None => [f64::NAN; 3],
        };
        (snap, ephs, t_first, prior, acq, ctn, truth)
    };
    let text = prepare(&dir, &snap, &ephs, t_first, prior, &acq, &ctn).map_err(|e| e.to_string())?;
    let g = ecef_to_geodetic(truth);
    std::fs::write(
        dir.join("truth.txt"),
        format!("{:.9},{:.9},{:.3}\n", g.lat.to_degrees(), g.lon.to_degrees(), g.h),
    )
    .map_err(|e| e.to_string())?;
    println!(
        "{}: {} ms one-bit snapshot, {} ephemerides, {} accelerator jobs expected",
        dir.display(),
        snap.n_ms(),
        ephs.len(),
        text.lines().filter(|l| l.starts_with("job")).count()
    );
    Ok(())
}

pub fn cmd_soc_check(a: &Args) -> Result<(), String> {
    use snapgps::snapshot::soc::check;
    let dir = PathBuf::from(a.get("dir").ok_or("--dir DIR is required")?);
    let log_path = a.get("log").ok_or("--log FILE is required")?;
    let log = std::fs::read_to_string(log_path).map_err(|e| format!("{log_path}: {e}"))?;
    let expect = std::fs::read_to_string(dir.join("expect.txt")).map_err(|e| e.to_string())?;
    let tol = a.f64("tol", 1e-3)?;
    let c = check(&log, &expect, tol);
    let truth = match a.get("truth") {
        Some(t) => Some(geodetic_to_ecef(latlon(t)?)),
        None => std::fs::read_to_string(dir.join("truth.txt"))
            .ok()
            .and_then(|t| latlon(t.trim()).ok())
            .map(geodetic_to_ecef)
            .filter(|p| p[0].is_finite()),
    };
    println!("accelerator jobs bit-exact: {}/{}", c.jobs_exact, c.jobs);
    println!("detections agreeing:        {}/{}", c.dets_agree, c.dets);
    let mut err_h = f64::NAN;
    if c.fix_both {
        println!(
            "fix: firmware vs host {:.3e} m, time {:.1e} s; {} satellites, {}",
            c.fix_diff_m,
            c.fix_dt_diff_s,
            c.fw_sats,
            if c.fw_ok { "accepted" } else { "rejected" }
        );
        if let (Some(p), Some(t)) = (c.fw_pos, truth) {
            let e = ecef_to_enu(p, t);
            err_h = (e[0] * e[0] + e[1] * e[1]).sqrt();
            let g = ecef_to_geodetic(p);
            println!(
                "firmware position {:.6} N {:.6} E {:.1} m: {:.1} m horizontal from the reference",
                g.lat.to_degrees(),
                g.lon.to_degrees(),
                g.h,
                err_h
            );
        }
    }
    let cyc: Vec<String> = c.cycles.iter().map(|(k, v)| format!("{k} {v}")).collect();
    println!("cycles: {}", cyc.join(", "));
    if let Some(path) = a.get("json") {
        let mut kv: Vec<(&str, J)> = vec![
            ("jobs", J::n(c.jobs as f64)),
            ("jobs_bit_exact", J::n(c.jobs_exact as f64)),
            ("detections", J::n(c.dets as f64)),
            ("detections_agree", J::n(c.dets_agree as f64)),
            ("fix_ok", J::Bool(c.fw_ok)),
            ("sats", J::n(c.fw_sats as f64)),
            ("fix_diff_m", J::n(c.fix_diff_m)),
            ("err_h_m", J::n(err_h)),
            ("problems", J::n(c.problems.len() as f64)),
        ];
        let cycles = J::Obj(c.cycles.iter().map(|(k, v)| (k.clone(), J::n(*v as f64))).collect());
        kv.push(("cycles", cycles));
        std::fs::write(path, J::obj(kv).to_string_pretty()).map_err(|e| e.to_string())?;
    }
    if c.problems.is_empty() {
        println!("PASS");
        Ok(())
    } else {
        for p in &c.problems {
            println!("problem: {p}");
        }
        Err("the firmware disagrees with the host".into())
    }
}
