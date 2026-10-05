//! Command-line front end: the snapshot receiver (`fix`, `calibrate`, `sweep`,
//! in snapcli.rs) and the full receiver (`run`, `synth`, `codes`).

use snapgps::acq::{AcqConfig, Searcher};
use snapgps::ca::{first_ten_chips_octal, G2_TAPS};
use snapgps::coords::{ecef_to_geodetic, geodetic_to_ecef, Geodetic};
use snapgps::ephem::gps_to_calendar;
use snapgps::io::{FrontEnd, SampleFormat, Signal};
use snapgps::output::{summarise, write_all, J};
use snapgps::receiver::{run, ReceiverConfig};
use snapgps::rinex::{parse_rinex_iono, parse_rinex_nav, parse_sp3};
use snapgps::synth::{visible_constellation, SynthConfig, SynthSat};
use snapgps::verify::{compare_ephemeris, compare_with_sp3, ephemeris_json, find_reference};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

mod snapcli;

const USAGE: &str = "snapshot-gps - GPS L1 C/A software receiver

USAGE:
  snapshot-gps run   --input FILE [options]      process a raw IQ recording
  snapshot-gps synth --out FILE [options]        write a synthetic test recording
  snapshot-gps codes                             print the C/A code table

run options:
  --format F         i8iq | i16iq | u8iq | i8real | i16real   (default i16iq)
  --fs HZ            sample rate                               (default 4e6)
  --if HZ            intermediate frequency                    (default 0)
  --skip-bytes N     header bytes to skip
  --seconds S        process only the first S seconds
  --prns LIST        e.g. 1-32 or 1,11,17                      (default 1-32)
  --doppler-span HZ  search +-HZ around --doppler-center       (default 10000)
  --doppler-center HZ                                          (default 0)
  --bin HZ           Doppler bin width                         (default 250)
  --noncoherent K    1 ms blocks summed in acquisition         (default 10)
  --pfa P            false-alarm probability per satellite     (default 1e-3)
  --threads N        worker threads                            (default 4)
  --fix-interval MS  spacing of position fixes                 (default 100)
  --week-base W      resolve the 10-bit week into [W, W+1024)  (default 1500)
  --truth LAT,LON[,H] reference position for error statistics
                     (without H only the horizontal error is reported)
  --truth-json FILE  reference position from a synth truth file
  --ref-nav FILE     RINEX 2 nav file to compare decoded ephemerides with
  --ref-sp3 FILE     SP3 precise orbit file to compare orbits with
  --assist-nav FILE  use RINEX ephemerides for satellites not decoded
  --grid-prn N|auto  write the acquisition search grid of this PRN
  --no-sagnac --no-iono --no-tropo   switch corrections off (for study)
  --out DIR          output directory                          (default out)

synth options:
  --format F --fs HZ --if HZ --seconds S (default i8iq, 2.048e6, 0, 27)
  --lat --lon --h    receiver position (default 25.0174 121.5398 30)
  --cn0 DB[,DB...]   C/N0 per satellite                        (default 45)
  --nsat N           at most N satellites                      (default 8)
  --start-sow S      receiver clock at first sample            (default 367198)
  --week W           GPS week                                  (default 2400)
  --clock-bias S     receiver clock bias                       (default 2.5e-4)
  --clock-drift X    receiver clock drift s/s                  (default 0)
  --sigma A          noise std per component, ADC units        (default 12)
  --seed N           noise and constellation seed              (default 4)
  --no-iono --no-tropo
  --truth FILE       write the ground truth as JSON
";

struct Args {
    kv: HashMap<String, String>,
}

impl Args {
    fn parse(v: &[String]) -> Result<Self, String> {
        let mut kv = HashMap::new();
        let mut i = 0;
        while i < v.len() {
            let k = v[i]
                .strip_prefix("--")
                .ok_or_else(|| format!("unexpected argument '{}'", v[i]))?;
            if i + 1 < v.len() && !v[i + 1].starts_with("--") {
                kv.insert(k.to_string(), v[i + 1].clone());
                i += 2;
            } else {
                kv.insert(k.to_string(), "true".into());
                i += 1;
            }
        }
        Ok(Self { kv })
    }
    fn get(&self, k: &str) -> Option<&str> {
        self.kv.get(k).map(|s| s.as_str())
    }
    fn f64(&self, k: &str, d: f64) -> Result<f64, String> {
        self.get(k)
            .map(|s| s.parse::<f64>().map_err(|_| format!("--{k}: not a number: {s}")))
            .unwrap_or(Ok(d))
    }
    fn flag(&self, k: &str) -> bool {
        self.kv.contains_key(k)
    }
}

fn parse_prns(s: &str) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    for part in s.split(',') {
        if let Some((a, b)) = part.split_once('-') {
            let (a, b): (u8, u8) = (a.parse().map_err(|_| "bad PRN")?, b.parse().map_err(|_| "bad PRN")?);
            out.extend(a..=b);
        } else {
            out.push(part.parse().map_err(|_| format!("bad PRN '{part}'"))?);
        }
    }
    if out.iter().any(|p| !(1..=32).contains(p)) {
        return Err("PRNs must be 1..32".into());
    }
    Ok(out)
}

fn parse_truth(a: &Args) -> Result<Option<Geodetic>, String> {
    if let Some(t) = a.get("truth") {
        let v: Vec<f64> = t
            .split(',')
            .map(|x| x.trim().parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|_| "--truth LAT,LON[,H]")?;
        return match v.len() {
            3 => Ok(Some(Geodetic::from_deg(v[0], v[1], v[2]))),
            // no documented height: horizontal error only
            2 => Ok(Some(Geodetic::from_deg(v[0], v[1], f64::NAN))),
            _ => Err("--truth needs LAT,LON or LAT,LON,H".into()),
        };
    }
    if let Some(f) = a.get("truth-json") {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
        let grab = |key: &str| -> Option<f64> {
            let i = text.find(&format!("\"{key}\":"))?;
            let rest = &text[i + key.len() + 3..];
            let end = rest.find([',', '\n', '}'])?;
            rest[..end].trim().parse().ok()
        };
        let (lat, lon, h) = (grab("lat_deg"), grab("lon_deg"), grab("h_m"));
        return match (lat, lon, h) {
            (Some(a), Some(b), Some(c)) => Ok(Some(Geodetic::from_deg(a, b, c))),
            _ => Err(format!("{f}: no lat_deg/lon_deg/h_m")),
        };
    }
    Ok(None)
}

fn cmd_run(a: &Args) -> Result<(), String> {
    let input = a.get("input").ok_or("run needs --input FILE")?;
    let fe = FrontEnd {
        format: SampleFormat::parse(a.get("format").unwrap_or("i16iq"))?,
        fs: a.f64("fs", 4e6)?,
        f_if: a.f64("if", 0.0)?,
    };
    let skip = a.f64("skip-bytes", 0.0)? as usize;
    let sig = Signal::open(Path::new(input), fe, skip).map_err(|e| format!("{input}: {e}"))?;
    let threads = a.f64("threads", 4.0)? as usize;
    let mut cfg = ReceiverConfig {
        threads,
        week_base: a.f64("week-base", 1500.0)? as u32,
        fix_interval_ms: a.f64("fix-interval", 100.0)? as usize,
        ..Default::default()
    };
    cfg.acq = AcqConfig {
        doppler_center: a.f64("doppler-center", 0.0)?,
        doppler_span: a.f64("doppler-span", 10_000.0)?,
        bin_hz: a.f64("bin", 250.0)?,
        noncoherent: a.f64("noncoherent", 10.0)? as usize,
        pfa: a.f64("pfa", 1e-3)?,
        threads,
        ..Default::default()
    };
    if let Some(p) = a.get("prns") {
        cfg.prns = parse_prns(p)?;
    }
    if let Some(s) = a.get("seconds") {
        let s: f64 = s.parse().map_err(|_| "--seconds")?;
        cfg.track.max_ms = Some((s * 1000.0) as usize);
    }
    cfg.pvt.sagnac = !a.flag("no-sagnac");
    cfg.pvt.iono = !a.flag("no-iono");
    cfg.pvt.tropo = !a.flag("no-tropo");
    if let Some(f) = a.get("assist-nav") {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?;
        cfg.assist_ephemeris = parse_rinex_nav(&text);
        cfg.assist_iono = parse_rinex_iono(&text).map(|(alpha, beta)| snapgps::navmsg::IonoParams { alpha, beta });
    }
    let truth = parse_truth(a)?;
    let out = PathBuf::from(a.get("out").unwrap_or("out"));
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;

    println!(
        "input   {input}\n        {} at {:.3} MHz, IF {:.0} Hz, {:.1} s of signal",
        fe.format.name(),
        fe.fs / 1e6,
        fe.f_if,
        sig.duration()
    );
    let t_all = Instant::now();
    let r = run(&sig, &cfg);
    let wall = t_all.elapsed().as_secs_f64();
    let processed = cfg
        .track
        .max_ms
        .map(|m| m as f64 / 1000.0)
        .unwrap_or(sig.duration())
        .min(sig.duration());

    println!(
        "\nacquisition ({:.2} s): {} of {} PRNs detected ({} impulsive samples blanked)",
        r.times.acquisition,
        r.acq.iter().filter(|x| x.detected).count(),
        r.acq.len(),
        r.acq.first().map(|x| x.blanked).unwrap_or(0)
    );
    for x in r.acq.iter().filter(|x| x.detected) {
        println!(
            "  PRN {:2}  Doppler {:+8.1} Hz  code start {:5} samples  metric {:7.1} (threshold {:.1})  ~{:.0} dB-Hz{}",
            x.prn,
            x.doppler,
            x.code_start,
            x.metric,
            x.threshold,
            x.cn0,
            x.xcorr_of
                .map(|p| format!("  (possible cross-correlation of PRN {p})"))
                .unwrap_or_default()
        );
    }
    println!("\ntracking ({:.2} s) and decoding:", r.times.tracking);
    for c in &r.channels {
        let ep = &c.track.epochs;
        let locked = ep.iter().filter(|e| e.locked).count();
        let cn0: Vec<f64> = ep.iter().filter(|e| e.locked).map(|e| e.cn0 as f64).collect();
        let ids: Vec<String> = c.subframes.iter().map(|s| s.sf.id.to_string()).collect();
        println!(
            "  PRN {:2}  locked {:5.1}/{:5.1} s  C/N0 {:>4} dB-Hz  subframes [{}]  parity errors {}  ephemeris {}",
            c.acq.prn,
            locked as f64 / 1000.0,
            ep.len() as f64 / 1000.0,
            if cn0.is_empty() {
                "-".to_string()
            } else {
                format!("{:.1}", snapgps::util::mean_std(&cn0).0)
            },
            ids.join(" "),
            c.parity_failures,
            match (&c.eph, c.eph_from_signal, &c.rejected) {
                (_, _, Some(r)) => r.as_str(),
                (Some(_), true, _) => "decoded",
                (Some(_), false, _) => "from --assist-nav",
                _ => "missing",
            }
        );
    }
    if let Some(io) = &r.iono {
        println!(
            "  Klobuchar alpha {:?}\n            beta  {:?}  ({})",
            io.alpha,
            io.beta,
            if r.iono_from_signal {
                "from subframe 4"
            } else {
                "from --assist-nav"
            }
        );
    }

    let mut extra: Vec<(&str, J)> = vec![
        (
            "input",
            J::s(Path::new(input).file_name().and_then(|s| s.to_str()).unwrap_or("")),
        ),
        ("format", J::s(fe.format.name())),
        ("fs_hz", J::n(fe.fs)),
        ("if_hz", J::n(fe.f_if)),
        ("processed_seconds", J::n(processed)),
        ("wall_seconds", J::n(wall)),
        ("realtime_factor", J::n(processed / wall)),
        ("threads", J::n(threads as f64)),
        (
            "corrections",
            J::obj(vec![
                ("sagnac", J::Bool(cfg.pvt.sagnac)),
                ("iono", J::Bool(cfg.pvt.iono)),
                ("tropo", J::Bool(cfg.pvt.tropo)),
            ]),
        ),
        (
            "ephemerides",
            J::Arr(
                r.channels
                    .iter()
                    .filter_map(|c| c.eph.as_ref().filter(|_| c.eph_from_signal).map(ephemeris_json))
                    .collect(),
            ),
        ),
    ];

    // independent references
    if let Some(f) = a.get("ref-nav") {
        let refs = parse_rinex_nav(&std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?);
        println!(
            "\ndecoded ephemeris vs {}:",
            Path::new(f).file_name().unwrap().to_string_lossy()
        );
        let mut rows = Vec::new();
        for c in r.channels.iter().filter(|c| c.eph_from_signal) {
            let e = c.eph.as_ref().unwrap();
            match find_reference(e, &refs) {
                Some(re) => {
                    let (lsb, field) = compare_ephemeris(e, re);
                    let t = e.toe;
                    let d = snapgps::coords::norm(snapgps::coords::sub(e.position(t).pos, re.position(t).pos));
                    println!(
                        "  PRN {:2} IODE {:3}: largest difference {:.2} LSB ({field}), position difference {:.1e} m",
                        e.prn, e.iode, lsb, d
                    );
                    rows.push(J::obj(vec![
                        ("prn", J::n(e.prn as f64)),
                        ("iode", J::n(e.iode as f64)),
                        ("max_diff_lsb", J::n(lsb)),
                        ("field", J::s(field)),
                        ("position_diff_m", J::n(d)),
                    ]));
                }
                None => println!("  PRN {:2} IODE {:3}: no matching record", e.prn, e.iode),
            }
        }
        extra.push(("ephemeris_vs_rinex", J::Arr(rows)));
    }
    if let Some(f) = a.get("ref-sp3") {
        let sp3 = parse_sp3(&std::fs::read_to_string(f).map_err(|e| format!("{f}: {e}"))?);
        if let Some(fix) = r.fixes.first() {
            println!("\nbroadcast orbit vs IGS precise orbit at the first fix:");
            let mut rows = Vec::new();
            for c in r.channels.iter().filter(|c| c.eph.is_some()) {
                let e = c.eph.as_ref().unwrap();
                let t = fix.t_rcv - 0.075;
                if let Some((dp, dc)) = compare_with_sp3(e, &sp3, t) {
                    println!("  PRN {:2}: orbit {:5.2} m, clock {:+6.2} m", e.prn, dp, dc);
                    rows.push(J::obj(vec![
                        ("prn", J::n(e.prn as f64)),
                        ("orbit_diff_m", J::n(dp)),
                        ("clock_diff_m", J::n(dc)),
                    ]));
                }
            }
            extra.push(("orbit_vs_sp3", J::Arr(rows)));
        }
    }
    // acquisition grid for the plot
    if let Some(gp) = a.get("grid-prn") {
        let prn = if gp == "auto" {
            r.acq.iter().find(|x| x.detected).map(|x| x.prn)
        } else {
            gp.parse().ok()
        };
        if let Some(prn) = prn {
            let s = Searcher::new(&sig, &cfg.acq);
            let grid = s.grid(prn);
            let n = s.samples_per_block();
            let cols = 1023usize.min(n);
            let mut w =
                std::io::BufWriter::new(std::fs::File::create(out.join("acq_grid.csv")).map_err(|e| e.to_string())?);
            let _ = writeln!(
                w,
                "# PRN {prn}: rows = Doppler bins, columns = code phase (max over each 1/{cols} of a code period)"
            );
            for (b, row) in s.bins().iter().zip(grid.iter()) {
                let mut line = format!("{b}");
                for c in 0..cols {
                    let (lo, hi) = (c * n / cols, ((c + 1) * n / cols).max(c * n / cols + 1));
                    let m = row[lo..hi].iter().cloned().fold(0.0f32, f32::max);
                    line.push_str(&format!(",{m:.4e}"));
                }
                let _ = writeln!(w, "{line}");
            }
            extra.push(("grid_prn", J::n(prn as f64)));
        }
    }

    println!("\nnavigation ({:.2} s): {} fixes", r.times.navigation, r.fixes.len());
    if let Some(s) = summarise(&r, truth) {
        if let (Some(w), Some(t0)) = (r.week, r.t0_gps) {
            println!("  first sample at GPS {} (week {w})", gps_to_calendar(w, t0));
        }
        println!(
            "  mean position  {:.6} N  {:.6} E  {:.1} m (WGS-84 ellipsoidal height)",
            s.mean_geo.lat.to_degrees(),
            s.mean_geo.lon.to_degrees(),
            s.mean_geo.h
        );
        let f0 = &r.fixes[r.fixes.len() / 2];
        println!(
            "  spread (1 sigma) E {:.1} m  N {:.1} m  U {:.1} m;  DOP at mid-run: G {:.2} P {:.2} H {:.2} V {:.2}, {} satellites",
            s.std_enu[0], s.std_enu[1], s.std_enu[2], f0.gdop, f0.pdop, f0.hdop, f0.vdop, f0.sats.iter().filter(|x| x.used).count()
        );
        if let (Some(b), Some(t)) = (s.bias_enu, truth) {
            let h = (b[0] * b[0] + b[1] * b[1]).sqrt();
            if t.h.is_nan() {
                println!(
                    "  error vs reference ({:.7}, {:.7}, horizontal only): mean offset E {:+.1} N {:+.1} m = {:.1} m; RMS of single fixes {:.1} m",
                    t.lat.to_degrees(), t.lon.to_degrees(), b[0], b[1], h, s.rms_h.unwrap()
                );
            } else {
                println!(
                    "  error vs reference ({:.7}, {:.7}, {:.1} m): mean offset E {:+.1} N {:+.1} U {:+.1} m, horizontal {:.1} m, 3-D {:.1} m; RMS of single fixes: H {:.1} m, 3-D {:.1} m",
                    t.lat.to_degrees(), t.lon.to_degrees(), t.h, b[0], b[1], b[2], h,
                    s.err_of_mean_3d.unwrap(), s.rms_h.unwrap(), s.rms_3d.unwrap()
                );
            }
        }
        let vs: Vec<f64> = r
            .fixes
            .iter()
            .filter_map(|f| f.velocity.map(|v| snapgps::coords::norm(v.vel)))
            .collect();
        let ds: Vec<f64> = r
            .fixes
            .iter()
            .filter_map(|f| f.velocity.map(|v| v.drift / snapgps::consts::C * 1e6))
            .collect();
        if !vs.is_empty() {
            println!(
                "  velocity from Doppler: mean speed {:.3} m/s (static antenna -> ~0); receiver clock drift {:+.3} ppm",
                snapgps::util::mean_std(&vs).0,
                snapgps::util::mean_std(&ds).0
            );
        }
    } else {
        println!("  no position: fewer than 4 satellites with ephemeris and timing");
    }
    println!(
        "\nspeed: {:.1} s of signal in {:.1} s wall clock = {:.1}x real time ({} threads)",
        processed,
        wall,
        processed / wall,
        threads
    );
    write_all(&out, &r, truth, extra).map_err(|e| e.to_string())?;
    println!("results in {}/", out.display());
    Ok(())
}

fn cmd_synth(a: &Args) -> Result<(), String> {
    let out = a.get("out").ok_or("synth needs --out FILE")?;
    let fe = FrontEnd {
        format: SampleFormat::parse(a.get("format").unwrap_or("i8iq"))?,
        fs: a.f64("fs", 2.048e6)?,
        f_if: a.f64("if", 0.0)?,
    };
    let rx = Geodetic::from_deg(a.f64("lat", 25.0174)?, a.f64("lon", 121.5398)?, a.f64("h", 30.0)?);
    let week = a.f64("week", 2400.0)? as u32;
    let sow = a.f64("start-sow", 367_198.0)?;
    let seed = a.f64("seed", 4.0)? as u64;
    let nsat = a.f64("nsat", 8.0)? as usize;
    let cn0s: Vec<f64> = a
        .get("cn0")
        .unwrap_or("45")
        .split(',')
        .map(|s| s.parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| "--cn0")?;
    let mut ephs = visible_constellation(rx, week, sow, 10.0, seed);
    ephs.truncate(nsat);
    let sats: Vec<SynthSat> = ephs
        .into_iter()
        .enumerate()
        .map(|(i, eph)| SynthSat {
            eph,
            cn0: cn0s[i.min(cn0s.len() - 1)],
        })
        .collect();
    let cfg = SynthConfig {
        fe,
        duration: a.f64("seconds", 27.0)?,
        start_sow: sow,
        week,
        rx,
        clock_bias: a.f64("clock-bias", 2.5e-4)?,
        clock_drift: a.f64("clock-drift", 0.0)?,
        noise_sigma: a.f64("sigma", 12.0)?,
        seed,
        iono: if a.flag("no-iono") {
            None
        } else {
            Some(snapgps::synth::default_iono())
        },
        tropo: !a.flag("no-tropo"),
        sats,
    };
    let t = Instant::now();
    let f = std::fs::File::create(out).map_err(|e| format!("{out}: {e}"))?;
    let mut w = std::io::BufWriter::new(f);
    let truth = cfg
        .generate(&mut w, a.f64("threads", 4.0)? as usize)
        .map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())?;
    println!(
        "wrote {out}: {:.1} s of {} at {:.3} MHz in {:.1} s",
        cfg.duration,
        fe.format.name(),
        fe.fs / 1e6,
        t.elapsed().as_secs_f64()
    );
    for s in &truth {
        println!(
            "  PRN {:2}  el {:4.1}  az {:5.1}  Doppler {:+8.1} Hz  code phase {:7.2} chips  C/N0 {:.1}",
            s.prn, s.elevation_deg, s.azimuth_deg, s.doppler, s.code_phase, s.cn0
        );
    }
    if let Some(tf) = a.get("truth") {
        let ecef = geodetic_to_ecef(rx);
        let g = ecef_to_geodetic(ecef);
        let j = J::obj(vec![
            ("lat_deg", J::n(g.lat.to_degrees())),
            ("lon_deg", J::n(g.lon.to_degrees())),
            ("h_m", J::n(g.h)),
            ("ecef", J::Arr(ecef.iter().map(|v| J::n(*v)).collect())),
            ("week", J::n(week as f64)),
            ("start_sow_receiver_clock", J::n(sow)),
            ("clock_bias_s", J::n(cfg.clock_bias)),
            ("gps_time_of_first_sample", J::n(sow - cfg.clock_bias)),
            ("format", J::s(fe.format.name())),
            ("fs_hz", J::n(fe.fs)),
            ("if_hz", J::n(fe.f_if)),
            ("seconds", J::n(cfg.duration)),
            ("noise_sigma", J::n(cfg.noise_sigma)),
            ("seed", J::n(seed as f64)),
            (
                "satellites",
                J::Arr(
                    truth
                        .iter()
                        .map(|s| {
                            J::obj(vec![
                                ("prn", J::n(s.prn as f64)),
                                ("cn0_dbhz", J::n(s.cn0)),
                                ("doppler_hz", J::n(s.doppler)),
                                ("code_phase_chips", J::n(s.code_phase)),
                                ("elevation_deg", J::n(s.elevation_deg)),
                                ("azimuth_deg", J::n(s.azimuth_deg)),
                            ])
                        })
                        .collect(),
                ),
            ),
        ]);
        std::fs::write(tf, j.to_string_pretty()).map_err(|e| format!("{tf}: {e}"))?;
    }
    Ok(())
}

fn cmd_codes() {
    println!("PRN  G2 taps  first 10 chips (octal)");
    for prn in 1..=32u8 {
        let (a, b) = G2_TAPS[(prn - 1) as usize];
        println!("{prn:3}  {a:2} + {b:<2}  {:04o}", first_ten_chips_octal(prn));
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let res = match argv.first().map(|s| s.as_str()) {
        Some("run") => Args::parse(&argv[1..]).and_then(|a| cmd_run(&a)),
        Some("synth") => Args::parse(&argv[1..]).and_then(|a| cmd_synth(&a)),
        Some("fix") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_fix(&a)),
        Some("calibrate") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_calibrate(&a)),
        Some("soc-prep") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_soc_prep(&a)),
        Some("soc-check") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_soc_check(&a)),
        Some("vectors") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_vectors(&a)),
        Some("sweep") => Args::parse(&argv[1..]).and_then(|a| snapcli::cmd_sweep(&a)),
        Some("codes") => {
            cmd_codes();
            Ok(())
        }
        _ => {
            print!("{USAGE}{}", snapcli::USAGE);
            return;
        }
    };
    if let Err(e) = res {
        eprintln!("error: {e}");
        std::process::exit(2);
    }
}
