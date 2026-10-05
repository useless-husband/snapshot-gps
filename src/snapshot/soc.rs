//! The bridge between the host pipeline and the SoC simulation.
//!
//! [`prepare`] writes what the simulated RAM needs (the firmware's data blob
//! and the one-bit samples) and what the firmware must print (`expect.txt`,
//! computed by the host with the accelerator's bit-exact model).
//! [`check`] reads the firmware's console log and compares the two: every
//! accelerator job bit for bit (peak, sum and a hash of all powers), every
//! detection, and the position fix within a tolerance.

use super::acquire::{candidates, epoch_offset, peak_of, AcqSettings};
use super::blob::{firmware_blob, write_hex_words};
use super::capture::Snapshot;
use super::corr::{nco_word, HwModel};
use super::ctn::CtnConfig;
use super::process;
use crate::coords::{norm, sub, Vec3};
use crate::ephem::Ephemeris;
use std::fmt::Write as _;
use std::path::Path;

/// RAM addresses the firmware expects (fw/main.c).
pub const BLOB_ADDR: u32 = 0x8001_0000;
pub const SAMPLES_ADDR: u32 = 0x8001_4000;

/// FNV-1a over the little-endian bytes of the powers (as the firmware does).
pub fn fnv1a(words: &[u32]) -> u32 {
    let mut h: u32 = 2_166_136_261;
    for w in words {
        for b in w.to_le_bytes() {
            h = (h ^ b as u32).wrapping_mul(16_777_619);
        }
    }
    h
}

/// Write `blob.hex`, `samples.hex` and `expect.txt` into `dir`. `ephs` is
/// one ephemeris per PRN (in PRN order), `t_first` the coarse time of the
/// first sample. Returns the expected text.
pub fn prepare(
    dir: &Path,
    snap: &Snapshot,
    ephs: &[Ephemeris],
    t_first: f64,
    prior: Vec3,
    acq: &AcqSettings,
    ctn: &CtnConfig,
) -> std::io::Result<String> {
    std::fs::create_dir_all(dir)?;
    let blob = firmware_blob(ephs, t_first, prior, snap.fs, snap.n_ms(), acq, ctn);
    write_hex_words(&dir.join("blob.hex"), &blob)?;
    write_hex_words(&dir.join("samples.hex"), &snap.pack_bits())?;
    let spm = snap.samples_per_ms();
    let model = HwModel::new(spm);
    let t_epoch = t_first + epoch_offset(snap) / snap.fs;
    let mut out = String::new();
    // every job the firmware will run, in its order
    let half = (acq.bins as f64 - 1.0) / 2.0;
    for c in candidates(ephs, t_epoch, prior, acq.mask_deg) {
        for b in 0..acq.bins {
            let f = c.doppler_hz + acq.fe_offset_hz + (b as f64 - half) * acq.bin_hz;
            let w = nco_word(f, snap.fs);
            let p = model.powers_u32(snap, c.prn, w);
            let pf: Vec<f64> = p.iter().map(|v| *v as f64).collect();
            let (k, v, _) = peak_of(&pf);
            let sum: u64 = p.iter().map(|v| *v as u64).sum();
            writeln!(
                out,
                "job {} {} {} {} {} {} {}",
                c.prn,
                b,
                w,
                k,
                v as u32,
                sum,
                fnv1a(&p)
            )
            .unwrap();
        }
    }
    let r = process(snap, &model, ephs, t_epoch, prior, acq, ctn, None);
    for d in &r.detections {
        writeln!(
            out,
            "det {} {} {:.17e} {:.17e} {:.17e}",
            d.prn, d.detected as u8, d.metric, d.code_phase, d.freq_hz
        )
        .unwrap();
    }
    match &r.fix {
        Some(f) => {
            write!(
                out,
                "fix {} {} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {:.17e} {} dropped",
                f.ok as u8,
                f.prns.len(),
                f.pos[0],
                f.pos[1],
                f.pos[2],
                f.bias_m,
                f.dt_s,
                f.rms_m,
                f.hdop,
                f.iterations
            )
            .unwrap();
            for p in &f.dropped {
                write!(out, " {p}").unwrap();
            }
            out.push('\n');
        }
        None => out.push_str("nofix\n"),
    }
    std::fs::write(dir.join("expect.txt"), &out)?;
    Ok(out)
}

/// Result of comparing the firmware's log with `expect.txt`.
#[derive(Debug, Default)]
pub struct Check {
    pub jobs: usize,
    pub jobs_exact: usize,
    pub dets: usize,
    pub dets_agree: usize,
    pub fix_both: bool,
    pub fix_ok_agree: bool,
    /// Distance between the firmware's and the host's position, m.
    pub fix_diff_m: f64,
    pub fix_dt_diff_s: f64,
    pub fw_pos: Option<Vec3>,
    pub fw_ok: bool,
    pub fw_sats: usize,
    /// "cycles" line of the firmware: (name, value) pairs.
    pub cycles: Vec<(String, u64)>,
    pub problems: Vec<String>,
}

fn lines_of<'a>(text: &'a str, tag: &str) -> Vec<Vec<&'a str>> {
    text.lines()
        .map(|l| l.split_whitespace().collect::<Vec<_>>())
        .filter(|f| f.first() == Some(&tag))
        .collect()
}

fn num(s: &str) -> f64 {
    s.parse::<f64>().unwrap_or(f64::NAN)
}

/// Compare a firmware log with the expected text. `tol_m` bounds the
/// position difference.
pub fn check(log: &str, expect: &str, tol_m: f64) -> Check {
    let mut c = Check::default();
    let (fj, ej) = (lines_of(log, "job"), lines_of(expect, "job"));
    c.jobs = ej.len();
    if fj.len() != ej.len() {
        c.problems
            .push(format!("{} jobs in the log, {} expected", fj.len(), ej.len()));
    }
    for (i, (f, e)) in fj.iter().zip(&ej).enumerate() {
        if f.len() >= 8 && f[1..8] == e[1..8] {
            c.jobs_exact += 1;
        } else if c.problems.len() < 10 {
            c.problems
                .push(format!("job {i}: firmware {:?}, expected {:?}", &f[1..], &e[1..]));
        }
    }
    let (fd, ed) = (lines_of(log, "det"), lines_of(expect, "det"));
    c.dets = ed.len();
    for (f, e) in fd.iter().zip(&ed) {
        // firmware: metric x1e6, code phase x1e9, frequency x1e3 (integers)
        let agree = f.len() >= 6
            && f[1] == e[1]
            && f[2] == e[2]
            && (num(f[3]) / 1e6 - num(e[3])).abs() <= 1e-6 * num(e[3]).abs().max(1.0)
            && (num(f[4]) / 1e9 - num(e[4])).abs() <= 1e-6
            && (num(f[5]) / 1e3 - num(e[5])).abs() <= 1e-3;
        if agree {
            c.dets_agree += 1;
        } else if c.problems.len() < 10 {
            c.problems
                .push(format!("detection: firmware {:?}, expected {:?}", &f[1..], &e[1..]));
        }
    }
    let (ff, ef) = (lines_of(log, "fix"), lines_of(expect, "fix"));
    if let (Some(f), Some(e)) = (ff.first(), ef.first()) {
        if f.len() >= 12 && e.len() >= 12 {
            c.fix_both = true;
            let fp = [num(f[3]) / 1e6, num(f[4]) / 1e6, num(f[5]) / 1e6];
            let ep = [num(e[3]), num(e[4]), num(e[5])];
            c.fw_pos = Some(fp);
            c.fw_ok = f[1] == "1";
            c.fw_sats = f[2].parse().unwrap_or(0);
            c.fix_ok_agree = f[1] == e[1] && f[2] == e[2] && f[12..] == e[12..];
            c.fix_diff_m = norm(sub(fp, ep));
            c.fix_dt_diff_s = (num(f[7]) / 1e9 - num(e[7])).abs();
            if !c.fix_ok_agree {
                c.problems
                    .push(format!("fix status: firmware {:?}, expected {:?}", &f[1..3], &e[1..3]));
            }
            if c.fix_diff_m > tol_m {
                c.problems
                    .push(format!("fix differs by {:.6} m (tolerance {tol_m} m)", c.fix_diff_m));
            }
        }
    } else if ff.is_empty() != ef.is_empty() {
        c.problems.push("a fix on one side only".into());
    }
    if let Some(l) = lines_of(log, "cycles").first() {
        for kv in l[1..].chunks(2) {
            if kv.len() == 2 {
                c.cycles.push((kv[0].to_string(), kv[1].parse().unwrap_or(0)));
            }
        }
    } else {
        c.problems.push("no cycles line: did the firmware finish?".into());
    }
    if c.jobs_exact != c.jobs {
        c.problems.push(format!(
            "{} of {} accelerator jobs differ",
            c.jobs - c.jobs_exact,
            c.jobs
        ));
    }
    if c.dets_agree != c.dets || fd.len() != ed.len() {
        c.problems
            .push(format!("{} of {} detections agree", c.dets_agree, c.dets));
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fnv_reference_values() {
        // FNV-1a 32 of the empty input and of the bytes 00 00 00 00
        assert_eq!(fnv1a(&[]), 2_166_136_261);
        assert_eq!(fnv1a(&[0]), 0x4b95_f515);
    }

    #[test]
    fn check_finds_a_flipped_power() {
        let expect = "job 1 0 5 10 99 1000 1234\ndet 1 1 1.0e1 1.0e1 1.0e3\nfix 1 6 1e6 2e6 3e6 0 0 1 1 5 dropped\n";
        let good = "job 1 0 5 10 99 1000 1234 777\ndet 1 1 10000000 10000000000 1000000\n\
                    fix 1 6 1000000000000 2000000000000 3000000000000 0 0 1 1 5 dropped\ncycles total 5\n";
        let c = check(good, expect, 1e-3);
        assert!(c.problems.is_empty(), "{:?}", c.problems);
        let bad = good.replace("1234 777", "1235 777");
        assert_eq!(check(&bad, expect, 1e-3).jobs_exact, 0);
    }
}
