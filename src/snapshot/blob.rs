//! Files for the hardware side: accelerator test vectors and the firmware's
//! data blob.
//!
//! * [`accel_vectors`] writes a one-bit snapshot, a list of jobs and the
//!   exact powers the accelerator must produce for each (from [`HwModel`]);
//!   `hw/sim/accel_tb.cpp` replays them against the RTL.
//! * [`firmware_blob`] packs what the firmware needs besides the samples:
//!   coarse time, prior, front-end settings, CTN limits and the broadcast
//!   ephemerides, in the layout of `struct blob` in `fw/blob.h`.

use super::acquire::{threshold, AcqSettings};
use super::capture::Snapshot;
use super::corr::{nco_word, sampled_code_bits, HwModel};
use super::ctn::CtnConfig;
use crate::coords::Vec3;
use crate::ephem::Ephemeris;
use crate::util::Rng;
use rustfft::num_complex::Complex32;
use std::io::Write;
use std::path::Path;

/// `$readmemh` format: one 32-bit word per line.
pub fn write_hex_words(path: &Path, words: &[u32]) -> std::io::Result<()> {
    let mut s = String::with_capacity(words.len() * 9);
    for w in words {
        s.push_str(&format!("{w:08x}\n"));
    }
    std::fs::write(path, s)
}

/// A synthetic one-bit snapshot of `ms` milliseconds at 4 MS/s: three
/// satellites (PRN, delay in samples, Doppler Hz, amplitude) in Gaussian noise.
pub fn synthetic_snapshot(seed: u64, ms: usize) -> Snapshot {
    let sats = [
        (13u8, 1234usize, 1500.0f64, 0.35f64),
        (1, 3999, -4200.0, 0.25),
        (32, 17, 300.0, 0.2),
    ];
    let codes: Vec<Vec<u8>> = sats.iter().map(|s| sampled_code_bits(s.0, 4000)).collect();
    let mut rng = Rng::new(seed);
    let x = (0..ms * 4000)
        .map(|n| {
            let (mut re, mut im) = (rng.gauss(), rng.gauss());
            for (s, code) in sats.iter().zip(&codes) {
                let c = 1.0 - 2.0 * code[(n + 4000 - s.1) % 4000] as f64;
                let ph = 2.0 * std::f64::consts::PI * s.2 * n as f64 / 4e6 + 0.7;
                re += s.3 * c * ph.cos();
                im += s.3 * c * ph.sin();
            }
            Complex32::new(re as f32, im as f32)
        })
        .collect();
    Snapshot::from_samples(4e6, 0, x, true)
}

/// Accelerator test vectors in `dir`: `samples.hex` (the sample memory),
/// `jobs.txt` (one "PRN FREQ NCHUNKS" line per job, hex FREQ) and
/// `expect_<i>.hex` (4000 powers per job).
pub fn accel_vectors(dir: &Path, seed: u64) -> std::io::Result<usize> {
    std::fs::create_dir_all(dir)?;
    let snap = synthetic_snapshot(seed, 14);
    write_hex_words(&dir.join("samples.hex"), &snap.pack_bits())?;
    let model = HwModel::new(4000);
    // (PRN, frequency, milliseconds): the planted satellites, absent ones,
    // both ends of the PRN range, negative, zero and large frequencies
    // (phase wrap-around), and 1, 2, 3 and 14 chunks
    let jobs: [(u8, f64, usize); 7] = [
        (13, 1500.0, 2),
        (1, -4200.0, 1),
        (32, 300.0, 3),
        (7, 0.0, 1),
        (20, 1_999_000.0, 2),
        (2, -1_234_567.0, 1),
        (13, 1250.0, 14),
    ];
    let mut list = std::fs::File::create(dir.join("jobs.txt"))?;
    for (i, (prn, f, ms)) in jobs.iter().enumerate() {
        let part = Snapshot {
            x: snap.x[..ms * 4000].to_vec(),
            ..snap.clone()
        };
        let w = nco_word(*f, 4e6);
        writeln!(list, "{prn} {w:08x} {ms}")?;
        write_hex_words(&dir.join(format!("expect_{i}.hex")), &model.powers_u32(&part, *prn, w))?;
    }
    Ok(jobs.len())
}

pub const BLOB_MAGIC: u32 = 0x5350_4753; // "SGPS" little-endian
pub const BLOB_VERSION: u32 = 1;
/// Doubles per ephemeris record (see `struct eph` in fw/blob.h).
pub const EPH_DOUBLES: usize = 24;

/// Ephemeris fields in the order of `struct eph`.
pub fn eph_record(e: &Ephemeris) -> [f64; EPH_DOUBLES] {
    [
        e.prn as f64,
        e.week as f64,
        e.toe,
        e.toc,
        e.af0,
        e.af1,
        e.af2,
        e.tgd,
        e.sqrt_a,
        e.e,
        e.m0,
        e.dn,
        e.omega0,
        e.omega_dot,
        e.i0,
        e.idot,
        e.omega,
        e.cuc,
        e.cus,
        e.crc,
        e.crs,
        e.cic,
        e.cis,
        0.0,
    ]
}

/// Everything the firmware needs besides the samples, as little-endian
/// 32-bit words (`struct blob` in fw/blob.h). `t_first` is the coarse GPS
/// time of the first sample.
#[allow(clippy::too_many_arguments)]
pub fn firmware_blob(
    ephs: &[Ephemeris],
    t_first: f64,
    prior: Vec3,
    fs: f64,
    n_ms: usize,
    acq: &AcqSettings,
    ctn: &CtnConfig,
) -> Vec<u32> {
    let spm = (fs / 1000.0).round() as usize;
    let mut w: Vec<u32> = vec![
        BLOB_MAGIC,
        BLOB_VERSION,
        ephs.len() as u32,
        n_ms as u32,
        acq.bins as u32,
        ctn.iono.is_some() as u32,
    ];
    let mut d = vec![
        t_first,
        prior[0],
        prior[1],
        prior[2],
        acq.fe_offset_hz,
        fs,
        acq.bin_hz,
        threshold(n_ms, spm * acq.bins, acq.pfa),
        acq.mask_deg,
        ctn.max_rms_m,
        ctn.max_offset_m,
        ctn.max_dt_s,
    ];
    let io = ctn.iono.unwrap_or(crate::navmsg::IonoParams {
        alpha: [0.0; 4],
        beta: [0.0; 4],
    });
    d.extend_from_slice(&io.alpha);
    d.extend_from_slice(&io.beta);
    for e in ephs {
        d.extend_from_slice(&eph_record(e));
    }
    for v in d {
        let b = v.to_bits();
        w.push(b as u32);
        w.push((b >> 32) as u32);
    }
    w
}
