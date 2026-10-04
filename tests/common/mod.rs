//! Shared helpers for the synthetic-signal tests. Every random choice is
//! seeded; the seed is part of the assertion message.
#![allow(dead_code)]

use softgps::coords::Geodetic;
use softgps::io::{FrontEnd, SampleFormat, Signal};
use softgps::synth::{default_iono, visible_constellation, SatTruth, SynthConfig, SynthSat};

pub const RX_LAT: f64 = 25.0174;
pub const RX_LON: f64 = 121.5398;
pub const RX_H: f64 = 30.0;
pub const WEEK: u32 = 2400;
/// Receiver clock at the first sample: 2 s before a 30 s frame boundary, so
/// subframes 1-4 arrive between 2 s and 26 s.
pub const START_SOW: f64 = 367_198.0;

pub fn rx() -> Geodetic {
    Geodetic::from_deg(RX_LAT, RX_LON, RX_H)
}

pub fn config(fe: FrontEnd, seconds: f64, nsat: usize, cn0: f64, seed: u64) -> SynthConfig {
    let mut ephs = visible_constellation(rx(), WEEK, START_SOW, 10.0, 4);
    ephs.truncate(nsat);
    SynthConfig {
        fe,
        duration: seconds,
        start_sow: START_SOW,
        week: WEEK,
        rx: rx(),
        clock_bias: 2.5e-4,
        clock_drift: 0.0,
        noise_sigma: 12.0,
        seed,
        iono: Some(default_iono()),
        tropo: true,
        sats: ephs.into_iter().map(|eph| SynthSat { eph, cn0 }).collect(),
    }
}

pub fn generate(cfg: &SynthConfig) -> (Signal, Vec<SatTruth>) {
    let (bytes, truth) = cfg.generate_bytes(4);
    (Signal::from_bytes(bytes, cfg.fe), truth)
}

pub fn fe_iq8(fs: f64) -> FrontEnd {
    FrontEnd {
        format: SampleFormat::I8Iq,
        fs,
        f_if: 0.0,
    }
}

/// Circular difference of two code phases, chips, in [-511.5, 511.5].
pub fn chip_diff(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(1023.0);
    if d > 511.5 {
        d - 1023.0
    } else {
        d
    }
}
