//! Snapshot positioning: a fix from a few milliseconds of signal.
//!
//! Pipeline (all in this module, no tracking and no navigation-message
//! decoding):
//!
//! 1. [`capture`]: cut 1-14 ms from a recording, optionally to one bit.
//! 2. [`acquire`]: predict visible satellites and their Doppler from
//!    broadcast ephemerides, a coarse position and a coarse time; search a
//!    few frequency bins and every code phase with a [`corr`] correlator.
//! 3. [`ctn`]: coarse-time navigation from the code phases.
//!
//! [`experiment`] runs the pipeline over many snapshots of the real
//! recording and compares the fixes with the full receiver's.

pub mod acquire;
pub mod blob;
pub mod capture;
pub mod corr;
pub mod ctn;
pub mod experiment;
pub mod soc;

use crate::coords::Vec3;
use crate::ephem::Ephemeris;
use acquire::{acquire, candidates, to_obs, AcqSettings, Candidate, Detection};
use capture::Snapshot;
use corr::Correlate;
use ctn::{CodeObs, CtnConfig, CtnFix};

#[derive(Clone, Debug)]
pub struct SnapshotResult {
    pub candidates: Vec<Candidate>,
    pub detections: Vec<Detection>,
    /// Observations handed to the solver (detected satellites, strongest
    /// first, at most `max_sats`).
    pub obs: Vec<CodeObs>,
    pub fix: Option<CtnFix>,
}

/// Run the whole pipeline on one snapshot. `ephs` holds one ephemeris per
/// PRN (see [`acquire::select_ephemerides`]); `t_epoch` is the coarse GPS
/// time of the epoch sample ([`acquire::epoch_offset`]).
#[allow(clippy::too_many_arguments)]
pub fn process(
    snap: &Snapshot,
    corr: &dyn Correlate,
    ephs: &[Ephemeris],
    t_epoch: f64,
    prior: Vec3,
    acq: &AcqSettings,
    ctn_cfg: &CtnConfig,
    max_sats: Option<usize>,
) -> SnapshotResult {
    let cands = candidates(ephs, t_epoch, prior, acq.mask_deg);
    let dets = acquire(snap, corr, &cands, acq);
    let mut obs: Vec<CodeObs> = dets.iter().filter(|d| d.detected).map(|d| to_obs(snap, d)).collect();
    // strongest first (stable, so equal metrics keep PRN order)
    obs.sort_by(|a, b| b.metric.partial_cmp(&a.metric).unwrap());
    if let Some(k) = max_sats {
        obs.truncate(k);
    }
    let e: Vec<&Ephemeris> = obs
        .iter()
        .map(|o| {
            ephs.iter()
                .find(|e| e.prn == o.prn)
                .expect("candidate has an ephemeris")
        })
        .collect();
    let fix = ctn::solve(&obs, &e, t_epoch, prior, ctn_cfg);
    SnapshotResult {
        candidates: cands,
        detections: dets,
        obs,
        fix,
    }
}
