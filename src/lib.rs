//! snapshot-gps: a GPS position fix from a few milliseconds of raw signal.
//!
//! Two receivers share this crate. The headline is the snapshot receiver in
//! [`snapshot`]: it takes 1-12 ms of samples, a coarse time and a coarse prior
//! position, acquires code phases with the help of broadcast ephemerides
//! downloaded separately, and solves coarse-time navigation. The second is a
//! conventional tracking receiver (acquisition, tracking loops, navigation
//! message decoding, PVT) that needs about 30 s of signal; it is kept as the
//! reference that the snapshot fixes are measured against. See
//! `docs/DESIGN.md`.

// Signal-processing and navigation maths read more clearly with explicit
// indices than with iterator chains.
#![allow(clippy::needless_range_loop)]

pub mod acq;
pub mod atmos;
pub mod ca;
pub mod consts;
pub mod coords;
pub mod ephem;
pub mod io;
pub mod navmsg;
pub mod output;
pub mod pvt;
pub mod receiver;
pub mod rinex;
pub mod snapshot;
pub mod synth;
pub mod track;
pub mod util;
pub mod verify;
