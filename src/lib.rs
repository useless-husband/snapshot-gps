//! soft-gps: a GPS L1 C/A software receiver written from scratch.
//!
//! Raw IQ samples go in; satellites are acquired, tracked and their
//! navigation messages decoded; pseudoranges and broadcast ephemerides give
//! the receiver position. See `docs/DESIGN.md` for the architecture.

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
pub mod synth;
pub mod track;
pub mod util;
pub mod verify;
