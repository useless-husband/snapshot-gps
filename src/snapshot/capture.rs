//! A snapshot: a few milliseconds of raw samples cut from a recording, kept
//! either at the recording's resolution or re-quantised to one bit per I and
//! Q component, the way a SnapperGPS-style front end stores them.
//!
//! The one-bit form is also the accelerator's sample memory format: 16
//! samples per 32-bit word, sample `i` of the word in bits `2i` (I) and
//! `2i+1` (Q), a set bit meaning a negative value.

use crate::io::Signal;
use rustfft::num_complex::Complex32;

#[derive(Clone, Debug)]
pub struct Snapshot {
    /// Sample rate, Hz. Must be a whole number of samples per millisecond.
    pub fs: f64,
    /// Index of the first sample in the recording.
    pub start: usize,
    /// The samples. One-bit snapshots hold only +1 and -1.
    pub x: Vec<Complex32>,
    pub one_bit: bool,
}

/// Sign bit used by the one-bit format: 1 for negative values, 0 otherwise.
#[inline]
pub fn sign_bit(v: f32) -> u32 {
    (v < 0.0) as u32
}

impl Snapshot {
    /// Cut `n_ms` milliseconds starting at sample `start`. One-bit snapshots
    /// keep the signs of the raw samples (a comparator, no DC removal);
    /// full-resolution snapshots have their mean removed. Returns None if the
    /// recording is too short or the rate is not a whole number of samples
    /// per millisecond.
    pub fn capture(sig: &Signal, start: usize, n_ms: usize, one_bit: bool) -> Option<Snapshot> {
        let spm = samples_per_ms(sig.fe.fs)?;
        let n = spm * n_ms;
        let mut x = vec![Complex32::new(0.0, 0.0); n];
        if n == 0 || sig.read(start, &mut x) < n {
            return None;
        }
        Some(Self::from_samples(sig.fe.fs, start, x, one_bit))
    }

    /// Build a snapshot from samples already in memory (same rules as
    /// `capture`).
    pub fn from_samples(fs: f64, start: usize, mut x: Vec<Complex32>, one_bit: bool) -> Snapshot {
        if one_bit {
            for v in x.iter_mut() {
                *v = Complex32::new(1.0 - 2.0 * sign_bit(v.re) as f32, 1.0 - 2.0 * sign_bit(v.im) as f32);
            }
        } else if !x.is_empty() {
            let mut m = Complex32::new(0.0, 0.0);
            for v in &x {
                m += v;
            }
            m /= x.len() as f32;
            for v in x.iter_mut() {
                *v -= m;
            }
        }
        Snapshot { fs, start, x, one_bit }
    }

    pub fn samples_per_ms(&self) -> usize {
        samples_per_ms(self.fs).expect("checked at construction")
    }

    /// Whole milliseconds in the snapshot.
    pub fn n_ms(&self) -> usize {
        self.x.len() / self.samples_per_ms()
    }

    /// The one-bit sample memory image (see the module comment). Works on
    /// any snapshot: full-resolution samples are reduced to their signs.
    pub fn pack_bits(&self) -> Vec<u32> {
        let mut words = vec![0u32; self.x.len().div_ceil(16)];
        for (i, v) in self.x.iter().enumerate() {
            let b = sign_bit(v.re) | (sign_bit(v.im) << 1);
            words[i / 16] |= b << (2 * (i % 16));
        }
        words
    }

    /// Inverse of `pack_bits` for `n` samples.
    pub fn from_bits(fs: f64, start: usize, words: &[u32], n: usize) -> Snapshot {
        let x = (0..n)
            .map(|i| {
                let b = (words[i / 16] >> (2 * (i % 16))) & 3;
                Complex32::new(1.0 - 2.0 * (b & 1) as f32, 1.0 - 2.0 * (b >> 1) as f32)
            })
            .collect();
        Snapshot {
            fs,
            start,
            x,
            one_bit: true,
        }
    }
}

/// Samples per millisecond, if the rate is a whole number of them.
pub fn samples_per_ms(fs: f64) -> Option<usize> {
    let spm = fs / 1000.0;
    (spm >= 1.0 && (spm - spm.round()).abs() < 1e-9).then(|| spm.round() as usize)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::Rng;

    #[test]
    fn pack_roundtrip_and_layout() {
        let mut rng = Rng::new(11);
        let x: Vec<Complex32> = (0..4000)
            .map(|_| Complex32::new(rng.gauss() as f32, rng.gauss() as f32))
            .collect();
        let s = Snapshot::from_samples(4e6, 0, x.clone(), true);
        let w = s.pack_bits();
        assert_eq!(w.len(), 250);
        let back = Snapshot::from_bits(4e6, 0, &w, 4000);
        assert_eq!(back.x, s.x);
        // sample 0: I in bit 0, Q in bit 1, set = negative
        assert_eq!(w[0] & 1, sign_bit(x[0].re));
        assert_eq!((w[0] >> 1) & 1, sign_bit(x[0].im));
        assert_eq!((w[1] >> 30) & 1, sign_bit(x[31].re));
        assert_eq!(w[1] >> 31, sign_bit(x[31].im));
    }

    #[test]
    fn rate_must_be_whole_samples_per_ms() {
        assert_eq!(samples_per_ms(4e6), Some(4000));
        assert_eq!(samples_per_ms(4.092e6), Some(4092));
        assert_eq!(samples_per_ms(2.5e3 + 0.5), None);
    }
}
