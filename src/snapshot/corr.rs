//! Correlators for snapshot acquisition. Both compute, for one PRN and one
//! carrier frequency, the non-coherent correlation power at every code
//! phase of one code period:
//!
//! ```text
//!   y[n]     = x[n] * exp(-j 2 pi f n / fs)                (carrier wipe-off)
//!   c_m[k]   = sum over n in chunk m of y[n] * code[(n - k) mod S]
//!   power[k] = sum over the chunks m of |c_m[k]|^2
//! ```
//!
//! where S is the number of samples per millisecond (one C/A code period),
//! the chunks are consecutive milliseconds, and `code[i]` is the C/A chip at
//! sample `i` of the period, `ca[floor(i * 1023 / S)]`. A peak at `k` means
//! the code period starts `k` samples after each chunk start.
//!
//! * [`FloatCorrelator`] works on any snapshot with an exact carrier (FFT,
//!   single precision); the software pipeline uses it.
//! * [`HwModel`] is the bit-exact model of the accelerator in `rtl/`: one-bit
//!   samples, a 32-bit phase accumulator, an 8-phase carrier table with
//!   values in {+-1, +-2}, integer accumulators. Its FFT path gives exactly
//!   the integers the hardware produces (checked against the direct
//!   time-domain sum in the tests and against the RTL in `tests/rtl`).

use super::capture::{sign_bit, Snapshot};
use crate::ca::{ca_code, ca_code_bits};
use crate::consts::CODE_LEN;
use rustfft::num_complex::{Complex32, Complex64};
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;

/// Anything that can produce a power grid for one (PRN, frequency) pair.
pub trait Correlate: Sync {
    /// Power at each of the S code phases, summed over the snapshot's whole
    /// milliseconds.
    fn power(&self, snap: &Snapshot, prn: u8, freq_hz: f64) -> Vec<f64>;
}

/// The C/A code of `prn` sampled at `spm` samples per period, as 0/1 chips.
pub fn sampled_code_bits(prn: u8, spm: usize) -> Vec<u8> {
    let bits = ca_code_bits(prn);
    (0..spm).map(|i| bits[i * CODE_LEN / spm]).collect()
}

pub struct FloatCorrelator {
    spm: usize,
    fwd: Arc<dyn Fft<f32>>,
    inv: Arc<dyn Fft<f32>>,
    /// conj(FFT(code)) for each PRN 1..=32 (index prn-1).
    codes: Vec<Vec<Complex32>>,
}

impl FloatCorrelator {
    pub fn new(spm: usize) -> Self {
        let mut planner = FftPlanner::<f32>::new();
        let fwd = planner.plan_fft_forward(spm);
        let inv = planner.plan_fft_inverse(spm);
        let codes = (1..=32u8)
            .map(|prn| {
                let ca = ca_code(prn);
                let mut c: Vec<Complex32> = (0..spm)
                    .map(|i| Complex32::new(ca[i * CODE_LEN / spm] as f32, 0.0))
                    .collect();
                fwd.process(&mut c);
                c.iter().map(|v| v.conj()).collect()
            })
            .collect();
        Self { spm, fwd, inv, codes }
    }
}

impl Correlate for FloatCorrelator {
    fn power(&self, snap: &Snapshot, prn: u8, freq_hz: f64) -> Vec<f64> {
        let spm = self.spm;
        let code = &self.codes[(prn - 1) as usize];
        let mut out = vec![0.0f64; spm];
        let mut buf = vec![Complex32::new(0.0, 0.0); spm];
        let w = -2.0 * std::f64::consts::PI * freq_hz / snap.fs;
        for (m, chunk) in snap.x.chunks_exact(spm).enumerate() {
            for (i, (b, v)) in buf.iter_mut().zip(chunk).enumerate() {
                let n = (m * spm + i) as f64;
                // phase reduced in f64 before the f32 rotation: n * w is large
                let ph = (n * w).rem_euclid(2.0 * std::f64::consts::PI);
                let (s, c) = ph.sin_cos();
                *b = v * Complex32::new(c as f32, s as f32);
            }
            self.fwd.process(&mut buf);
            for (b, c) in buf.iter_mut().zip(code) {
                *b *= c;
            }
            self.inv.process(&mut buf);
            let scale = 1.0 / spm as f64;
            for (o, b) in out.iter_mut().zip(&buf) {
                let (re, im) = (b.re as f64 * scale, b.im as f64 * scale);
                *o += re * re + im * im;
            }
        }
        out
    }
}

// ---------------------------------------------------------------- hardware

/// Width of the carrier phase accumulator.
pub const NCO_BITS: u32 = 32;
/// Most chunks (milliseconds) one job may integrate: 14 * 2 * (3 * 4092)^2
/// < 2^32, so the 32-bit power accumulators cannot overflow at <= 4.092 MS/s.
pub const MAX_CHUNKS: usize = 14;

/// Frequency word of the carrier NCO: round(f / fs * 2^32), two's complement.
pub fn nco_word(freq_hz: f64, fs: f64) -> u32 {
    let w = (freq_hz / fs * 4_294_967_296.0).round() as i64;
    w as u32
}

/// The carrier table: (cos, sin) for the top three bits of the phase. The
/// eight points (+-2, +-1), (+-1, +-2) all have magnitude sqrt(5) and sit
/// within 4.1 degrees of the centre of their 45-degree sector.
pub fn carrier_lut(phase: u32) -> (i32, i32) {
    const LUT: [(i32, i32); 8] = [(2, 1), (1, 2), (-1, 2), (-2, 1), (-2, -1), (-1, -2), (1, -2), (2, -1)];
    LUT[(phase >> (NCO_BITS - 3)) as usize]
}

/// Carrier wipe-off of one one-bit sample (I and Q sign bits, set =
/// negative) at NCO phase `phase`: y = x * (c - j s). Both parts are odd
/// numbers in -3..=3.
pub fn wipe(i_bit: u32, q_bit: u32, phase: u32) -> (i32, i32) {
    let (c, s) = carrier_lut(phase);
    let xi = 1 - 2 * i_bit as i32;
    let xq = 1 - 2 * q_bit as i32;
    (xi * c + xq * s, xq * c - xi * s)
}

/// Bit-exact model of the correlator accelerator.
pub struct HwModel {
    spm: usize,
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
    codes: Vec<Vec<Complex64>>,
}

impl HwModel {
    pub fn new(spm: usize) -> Self {
        let mut planner = FftPlanner::<f64>::new();
        let fwd = planner.plan_fft_forward(spm);
        let inv = planner.plan_fft_inverse(spm);
        let codes = (1..=32u8)
            .map(|prn| {
                let mut c: Vec<Complex64> = sampled_code_bits(prn, spm)
                    .iter()
                    .map(|b| Complex64::new(1.0 - 2.0 * *b as f64, 0.0))
                    .collect();
                fwd.process(&mut c);
                c.iter().map(|v| v.conj()).collect()
            })
            .collect();
        Self { spm, fwd, inv, codes }
    }

    /// The wiped-off integer samples the accelerator's lanes see.
    pub fn wiped(snap: &Snapshot, word: u32) -> Vec<(i32, i32)> {
        let mut phase = 0u32;
        snap.x
            .iter()
            .map(|v| {
                let y = wipe(sign_bit(v.re), sign_bit(v.im), phase);
                phase = phase.wrapping_add(word);
                y
            })
            .collect()
    }

    /// Exact 32-bit powers for one job (FFT path).
    pub fn powers_u32(&self, snap: &Snapshot, prn: u8, word: u32) -> Vec<u32> {
        let spm = self.spm;
        let chunks = snap.x.len() / spm;
        assert!((1..=MAX_CHUNKS).contains(&chunks), "1..={MAX_CHUNKS} chunks per job");
        let y = Self::wiped(snap, word);
        let code = &self.codes[(prn - 1) as usize];
        let mut acc = vec![0u64; spm];
        let mut buf = vec![Complex64::new(0.0, 0.0); spm];
        for chunk in y.chunks_exact(spm) {
            for (b, v) in buf.iter_mut().zip(chunk) {
                *b = Complex64::new(v.0 as f64, v.1 as f64);
            }
            self.fwd.process(&mut buf);
            for (b, c) in buf.iter_mut().zip(code) {
                *b *= c;
            }
            self.inv.process(&mut buf);
            for (a, b) in acc.iter_mut().zip(&buf) {
                let i = (b.re / spm as f64).round() as i64;
                let q = (b.im / spm as f64).round() as i64;
                *a += (i * i + q * q) as u64;
            }
        }
        acc.iter()
            .map(|a| u32::try_from(*a).expect("bounded by MAX_CHUNKS"))
            .collect()
    }

    /// Exact powers by the direct time-domain sum, lane by lane, the way the
    /// hardware computes them (slow; for tests and RTL vectors).
    pub fn powers_direct(snap: &Snapshot, prn: u8, word: u32, phases: std::ops::Range<usize>) -> Vec<u32> {
        let spm = samples_per_ms_of(snap);
        let code = sampled_code_bits(prn, spm);
        let y = Self::wiped(snap, word);
        phases
            .map(|k| {
                let mut p: u64 = 0;
                for chunk in 0..y.len() / spm {
                    let (mut i, mut q) = (0i64, 0i64);
                    for t in 0..spm {
                        let n = chunk * spm + t;
                        let c = code[(n + spm * 16 - k) % spm];
                        let (yi, yq) = y[n];
                        if c == 0 {
                            i += yi as i64;
                            q += yq as i64;
                        } else {
                            i -= yi as i64;
                            q -= yq as i64;
                        }
                    }
                    p += (i * i + q * q) as u64;
                }
                p as u32
            })
            .collect()
    }
}

fn samples_per_ms_of(s: &Snapshot) -> usize {
    s.samples_per_ms()
}

impl Correlate for HwModel {
    fn power(&self, snap: &Snapshot, prn: u8, freq_hz: f64) -> Vec<f64> {
        self.powers_u32(snap, prn, nco_word(freq_hz, snap.fs))
            .into_iter()
            .map(|p| p as f64)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::Rng;

    fn noisy_snapshot(seed: u64, ms: usize, prn: u8, delay: usize, f: f64, amp: f64) -> Snapshot {
        let spm = 4000;
        let code = sampled_code_bits(prn, spm);
        let mut rng = Rng::new(seed);
        let x = (0..ms * spm)
            .map(|n| {
                let c = 1.0 - 2.0 * code[(n + spm - delay) % spm] as f64;
                let ph = 2.0 * std::f64::consts::PI * f * n as f64 / 4e6 + 0.3;
                Complex32::new(
                    (amp * c * ph.cos() + rng.gauss()) as f32,
                    (amp * c * ph.sin() + rng.gauss()) as f32,
                )
            })
            .collect();
        Snapshot::from_samples(4e6, 0, x, true)
    }

    #[test]
    fn carrier_table_is_a_rotation() {
        // every entry has magnitude^2 5 and lies in its own 45-degree sector
        for p in 0..8u32 {
            let (c, s) = carrier_lut(p << 29);
            assert_eq!(c * c + s * s, 5);
            let ang = (s as f64).atan2(c as f64).to_degrees().rem_euclid(360.0);
            let centre = 22.5 + 45.0 * p as f64;
            assert!((ang - centre).abs() < 4.2, "sector {p}: {ang}");
        }
        assert_eq!(nco_word(-1000.0, 4e6), (-(1073742i64)) as u32);
        assert_eq!(nco_word(1e6, 4e6), 1 << 30);
    }

    #[test]
    fn fft_path_equals_direct_sum() {
        let seed = 7;
        let s = noisy_snapshot(seed, 2, 13, 1234, 1500.0, 0.3);
        let m = HwModel::new(4000);
        let w = nco_word(1490.0, 4e6);
        let fast = m.powers_u32(&s, 13, w);
        for r in [0..40, 1210..1260, 3970..4000] {
            let direct = HwModel::powers_direct(&s, 13, w, r.clone());
            assert_eq!(&fast[r.clone()], &direct[..], "seed {seed}, phases {r:?}");
        }
    }

    #[test]
    fn both_correlators_find_the_planted_code_phase() {
        let s = noisy_snapshot(3, 4, 7, 2711, -2200.0, 0.25);
        let f = FloatCorrelator::new(4000).power(&s, 7, -2200.0);
        let h = HwModel::new(4000).power(&s, 7, -2200.0);
        for p in [f, h] {
            let k = (0..4000).max_by(|a, b| p[*a].partial_cmp(&p[*b]).unwrap()).unwrap();
            assert!((k as i64 - 2711).abs() <= 1, "peak at {k}");
        }
    }

    #[test]
    fn worst_case_power_fits_32_bits() {
        // all-equal samples and code phase that matches: |c| = 3 * 4092 per chunk
        let worst: u64 = MAX_CHUNKS as u64 * 2 * (3 * 4092u64).pow(2);
        assert!(worst < 1u64 << 32);
    }
}
