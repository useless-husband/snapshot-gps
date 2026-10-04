//! Raw sample input: interleaved I/Q or real-only files of 8- or 16-bit
//! integers, with a configurable sample rate and intermediate frequency.
//!
//! The file is memory-mapped, so a 1.6 GB recording costs no RAM up front and
//! every tracking channel can read the block it needs at its own pace.

use rustfft::num_complex::Complex32;
use std::fs::File;
use std::path::Path;

/// How samples are laid out in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SampleFormat {
    /// Signed 8-bit I, Q, I, Q, ... (HackRF, many SDR captures).
    I8Iq,
    /// Signed 16-bit little-endian I, Q, ... (USRP "ishort", GNSS-SDR samples).
    I16Iq,
    /// Unsigned 8-bit offset-binary I, Q (RTL-SDR); 127.5 is zero.
    U8Iq,
    /// Signed 8-bit real samples at an intermediate frequency (SiGe GN3S, SoftGNSS data).
    I8Real,
    /// Signed 16-bit little-endian real samples.
    I16Real,
}

impl SampleFormat {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "i8iq" | "int8iq" | "ibyte" => Ok(Self::I8Iq),
            "i16iq" | "int16iq" | "ishort" => Ok(Self::I16Iq),
            "u8iq" | "uint8iq" => Ok(Self::U8Iq),
            "i8" | "i8real" | "int8" => Ok(Self::I8Real),
            "i16" | "i16real" | "int16" => Ok(Self::I16Real),
            _ => Err(format!(
                "unknown sample format '{s}' (use i8iq, i16iq, u8iq, i8real or i16real)"
            )),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::I8Iq => "i8iq",
            Self::I16Iq => "i16iq",
            Self::U8Iq => "u8iq",
            Self::I8Real => "i8real",
            Self::I16Real => "i16real",
        }
    }

    /// Bytes per (complex or real) sample.
    pub fn bytes_per_sample(self) -> usize {
        match self {
            Self::I8Iq | Self::U8Iq => 2,
            Self::I16Iq => 4,
            Self::I8Real => 1,
            Self::I16Real => 2,
        }
    }

    pub fn is_complex(self) -> bool {
        matches!(self, Self::I8Iq | Self::I16Iq | Self::U8Iq)
    }
}

/// Front-end description: what the numbers in the file mean.
#[derive(Clone, Copy, Debug)]
pub struct FrontEnd {
    pub format: SampleFormat,
    /// Sample rate, Hz.
    pub fs: f64,
    /// Intermediate frequency, Hz (0 for complex baseband).
    pub f_if: f64,
}

enum Storage {
    Map(memmap2::Mmap),
    Owned(Vec<u8>),
}

/// A recording ready to be read block by block.
pub struct Signal {
    storage: Storage,
    pub fe: FrontEnd,
    /// Bytes skipped at the start of the file.
    offset: usize,
    n: usize,
}

impl Signal {
    /// Memory-map `path`, skipping `skip_bytes` of header.
    pub fn open(path: &Path, fe: FrontEnd, skip_bytes: usize) -> std::io::Result<Self> {
        let file = File::open(path)?;
        // SAFETY: the file is opened read-only and the receiver never writes
        // through the map. Another process truncating the file while we run
        // would be a user error (as with any mmap reader).
        let map = unsafe { memmap2::Mmap::map(&file)? };
        let len = map.len().saturating_sub(skip_bytes);
        Ok(Self {
            n: len / fe.format.bytes_per_sample(),
            storage: Storage::Map(map),
            fe,
            offset: skip_bytes,
        })
    }

    /// Wrap bytes already in memory (used by tests and the generator).
    pub fn from_bytes(bytes: Vec<u8>, fe: FrontEnd) -> Self {
        Self {
            n: bytes.len() / fe.format.bytes_per_sample(),
            storage: Storage::Owned(bytes),
            fe,
            offset: 0,
        }
    }

    /// Number of samples available.
    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Duration in seconds.
    pub fn duration(&self) -> f64 {
        self.n as f64 / self.fe.fs
    }

    fn bytes(&self) -> &[u8] {
        match &self.storage {
            Storage::Map(m) => &m[self.offset..],
            Storage::Owned(v) => &v[self.offset..],
        }
    }

    /// Convert samples `start .. start + out.len()` to complex floats.
    /// Real formats produce a zero imaginary part. Returns the number of
    /// samples actually read (fewer at the end of the file).
    pub fn read(&self, start: usize, out: &mut [Complex32]) -> usize {
        if start >= self.n {
            return 0;
        }
        let n = out.len().min(self.n - start);
        let b = self.bytes();
        let bps = self.fe.format.bytes_per_sample();
        let src = &b[start * bps..(start + n) * bps];
        match self.fe.format {
            SampleFormat::I8Iq => {
                for (o, c) in out.iter_mut().zip(src.as_chunks::<2>().0) {
                    *o = Complex32::new(c[0] as i8 as f32, c[1] as i8 as f32);
                }
            }
            SampleFormat::U8Iq => {
                for (o, c) in out.iter_mut().zip(src.as_chunks::<2>().0) {
                    *o = Complex32::new(c[0] as f32 - 127.5, c[1] as f32 - 127.5);
                }
            }
            SampleFormat::I16Iq => {
                for (o, c) in out.iter_mut().zip(src.as_chunks::<4>().0) {
                    let i = i16::from_le_bytes([c[0], c[1]]);
                    let q = i16::from_le_bytes([c[2], c[3]]);
                    *o = Complex32::new(i as f32, q as f32);
                }
            }
            SampleFormat::I8Real => {
                for (o, c) in out.iter_mut().zip(src.iter()) {
                    *o = Complex32::new(*c as i8 as f32, 0.0);
                }
            }
            SampleFormat::I16Real => {
                for (o, c) in out.iter_mut().zip(src.as_chunks::<2>().0) {
                    *o = Complex32::new(i16::from_le_bytes([c[0], c[1]]) as f32, 0.0);
                }
            }
        }
        n
    }
}

/// Encode complex samples (already scaled to integer units) into `format`.
/// Real formats keep the real part only. Values are rounded and clipped, the
/// way an ADC would.
pub fn encode(samples: &[Complex32], format: SampleFormat, out: &mut Vec<u8>) {
    fn q8(x: f32) -> u8 {
        (x.round().clamp(-128.0, 127.0) as i8) as u8
    }
    fn q16(x: f32) -> [u8; 2] {
        (x.round().clamp(-32768.0, 32767.0) as i16).to_le_bytes()
    }
    fn qu8(x: f32) -> u8 {
        (x + 127.5).round().clamp(0.0, 255.0) as u8
    }
    out.reserve(samples.len() * format.bytes_per_sample());
    for s in samples {
        match format {
            SampleFormat::I8Iq => {
                out.push(q8(s.re));
                out.push(q8(s.im));
            }
            SampleFormat::U8Iq => {
                out.push(qu8(s.re));
                out.push(qu8(s.im));
            }
            SampleFormat::I16Iq => {
                out.extend_from_slice(&q16(s.re));
                out.extend_from_slice(&q16(s.im));
            }
            SampleFormat::I8Real => out.push(q8(s.re)),
            SampleFormat::I16Real => out.extend_from_slice(&q16(s.re)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_every_format() {
        let xs: Vec<Complex32> = (0..50)
            .map(|i| Complex32::new(i as f32 - 25.0, 20.0 - i as f32))
            .collect();
        for fmt in [
            SampleFormat::I8Iq,
            SampleFormat::I16Iq,
            SampleFormat::I8Real,
            SampleFormat::I16Real,
        ] {
            let mut bytes = Vec::new();
            encode(&xs, fmt, &mut bytes);
            assert_eq!(bytes.len(), xs.len() * fmt.bytes_per_sample());
            let sig = Signal::from_bytes(
                bytes,
                FrontEnd {
                    format: fmt,
                    fs: 1.0,
                    f_if: 0.0,
                },
            );
            assert_eq!(sig.len(), xs.len());
            let mut back = vec![Complex32::new(0.0, 0.0); 60];
            assert_eq!(sig.read(0, &mut back), 50);
            for (a, b) in xs.iter().zip(back.iter()) {
                assert_eq!(a.re, b.re, "{fmt:?}");
                let im = if fmt.is_complex() { a.im } else { 0.0 };
                assert_eq!(im, b.im, "{fmt:?}");
            }
            // reading from the middle
            let mut part = vec![Complex32::new(0.0, 0.0); 5];
            assert_eq!(sig.read(47, &mut part), 3);
            assert_eq!(part[0].re, xs[47].re);
        }
    }

    #[test]
    fn u8_offset_binary() {
        let sig = Signal::from_bytes(
            vec![0, 255, 127, 128],
            FrontEnd {
                format: SampleFormat::U8Iq,
                fs: 1.0,
                f_if: 0.0,
            },
        );
        let mut v = vec![Complex32::new(0.0, 0.0); 2];
        sig.read(0, &mut v);
        assert_eq!(v[0], Complex32::new(-127.5, 127.5));
        assert_eq!(v[1], Complex32::new(-0.5, 0.5));
    }

    #[test]
    fn clipping_like_an_adc() {
        let mut b = Vec::new();
        encode(&[Complex32::new(300.0, -300.0)], SampleFormat::I8Iq, &mut b);
        assert_eq!(b, vec![127u8, 128u8]); // 127, -128
    }

    #[test]
    fn parse_names() {
        for f in [
            SampleFormat::I8Iq,
            SampleFormat::I16Iq,
            SampleFormat::U8Iq,
            SampleFormat::I8Real,
            SampleFormat::I16Real,
        ] {
            assert_eq!(SampleFormat::parse(f.name()).unwrap(), f);
        }
        assert!(SampleFormat::parse("float").is_err());
    }
}
