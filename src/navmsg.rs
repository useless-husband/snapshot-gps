//! The 50 bit/s navigation message (IS-GPS-200 section 20.3): word parity,
//! bit and frame synchronisation, and decoding of subframes 1-3 (clock and
//! ephemeris) and subframe 4 page 18 (ionosphere and UTC parameters).
//!
//! A word is held as a `u32` whose 30 low bits are D1..D30, D1 most
//! significant. A subframe is 10 words = 300 bits = 6 s.

use crate::consts::GPS_PI;
use crate::ephem::Ephemeris;

/// The 8-bit TLM preamble 10001011.
pub const PREAMBLE: u32 = 0b1000_1011;

/// Data bits that feed each parity bit D25..D30 (IS-GPS-200 Table 20-XIV),
/// 1-based indices into d1..d24.
const PARITY_SETS: [&[u32]; 6] = [
    &[1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23],
    &[2, 3, 4, 6, 7, 11, 12, 13, 14, 15, 18, 19, 21, 24],
    &[1, 3, 4, 5, 7, 8, 12, 13, 14, 15, 16, 19, 20, 22],
    &[2, 4, 5, 6, 8, 9, 13, 14, 15, 16, 17, 20, 21, 23],
    &[1, 3, 5, 6, 7, 9, 10, 14, 15, 16, 17, 18, 21, 22, 24],
    &[3, 5, 6, 8, 9, 10, 11, 13, 15, 19, 22, 23, 24],
];
/// Which of D29* (0) or D30* (1) of the previous word enters each parity bit.
const PARITY_PREV: [u32; 6] = [0, 1, 0, 1, 1, 0];

const fn mask(set: &[u32]) -> u32 {
    let mut m = 0u32;
    let mut i = 0;
    while i < set.len() {
        m |= 1 << (24 - set[i]);
        i += 1;
    }
    m
}

const PARITY_MASKS: [u32; 6] = [
    mask(PARITY_SETS[0]),
    mask(PARITY_SETS[1]),
    mask(PARITY_SETS[2]),
    mask(PARITY_SETS[3]),
    mask(PARITY_SETS[4]),
    mask(PARITY_SETS[5]),
];

/// Six parity bits D25..D30 for source data d1..d24 (24-bit, d1 = MSB) given
/// the last two transmitted bits of the previous word.
pub fn parity(d: u32, d29s: u32, d30s: u32) -> u32 {
    let mut p = 0;
    for k in 0..6 {
        let prev = if PARITY_PREV[k] == 0 { d29s } else { d30s };
        let bit = ((d & PARITY_MASKS[k]).count_ones() & 1) ^ prev;
        p = (p << 1) | bit;
    }
    p
}

/// Check a received 30-bit word; on success return its source data d1..d24.
pub fn check_word(word: u32, d29s: u32, d30s: u32) -> Option<u32> {
    let data = (word >> 6) & 0xFF_FFFF;
    let d = if d30s == 1 { data ^ 0xFF_FFFF } else { data };
    (parity(d, d29s, d30s) == (word & 0x3F)).then_some(d)
}

/// Encode source data into a transmitted word.
pub fn encode_word(d: u32, d29s: u32, d30s: u32) -> u32 {
    let tx = if d30s == 1 { d ^ 0xFF_FFFF } else { d } & 0xFF_FFFF;
    (tx << 6) | parity(d & 0xFF_FFFF, d29s, d30s)
}

/// Encode a word whose last two data bits are free ("t" bits of words 2 and
/// 10), choosing them so that D29 = D30 = 0 as IS-GPS-200 requires.
pub fn encode_word_zero_tail(d: u32, d29s: u32, d30s: u32) -> u32 {
    for t in 0..4 {
        let w = encode_word((d & !3) | t, d29s, d30s);
        if w & 3 == 0 {
            return w;
        }
    }
    unreachable!("two free bits always reach D29 = D30 = 0")
}

/// A subframe after parity checking.
#[derive(Clone, Debug)]
pub struct Subframe {
    /// The ten 30-bit words as received (polarity already corrected).
    pub raw: [u32; 10],
    /// Source data d1..d24 of each word (valid where `ok[i]`).
    pub data: [u32; 10],
    pub ok: [bool; 10],
    /// Subframe ID from the HOW (1..=5).
    pub id: u8,
    /// HOW TOW count: GPS time of the *next* subframe's leading edge / 6 s.
    pub tow_count: u32,
}

impl Subframe {
    pub fn all_ok(&self) -> bool {
        self.ok.iter().all(|b| *b)
    }

    /// GPS time (s of week, satellite time) at the leading edge of this subframe.
    pub fn start_time(&self) -> f64 {
        self.tow_count as f64 * 6.0 - 6.0
    }

    /// Unsigned field of `len` bits starting at subframe bit `pos` (1-based,
    /// counting parity bits, as in the IS-GPS-200 figures).
    pub fn bits(&self, pos: usize, len: usize) -> u64 {
        let mut v = 0u64;
        for p in pos..pos + len {
            let w = (p - 1) / 30;
            let b = (p - 1) % 30; // 0..23 are data bits
            debug_assert!(b < 24, "bit {p} is a parity bit");
            let bit = (self.data[w] >> (23 - b)) & 1;
            v = (v << 1) | bit as u64;
        }
        v
    }

    /// Two's-complement field.
    pub fn sbits(&self, pos: usize, len: usize) -> i64 {
        sign_extend(self.bits(pos, len), len)
    }

    /// Field split across two places (MSBs then LSBs), unsigned.
    pub fn bits2(&self, p1: usize, l1: usize, p2: usize, l2: usize) -> u64 {
        (self.bits(p1, l1) << l2) | self.bits(p2, l2)
    }

    pub fn sbits2(&self, p1: usize, l1: usize, p2: usize, l2: usize) -> i64 {
        sign_extend(self.bits2(p1, l1, p2, l2), l1 + l2)
    }
}

fn sign_extend(v: u64, len: usize) -> i64 {
    let shift = 64 - len;
    ((v << shift) as i64) >> shift
}

/// Parse 300 polarity-corrected bits (0/1) into a subframe. Word 1 is checked
/// with D29* = D30* = 0, which IS-GPS-200 guarantees because word 10 of every
/// subframe ends in two zero parity bits.
pub fn parse_subframe(bits: &[u8]) -> Option<Subframe> {
    assert!(bits.len() >= 300);
    let mut words = [0u32; 10];
    for (w, word) in words.iter_mut().enumerate() {
        *word = bits[w * 30..w * 30 + 30]
            .iter()
            .fold(0u32, |a, b| (a << 1) | *b as u32);
    }
    let mut data = [0u32; 10];
    let mut ok = [false; 10];
    let (mut d29, mut d30) = (0, 0);
    for w in 0..10 {
        if let Some(d) = check_word(words[w], d29, d30) {
            data[w] = d;
            ok[w] = true;
        }
        d29 = (words[w] >> 1) & 1;
        d30 = words[w] & 1;
    }
    if !ok[0] || !ok[1] || (data[0] >> 16) != PREAMBLE {
        return None;
    }
    let id = ((data[1] >> 2) & 7) as u8;
    if !(1..=5).contains(&id) {
        return None;
    }
    let tow_count = data[1] >> 7;
    if tow_count >= 100_800 {
        return None;
    }
    Some(Subframe {
        raw: words,
        data,
        ok,
        id,
        tow_count,
    })
}

/// Klobuchar coefficients (alpha in s, s/sc, s/sc^2, s/sc^3; beta in s, ...).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IonoParams {
    pub alpha: [f64; 4],
    pub beta: [f64; 4],
}

/// Parameters from subframe 4 page 18.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Page18 {
    pub iono: IonoParams,
    /// Current leap seconds GPS - UTC.
    pub dt_ls: i32,
}

/// Decode subframe 4 page 18 (SV ID 56), if this is that page.
pub fn decode_page18(sf: &Subframe) -> Option<Page18> {
    if sf.id != 4 || !sf.all_ok() || sf.bits(63, 6) != 56 {
        return None;
    }
    let p = |pos, len, scale: f64| sf.sbits(pos, len) as f64 * scale;
    Some(Page18 {
        iono: IonoParams {
            alpha: [
                p(69, 8, 2f64.powi(-30)),
                p(77, 8, 2f64.powi(-27)),
                p(91, 8, 2f64.powi(-24)),
                p(99, 8, 2f64.powi(-24)),
            ],
            beta: [
                p(107, 8, 2f64.powi(11)),
                p(121, 8, 2f64.powi(14)),
                p(129, 8, 2f64.powi(16)),
                p(137, 8, 2f64.powi(16)),
            ],
        },
        dt_ls: sf.sbits(241, 8) as i32,
    })
}

/// Assemble an ephemeris from subframes 1, 2 and 3 of one satellite. Returns
/// None unless all three passed parity and their issue-of-data numbers agree
/// (IODE in 2 and 3 equal the 8 LSBs of IODC), which guards against mixing
/// two data sets across an upload.
pub fn decode_ephemeris(prn: u8, s1: &Subframe, s2: &Subframe, s3: &Subframe, week_base: u32) -> Option<Ephemeris> {
    if !(s1.all_ok() && s2.all_ok() && s3.all_ok()) || s1.id != 1 || s2.id != 2 || s3.id != 3 {
        return None;
    }
    let iodc = s1.bits2(83, 2, 211, 8) as u16;
    let iode2 = s2.bits(61, 8) as u8;
    let iode3 = s3.bits(271, 8) as u8;
    if iode2 != iode3 || iode2 as u16 != iodc & 0xFF {
        return None;
    }
    let wn10 = s1.bits(61, 10) as u32;
    let week = resolve_week(wn10, week_base);
    let sc = GPS_PI;
    let e = Ephemeris {
        prn,
        week,
        iodc,
        iode: iode2,
        ura: s1.bits(73, 4) as u8,
        health: s1.bits(77, 6) as u8,
        tgd: s1.sbits(197, 8) as f64 * 2f64.powi(-31),
        toc: s1.bits(219, 16) as f64 * 16.0,
        af2: s1.sbits(241, 8) as f64 * 2f64.powi(-55),
        af1: s1.sbits(249, 16) as f64 * 2f64.powi(-43),
        af0: s1.sbits(271, 22) as f64 * 2f64.powi(-31),
        crs: s2.sbits(69, 16) as f64 * 2f64.powi(-5),
        dn: s2.sbits(91, 16) as f64 * 2f64.powi(-43) * sc,
        m0: s2.sbits2(107, 8, 121, 24) as f64 * 2f64.powi(-31) * sc,
        cuc: s2.sbits(151, 16) as f64 * 2f64.powi(-29),
        e: s2.bits2(167, 8, 181, 24) as f64 * 2f64.powi(-33),
        cus: s2.sbits(211, 16) as f64 * 2f64.powi(-29),
        sqrt_a: s2.bits2(227, 8, 241, 24) as f64 * 2f64.powi(-19),
        toe: s2.bits(271, 16) as f64 * 16.0,
        fit_flag: s2.bits(287, 1) as u8,
        cic: s3.sbits(61, 16) as f64 * 2f64.powi(-29),
        omega0: s3.sbits2(77, 8, 91, 24) as f64 * 2f64.powi(-31) * sc,
        cis: s3.sbits(121, 16) as f64 * 2f64.powi(-29),
        i0: s3.sbits2(137, 8, 151, 24) as f64 * 2f64.powi(-31) * sc,
        crc: s3.sbits(181, 16) as f64 * 2f64.powi(-5),
        omega: s3.sbits2(197, 8, 211, 24) as f64 * 2f64.powi(-31) * sc,
        omega_dot: s3.sbits(241, 24) as f64 * 2f64.powi(-43) * sc,
        idot: s3.sbits(279, 14) as f64 * 2f64.powi(-43) * sc,
    };
    Some(e)
}

/// The navigation message carries the week modulo 1024. Pick the full week in
/// [week_base, week_base + 1024).
pub fn resolve_week(wn10: u32, week_base: u32) -> u32 {
    let mut w = (week_base / 1024) * 1024 + wn10;
    if w < week_base {
        w += 1024;
    }
    w
}

// ---------------------------------------------------------------- encoding
// Used by the synthetic signal generator. Encoding is written separately from
// decoding (field table below), so a wrong bit position in one does not
// silently agree with the other: the round-trip test catches it.

/// Builder that places fields into the 24 data bits of 10 words.
struct SfWriter {
    data: [u32; 10],
}

impl SfWriter {
    fn put(&mut self, pos: usize, len: usize, value: i64) {
        let v = (value as u64) & ((1u64 << len) - 1);
        for k in 0..len {
            let p = pos + k;
            let w = (p - 1) / 30;
            let b = (p - 1) % 30;
            assert!(b < 24, "bit {p} is a parity bit");
            let bit = ((v >> (len - 1 - k)) & 1) as u32;
            self.data[w] &= !(1 << (23 - b));
            self.data[w] |= bit << (23 - b);
        }
    }
    fn put2(&mut self, p1: usize, l1: usize, p2: usize, l2: usize, value: i64) {
        let v = value as u64;
        self.put(p1, l1, (v >> l2) as i64);
        self.put(p2, l2, (v & ((1 << l2) - 1)) as i64);
    }
}

/// Quantise `x / scale` to the integer that will be broadcast.
fn q(x: f64, scale: f64) -> i64 {
    (x / scale).round() as i64
}

/// Round an ephemeris to exactly what the 50 bit/s message can represent.
pub fn quantise_ephemeris(e: &Ephemeris) -> Ephemeris {
    let mut s = SubframeSet::from_ephemeris(e);
    s.tow_counts = [1, 2, 3, 4, 5];
    let sfs = s.subframes();
    decode_ephemeris(e.prn, &sfs[0], &sfs[1], &sfs[2], e.week.saturating_sub(e.week % 1024)).unwrap()
}

/// Source data of subframes 1-5 for one satellite.
pub struct SubframeSet {
    data: [[u32; 10]; 5],
    /// HOW TOW count to put into each subframe.
    pub tow_counts: [u32; 5],
}

impl SubframeSet {
    pub fn from_ephemeris(e: &Ephemeris) -> Self {
        let sc = GPS_PI;
        let mut s1 = SfWriter { data: [0; 10] };
        s1.put(61, 10, (e.week % 1024) as i64);
        s1.put(71, 2, 1); // C/A code on L2
        s1.put(73, 4, e.ura as i64);
        s1.put(77, 6, e.health as i64);
        s1.put(83, 2, (e.iodc >> 8) as i64);
        s1.put(197, 8, q(e.tgd, 2f64.powi(-31)));
        s1.put(211, 8, (e.iodc & 0xFF) as i64);
        s1.put(219, 16, q(e.toc, 16.0));
        s1.put(241, 8, q(e.af2, 2f64.powi(-55)));
        s1.put(249, 16, q(e.af1, 2f64.powi(-43)));
        s1.put(271, 22, q(e.af0, 2f64.powi(-31)));

        let mut s2 = SfWriter { data: [0; 10] };
        s2.put(61, 8, e.iode as i64);
        s2.put(69, 16, q(e.crs, 2f64.powi(-5)));
        s2.put(91, 16, q(e.dn / sc, 2f64.powi(-43)));
        s2.put2(107, 8, 121, 24, q(e.m0 / sc, 2f64.powi(-31)));
        s2.put(151, 16, q(e.cuc, 2f64.powi(-29)));
        s2.put2(167, 8, 181, 24, q(e.e, 2f64.powi(-33)));
        s2.put(211, 16, q(e.cus, 2f64.powi(-29)));
        s2.put2(227, 8, 241, 24, q(e.sqrt_a, 2f64.powi(-19)));
        s2.put(271, 16, q(e.toe, 16.0));
        s2.put(287, 1, e.fit_flag as i64);

        let mut s3 = SfWriter { data: [0; 10] };
        s3.put(61, 16, q(e.cic, 2f64.powi(-29)));
        s3.put2(77, 8, 91, 24, q(e.omega0 / sc, 2f64.powi(-31)));
        s3.put(121, 16, q(e.cis, 2f64.powi(-29)));
        s3.put2(137, 8, 151, 24, q(e.i0 / sc, 2f64.powi(-31)));
        s3.put(181, 16, q(e.crc, 2f64.powi(-5)));
        s3.put2(197, 8, 211, 24, q(e.omega / sc, 2f64.powi(-31)));
        s3.put(241, 24, q(e.omega_dot / sc, 2f64.powi(-43)));
        s3.put(271, 8, e.iode as i64);
        s3.put(279, 14, q(e.idot / sc, 2f64.powi(-43)));

        // Subframe 5: a dummy page (data ID 1, SV ID 0) of alternating ones
        // and zeros, which is what IS-GPS-200 specifies for unused pages.
        let mut s5 = SfWriter { data: [0; 10] };
        for w in 2..10 {
            s5.data[w] = 0xAA_AAAA;
        }
        s5.put(61, 2, 1);
        s5.put(63, 6, 0);

        Self {
            data: [s1.data, s2.data, s3.data, [0; 10], s5.data],
            tow_counts: [0; 5],
        }
    }

    /// Fill subframe 4 with page 18 (ionosphere + UTC).
    pub fn set_page18(&mut self, p: &Page18) {
        let mut s4 = SfWriter { data: [0; 10] };
        s4.put(61, 2, 1);
        s4.put(63, 6, 56);
        let a = p.iono.alpha;
        let b = p.iono.beta;
        s4.put(69, 8, q(a[0], 2f64.powi(-30)));
        s4.put(77, 8, q(a[1], 2f64.powi(-27)));
        s4.put(91, 8, q(a[2], 2f64.powi(-24)));
        s4.put(99, 8, q(a[3], 2f64.powi(-24)));
        s4.put(107, 8, q(b[0], 2f64.powi(11)));
        s4.put(121, 8, q(b[1], 2f64.powi(14)));
        s4.put(129, 8, q(b[2], 2f64.powi(16)));
        s4.put(137, 8, q(b[3], 2f64.powi(16)));
        s4.put(241, 8, p.dt_ls as i64);
        s4.put(271, 8, p.dt_ls as i64);
        self.data[3] = s4.data;
    }

    /// The five subframes (with TLM and HOW filled in) as parsed structures.
    pub fn subframes(&self) -> Vec<Subframe> {
        let bits = self.encode_bits(0, 0);
        bits.chunks(300).map(|c| parse_subframe(c).unwrap()).collect()
    }

    /// Transmitted bits (0/1) of subframes 1..5, starting from the D29*/D30*
    /// of the previous subframe's last word.
    pub fn encode_bits(&self, mut d29s: u32, mut d30s: u32) -> Vec<u8> {
        let mut out = Vec::with_capacity(1500);
        for (k, sf) in self.data.iter().enumerate() {
            let mut d = *sf;
            d[0] = PREAMBLE << 16; // TLM message, integrity and reserved bits 0
            d[1] = (self.tow_counts[k] << 7) | (((k + 1) as u32) << 2);
            for (w, dw) in d.iter().enumerate() {
                let word = if w == 1 || w == 9 {
                    encode_word_zero_tail(*dw, d29s, d30s)
                } else {
                    encode_word(*dw, d29s, d30s)
                };
                for b in (0..30).rev() {
                    out.push(((word >> b) & 1) as u8);
                }
                d29s = (word >> 1) & 1;
                d30s = word & 1;
            }
        }
        out
    }
}

// ------------------------------------------------- bit and frame sync

/// Find the data-bit edge in a run of 1 ms prompt correlations: count sign
/// changes at each of the 20 possible positions within a bit and take the
/// position with most changes. Returns (offset 0..20, changes at best, changes
/// at second best).
pub fn bit_sync(prompt: &[f32]) -> Option<(usize, u32, u32)> {
    let mut hist = [0u32; 20];
    for k in 1..prompt.len() {
        if (prompt[k] > 0.0) != (prompt[k - 1] > 0.0) {
            hist[k % 20] += 1;
        }
    }
    let mut idx: Vec<usize> = (0..20).collect();
    idx.sort_by_key(|i| std::cmp::Reverse(hist[*i]));
    let (best, second) = (hist[idx[0]], hist[idx[1]]);
    // Need a clear winner: several transitions and at least twice the runner-up.
    (best >= 6 && best >= 2 * second.max(1)).then_some((idx[0], best, second))
}

/// Sum 20 prompt values per bit starting at `offset`. Returns the soft bits
/// and the index (into `prompt`) of each bit's first millisecond.
pub fn integrate_bits(prompt: &[f32], offset: usize) -> (Vec<f32>, Vec<usize>) {
    let mut bits = Vec::new();
    let mut starts = Vec::new();
    let mut k = offset;
    while k + 20 <= prompt.len() {
        bits.push(prompt[k..k + 20].iter().sum());
        starts.push(k);
        k += 20;
    }
    (bits, starts)
}

/// A located subframe: index of its first bit and the decoded content.
#[derive(Clone, Debug)]
pub struct FoundSubframe {
    pub bit_index: usize,
    pub sf: Subframe,
}

/// Frame synchronisation: find the preamble (either polarity, because the
/// Costas loop has a 180 degree ambiguity), confirm it with word parity and a
/// second preamble 300 bits later or a consistent TOW, then parse every
/// subframe on that 300-bit grid.
pub fn frame_sync(soft: &[f32]) -> (Vec<FoundSubframe>, bool) {
    let hard: Vec<u8> = soft.iter().map(|v| (*v < 0.0) as u8).collect();
    let flip = |b: &[u8]| -> Vec<u8> { b.iter().map(|x| x ^ 1).collect() };
    for start in 0..hard.len().saturating_sub(300) {
        for inverted in [false, true] {
            let win: Vec<u8> = if inverted {
                flip(&hard[start..start + 300])
            } else {
                hard[start..start + 300].to_vec()
            };
            let pre = win[..8].iter().fold(0u32, |a, b| (a << 1) | *b as u32);
            if pre != PREAMBLE {
                continue;
            }
            let Some(first) = parse_subframe(&win) else {
                continue;
            };
            // confirmation: the next subframe (if present) parses and its TOW is +1
            let next = start + 300;
            let confirmed = if next + 300 <= hard.len() {
                let w2: Vec<u8> = if inverted {
                    flip(&hard[next..next + 300])
                } else {
                    hard[next..next + 300].to_vec()
                };
                parse_subframe(&w2).is_some_and(|s| s.tow_count == (first.tow_count + 1) % 100_800)
            } else {
                false
            };
            if !confirmed {
                continue;
            }
            // parse the whole grid, including any subframe before `start`
            let mut out = Vec::new();
            let mut s = start % 300;
            while s + 300 <= hard.len() {
                let w: Vec<u8> = if inverted {
                    flip(&hard[s..s + 300])
                } else {
                    hard[s..s + 300].to_vec()
                };
                if let Some(sf) = parse_subframe(&w) {
                    out.push(FoundSubframe { bit_index: s, sf });
                }
                s += 300;
            }
            return (out, inverted);
        }
    }
    (Vec::new(), false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ephem::sample_eph;

    #[test]
    fn parity_round_trip_and_single_bit_errors_detected() {
        let mut rng = crate::util::Rng::new(11);
        for _ in 0..2000 {
            let d = (rng.next_u64() & 0xFF_FFFF) as u32;
            let (a, b) = ((rng.next_u64() & 1) as u32, (rng.next_u64() & 1) as u32);
            let w = encode_word(d, a, b);
            assert_eq!(check_word(w, a, b), Some(d));
            // the (32,26) Hamming code detects every single-bit error
            for bit in 0..30 {
                assert_eq!(check_word(w ^ (1 << bit), a, b), None, "bit {bit}");
            }
        }
    }

    #[test]
    fn zero_tail_words() {
        for d in [0u32, 0xFF_FFFF, 0x12_3456, 0xAB_CDEF] {
            for (a, b) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                let w = encode_word_zero_tail(d, a, b);
                assert_eq!(w & 3, 0);
                assert!(check_word(w, a, b).is_some());
            }
        }
    }

    #[test]
    fn ephemeris_encode_decode_round_trip() {
        let e = quantise_ephemeris(&sample_eph());
        let mut set = SubframeSet::from_ephemeris(&e);
        set.tow_counts = [61_201, 61_202, 61_203, 61_204, 61_205];
        let p18 = Page18 {
            iono: IonoParams {
                alpha: [2.142e-8, 1.49e-8, -1.192e-7, -5.96e-8],
                beta: [1.208e5, 32768.0, -262144.0, 131072.0],
            },
            dt_ls: 16,
        };
        set.set_page18(&p18);
        let sfs = set.subframes();
        assert_eq!(sfs.len(), 5);
        for (k, sf) in sfs.iter().enumerate() {
            assert!(sf.all_ok());
            assert_eq!(sf.id as usize, k + 1);
            assert_eq!(sf.tow_count, 61_201 + k as u32);
        }
        let d = decode_ephemeris(1, &sfs[0], &sfs[1], &sfs[2], 1024).unwrap();
        assert_eq!(d, e);
        // representable values survive exactly; check a few against the input
        let orig = sample_eph();
        assert!((d.sqrt_a - orig.sqrt_a).abs() < 2f64.powi(-19));
        assert!((d.e - orig.e).abs() < 2f64.powi(-33));
        assert!((d.m0 - orig.m0).abs() < 2f64.powi(-31) * GPS_PI);
        let got = decode_page18(&sfs[3]).unwrap();
        assert_eq!(got.dt_ls, 16);
        // within half a quantisation step of what was sent
        let lsb_a = [2f64.powi(-30), 2f64.powi(-27), 2f64.powi(-24), 2f64.powi(-24)];
        let lsb_b = [2f64.powi(11), 2f64.powi(14), 2f64.powi(16), 2f64.powi(16)];
        for k in 0..4 {
            assert!((got.iono.alpha[k] - p18.iono.alpha[k]).abs() <= 0.5 * lsb_a[k]);
            assert!((got.iono.beta[k] - p18.iono.beta[k]).abs() <= 0.5 * lsb_b[k]);
        }
    }

    #[test]
    fn mismatched_iode_is_rejected() {
        let e = quantise_ephemeris(&sample_eph());
        let mut e2 = e.clone();
        e2.iode = e.iode.wrapping_add(1);
        let a = SubframeSet::from_ephemeris(&e).subframes();
        let b = SubframeSet::from_ephemeris(&e2).subframes();
        assert!(decode_ephemeris(1, &a[0], &b[1], &a[2], 1024).is_none());
    }

    #[test]
    fn week_rollover() {
        assert_eq!(resolve_week(710, 1500), 1734);
        assert_eq!(resolve_week(200, 1500), 2248);
        assert_eq!(resolve_week(476, 1500), 1500);
    }

    #[test]
    fn frame_sync_finds_inverted_stream_with_offset() {
        let e = quantise_ephemeris(&sample_eph());
        let mut set = SubframeSet::from_ephemeris(&e);
        set.tow_counts = [100, 101, 102, 103, 104];
        let mut bits = vec![1u8, 0, 1, 1, 0, 1, 0]; // junk before
        bits.extend(set.encode_bits(0, 0));
        // soft bits with inverted polarity
        let soft: Vec<f32> = bits.iter().map(|b| if *b == 0 { -1.0 } else { 1.0 }).collect();
        let (found, inverted) = frame_sync(&soft);
        assert!(inverted);
        assert_eq!(found.len(), 5);
        assert_eq!(found[0].bit_index, 7);
        assert_eq!(found[2].sf.id, 3);
        assert_eq!(found[2].sf.start_time(), 101.0 * 6.0);
    }

    #[test]
    fn bit_sync_finds_edges() {
        let mut rng = crate::util::Rng::new(3);
        let mut prompt = Vec::new();
        let mut sign = 1.0f32;
        for k in 0..2000 {
            if (k + 20 - 7) % 20 == 0 && rng.uniform() < 0.5 {
                sign = -sign;
            }
            prompt.push(sign * 10.0 + rng.gauss() as f32 * 2.0);
        }
        let (off, best, _) = bit_sync(&prompt).unwrap();
        assert_eq!(off, 7);
        assert!(best > 20);
    }
}
