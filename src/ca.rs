//! C/A (coarse/acquisition) code generator, IS-GPS-200 section 3.3.2.3.
//!
//! Each satellite's 1023-chip code is the modulo-2 sum of two 10-stage linear
//! feedback shift registers:
//!
//! * G1: polynomial 1 + x^3 + x^10, i.e. feedback from stages 3 and 10;
//! * G2: polynomial 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10.
//!
//! Both start as all ones. G1's output is stage 10. G2's output for a given
//! PRN is the XOR of two of its stages (the "phase selector" taps of Table
//! 3-Ia), which is the same as G2 delayed by a PRN-specific number of chips.

use crate::consts::CODE_LEN;

/// G2 phase-selector taps for PRN 1..=32 (IS-GPS-200 Table 3-Ia).
pub const G2_TAPS: [(usize, usize); 32] = [
    (2, 6),
    (3, 7),
    (4, 8),
    (5, 9),
    (1, 9),
    (2, 10),
    (1, 8),
    (2, 9),
    (3, 10),
    (2, 3),
    (3, 4),
    (5, 6),
    (6, 7),
    (7, 8),
    (8, 9),
    (9, 10),
    (1, 4),
    (2, 5),
    (3, 6),
    (4, 7),
    (5, 8),
    (6, 9),
    (1, 3),
    (4, 6),
    (5, 7),
    (6, 8),
    (7, 9),
    (8, 10),
    (1, 6),
    (2, 7),
    (3, 8),
    (4, 9),
];

/// Generate the C/A code of `prn` (1..=32) as 1023 chips of 0/1.
pub fn ca_code_bits(prn: u8) -> [u8; CODE_LEN] {
    assert!((1..=32).contains(&prn), "PRN {prn} out of range 1..=32");
    let (t1, t2) = G2_TAPS[(prn - 1) as usize];
    // reg[i] is stage i+1.
    let mut g1 = [1u8; 10];
    let mut g2 = [1u8; 10];
    let mut out = [0u8; CODE_LEN];
    for chip in out.iter_mut() {
        let g2_out = g2[t1 - 1] ^ g2[t2 - 1];
        *chip = g1[9] ^ g2_out;
        let f1 = g1[2] ^ g1[9];
        let f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9];
        g1.rotate_right(1);
        g1[0] = f1;
        g2.rotate_right(1);
        g2[0] = f2;
    }
    out
}

/// The C/A code as +1/-1 values. Logic 0 maps to +1 and logic 1 to -1, the
/// usual BPSK convention; the receiver only needs consistency.
pub fn ca_code(prn: u8) -> [i8; CODE_LEN] {
    let bits = ca_code_bits(prn);
    let mut out = [0i8; CODE_LEN];
    for (o, b) in out.iter_mut().zip(bits.iter()) {
        *o = if *b == 0 { 1 } else { -1 };
    }
    out
}

/// The first ten chips as an octal number, first chip as most significant bit
/// (the form IS-GPS-200 Table 3-Ia prints them in).
pub fn first_ten_chips_octal(prn: u8) -> u32 {
    let bits = ca_code_bits(prn);
    bits[..10].iter().fold(0u32, |acc, b| (acc << 1) | *b as u32)
}

/// Sample the code of `prn` at `fs` Hz for `n` samples starting at code phase
/// 0, with code rate `chip_rate`.
pub fn sampled_code(prn: u8, fs: f64, chip_rate: f64, n: usize) -> Vec<f32> {
    let code = ca_code(prn);
    let step = chip_rate / fs;
    (0..n)
        .map(|i| {
            let chip = ((i as f64 * step) as usize) % CODE_LEN;
            code[chip] as f32
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// "First 10 chips C/A, octal" column of IS-GPS-200 Table 3-Ia, PRN 1..32.
    /// These numbers come from the interface specification, not from this code.
    const OCTAL: [u32; 32] = [
        0o1440, 0o1620, 0o1710, 0o1744, 0o1133, 0o1455, 0o1131, 0o1454, 0o1626, 0o1504, 0o1642,
        0o1750, 0o1764, 0o1772, 0o1775, 0o1776, 0o1156, 0o1467, 0o1633, 0o1715, 0o1746, 0o1763,
        0o1063, 0o1706, 0o1743, 0o1761, 0o1770, 0o1774, 0o1127, 0o1453, 0o1625, 0o1712,
    ];

    #[test]
    fn first_ten_chips_match_is_gps_200() {
        for prn in 1..=32u8 {
            assert_eq!(
                first_ten_chips_octal(prn),
                OCTAL[(prn - 1) as usize],
                "PRN {prn}: got {:o}",
                first_ten_chips_octal(prn)
            );
        }
    }

    #[test]
    fn balanced_code_has_512_ones() {
        // Gold codes of length 1023 from preferred pairs contain 512 ones.
        for prn in 1..=32u8 {
            let ones: u32 = ca_code_bits(prn).iter().map(|b| *b as u32).sum();
            assert_eq!(ones, 512, "PRN {prn}");
        }
    }

    fn circ_corr(a: &[i8], b: &[i8], lag: usize) -> i32 {
        (0..CODE_LEN)
            .map(|i| a[i] as i32 * b[(i + lag) % CODE_LEN] as i32)
            .sum()
    }

    #[test]
    fn gold_code_correlation_is_three_valued() {
        // For n = 10, the Gold-code cross/auto-correlation side lobes take only
        // the values -1, -65 and 63 (t(n) = 2^((n+2)/2) + 1 = 65).
        let codes: Vec<_> = (1..=32u8).map(ca_code).collect();
        for (i, a) in codes.iter().enumerate() {
            assert_eq!(circ_corr(a, a, 0), 1023);
            for lag in 1..CODE_LEN {
                let v = circ_corr(a, a, lag);
                assert!(matches!(v, -1 | -65 | 63), "auto PRN {} lag {lag}: {v}", i + 1);
            }
        }
        // a few cross pairs (all pairs at all lags is 500k sums; sample them)
        for (i, j) in [(0, 1), (4, 19), (10, 31), (16, 22)] {
            for lag in 0..CODE_LEN {
                let v = circ_corr(&codes[i], &codes[j], lag);
                assert!(matches!(v, -1 | -65 | 63), "cross {i},{j} lag {lag}: {v}");
            }
        }
    }
}
