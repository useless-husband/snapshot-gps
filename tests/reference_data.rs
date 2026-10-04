//! Checks against independent public reference data committed as small
//! excerpts in tests/data:
//!
//! * brdc0940_excerpt.13n - broadcast ephemerides logged by IGS stations on
//!   2013-04-04 (IGS daily merged RINEX navigation file);
//! * igs17344_excerpt.sp3 - IGS final precise orbits for the same day
//!   (combination of the IGS analysis centres, accurate to a few cm).
//!
//! The satellite position computed from the broadcast ephemeris by
//! `Ephemeris::position` must agree with the precise orbit to within the
//! known accuracy of broadcast orbits plus the antenna offset (a few metres).
//! An error in any term of IS-GPS-200 Table 20-IV shows up as kilometres.

use softgps::consts::{wrap_week, C};
use softgps::coords::{norm, sub};
use softgps::rinex::{parse_rinex_nav, parse_sp3, sp3_interpolate};

const NAV: &str = include_str!("data/brdc0940_excerpt.13n");
const SP3: &str = include_str!("data/igs17344_excerpt.sp3");

#[test]
fn broadcast_orbits_match_igs_precise_orbits() {
    let ephs = parse_rinex_nav(NAV);
    let sp3 = parse_sp3(SP3);
    assert!(sp3.len() > 40);
    let sow0 = 4.0 * 86_400.0 + 6.0 * 3600.0; // 06:00
    let mut worst = 0.0f64;
    let mut checked = 0;
    for prn in [1u8, 11, 17, 20, 32] {
        for k in 0..7 {
            let t = sow0 + 900.0 * k as f64 - 1800.0 + 450.0; // 05:37:30 .. 07:07:30
            let eph = ephs
                .iter()
                .filter(|e| e.prn == prn)
                .min_by(|a, b| {
                    wrap_week(a.toe - t)
                        .abs()
                        .partial_cmp(&wrap_week(b.toe - t).abs())
                        .unwrap()
                })
                .unwrap();
            let (p, clk) = sp3_interpolate(&sp3, prn, t, 8).expect("sp3 coverage");
            let d = norm(sub(eph.position(t).pos, p));
            assert!(d < 6.0, "PRN {prn} at {t}: broadcast vs precise {d:.2} m");
            worst = worst.max(d);
            // broadcast clock polynomial vs IGS clock: a few ns
            let dt = wrap_week(t - eph.toc);
            let poly = eph.af0 + eph.af1 * dt + eph.af2 * dt * dt;
            assert!(
                ((poly - clk) * C).abs() < 15.0,
                "PRN {prn}: clock {:.2} m",
                (poly - clk) * C
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 35);
    eprintln!("worst broadcast-vs-precise orbit difference: {worst:.2} m");
}

#[test]
fn sp3_interpolation_reproduces_tabulated_points() {
    // leave-one-out: interpolate at a tabulated epoch from its neighbours
    let sp3 = parse_sp3(SP3);
    let pts: Vec<_> = sp3.iter().filter(|p| p.prn == 11).cloned().collect();
    let mid = pts[pts.len() / 2];
    let others: Vec<_> = sp3
        .iter()
        .filter(|p| !(p.prn == 11 && p.sow == mid.sow))
        .cloned()
        .collect();
    let (p, _) = sp3_interpolate(&others, 11, mid.sow, 8).unwrap();
    let d = norm(sub(p, mid.pos));
    assert!(d < 0.05, "{d}");
}

/// Real navigation words received from PRN 1 in the CTTC recording must pass
/// the IS-GPS-200 parity check and decode to exactly the ephemeris that IGS
/// stations logged for that satellite (same IODE): an end-to-end check of
/// parity, bit positions, two's-complement handling and scale factors
/// against data this code did not produce.
#[test]
fn real_words_decode_to_igs_broadcast_record() {
    use softgps::navmsg::{check_word, decode_ephemeris, parse_subframe};
    let text = include_str!("data/cttc_prn01_words.txt");
    let mut sfs = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("subframe")) {
        let words: Vec<u32> = line
            .split(':')
            .nth(1)
            .unwrap()
            .split_whitespace()
            .map(|h| u32::from_str_radix(h, 16).unwrap())
            .collect();
        assert_eq!(words.len(), 10);
        let bits: Vec<u8> = words
            .iter()
            .flat_map(|w| (0..30).rev().map(move |b| ((w >> b) & 1) as u8))
            .collect();
        let sf = parse_subframe(&bits).expect("TLM/HOW parity");
        assert!(sf.all_ok(), "parity failure in {line}");
        // every single-bit error in every word is detected
        let (mut d29, mut d30) = (0, 0);
        for w in &words {
            for b in 0..30 {
                assert!(check_word(w ^ (1 << b), d29, d30).is_none());
            }
            d29 = (w >> 1) & 1;
            d30 = w & 1;
        }
        sfs.push(sf);
    }
    assert_eq!(sfs.iter().map(|s| s.id).collect::<Vec<_>>(), vec![1, 2, 3]);
    let dec = decode_ephemeris(1, &sfs[0], &sfs[1], &sfs[2], 1500).expect("consistent IODE/IODC");
    assert_eq!(dec.week, 1734);
    assert_eq!(dec.iode, 11);
    let refs = parse_rinex_nav(NAV);
    let r = softgps::verify::find_reference(&dec, &refs).expect("IGS record with IODE 11");
    let (lsb, field) = softgps::verify::compare_ephemeris(&dec, r);
    // RINEX prints 12 significant digits, far finer than one LSB
    assert!(lsb < 0.01, "largest difference {lsb} LSB in {field}");
    assert_eq!(dec.iodc, r.iodc);
    assert_eq!(dec.health, r.health);
    // TOW of subframe 1: HOW count * 6 - 6 must be a multiple of 30 s
    assert_eq!(sfs[0].start_time() % 30.0, 0.0);
}
