//! The whole receiver: acquisition -> tracking -> bit/frame sync and message
//! decoding -> pseudoranges at common receive instants -> position fixes.

use crate::acq::{acquire, AcqConfig, AcqResult};
use crate::consts::C;
use crate::ephem::Ephemeris;
use crate::io::Signal;
use crate::navmsg::{
    bit_sync, decode_ephemeris, decode_page18, frame_sync, integrate_bits, IonoParams, Page18, Subframe,
};
use crate::pvt::{solve, solve_velocity, Fix, Obs, PvtOptions};
use crate::track::{track_all, Track, TrackConfig, TrackStart};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct ReceiverConfig {
    pub acq: AcqConfig,
    pub track: TrackConfig,
    pub prns: Vec<u8>,
    pub max_channels: usize,
    pub threads: usize,
    /// Navigation-message weeks are modulo 1024; full week is chosen in
    /// [week_base, week_base + 1024).
    pub week_base: u32,
    /// Spacing of position fixes, ms.
    pub fix_interval_ms: usize,
    pub pvt: PvtOptions,
    /// Ephemerides supplied from outside (e.g. a RINEX file) for satellites
    /// whose message could not be decoded; decoded ones always win.
    pub assist_ephemeris: Vec<Ephemeris>,
    pub assist_iono: Option<IonoParams>,
}

impl Default for ReceiverConfig {
    fn default() -> Self {
        Self {
            acq: AcqConfig::default(),
            track: TrackConfig::default(),
            prns: (1..=32).collect(),
            max_channels: 12,
            threads: 4,
            week_base: 1500,
            fix_interval_ms: 100,
            pvt: PvtOptions::default(),
            assist_ephemeris: Vec::new(),
            assist_iono: None,
        }
    }
}

/// A subframe and the code period (epoch index) where it starts.
#[derive(Clone, Debug)]
pub struct LocatedSubframe {
    pub epoch: usize,
    pub sf: Subframe,
}

#[derive(Clone, Debug)]
pub struct Channel {
    pub acq: AcqResult,
    pub track: Track,
    pub first_lock: Option<usize>,
    /// Epoch index of the first data-bit edge used.
    pub bit_start: Option<usize>,
    pub bit_sync_votes: (u32, u32),
    pub polarity_inverted: bool,
    pub soft_bits: Vec<f32>,
    pub subframes: Vec<LocatedSubframe>,
    pub eph: Option<Ephemeris>,
    pub eph_from_signal: bool,
    pub page18: Option<Page18>,
    /// (epoch index, satellite time at its start) once the TOW is known.
    pub time_anchor: Option<(usize, f64)>,
    pub parity_failures: usize,
    /// Set when the channel turned out to track another satellite's signal.
    pub rejected: Option<String>,
}

impl Channel {
    /// Satellite transmit time (satellite clock) of the signal sample at
    /// fractional sample index `n`, if this channel is timed and locked there.
    pub fn t_sv_at(&self, n: f64) -> Option<f64> {
        let (k0, t0) = self.time_anchor?;
        let ep = &self.track.epochs;
        let k = ep.partition_point(|e| e.sample <= n);
        if k == 0 || k >= ep.len() {
            return None;
        }
        let k = k - 1;
        if !ep[k].locked {
            return None;
        }
        let frac = (n - ep[k].sample) / (ep[k + 1].sample - ep[k].sample);
        Some(t0 + (k as f64 - k0 as f64) * 1e-3 + frac * 1e-3)
    }

    /// Carrier Doppler (Hz) around sample `n`: the NCO frequency averaged
    /// over the 50 code periods centred on it (the PLL's proportional path
    /// makes single-period values jitter by several Hz).
    pub fn doppler_at(&self, n: f64) -> Option<f64> {
        let ep = &self.track.epochs;
        let k = ep.partition_point(|e| e.sample <= n);
        if k < 26 || k + 25 >= ep.len() || !ep[k - 1].locked {
            return None;
        }
        let w = &ep[k - 26..k + 24];
        Some(w.iter().map(|e| e.doppler as f64).sum::<f64>() / w.len() as f64)
    }

    pub fn cn0_at(&self, n: f64) -> f64 {
        let ep = &self.track.epochs;
        let k = ep.partition_point(|e| e.sample <= n).saturating_sub(1);
        ep.get(k).map(|e| e.cn0 as f64).unwrap_or(0.0)
    }
}

#[derive(Clone, Debug, Default)]
pub struct StageTimes {
    pub acquisition: f64,
    pub tracking: f64,
    pub decoding: f64,
    pub navigation: f64,
}

pub struct RunResult {
    pub acq: Vec<AcqResult>,
    pub channels: Vec<Channel>,
    pub fixes: Vec<Fix>,
    /// Sample index of each fix.
    pub fix_samples: Vec<f64>,
    pub iono: Option<IonoParams>,
    pub iono_from_signal: bool,
    pub dt_ls: Option<i32>,
    pub week: Option<u32>,
    pub times: StageTimes,
    /// GPS time of sample 0 implied by the first fix (receiver clock steered).
    pub t0_gps: Option<f64>,
    pub signal_seconds: f64,
    pub fs: f64,
}

/// Decode the navigation message of a tracked channel.
pub fn decode_channel(acq: AcqResult, track: Track, cfg: &ReceiverConfig) -> Channel {
    let mut ch = Channel {
        acq,
        first_lock: track.epochs.iter().position(|e| e.locked),
        track,
        bit_start: None,
        bit_sync_votes: (0, 0),
        polarity_inverted: false,
        soft_bits: Vec::new(),
        subframes: Vec::new(),
        eph: None,
        eph_from_signal: false,
        page18: None,
        time_anchor: None,
        parity_failures: 0,
        rejected: None,
    };
    let Some(k_lock) = ch.first_lock else { return ch };
    let ip: Vec<f32> = ch.track.epochs.iter().map(|e| e.ip).collect();
    let win_end = (k_lock + 3000).min(ip.len());
    let Some((off, best, second)) = bit_sync(&ip[k_lock..win_end]) else {
        return ch;
    };
    ch.bit_sync_votes = (best, second);
    let first_bit = k_lock + off;
    ch.bit_start = Some(first_bit);
    let (soft, starts) = integrate_bits(&ip[first_bit..], 0);
    let (found, inverted) = frame_sync(&soft);
    ch.polarity_inverted = inverted;
    ch.soft_bits = soft;
    for f in found {
        ch.parity_failures += f.sf.ok.iter().filter(|o| !**o).count();
        ch.subframes.push(LocatedSubframe {
            epoch: first_bit + starts[f.bit_index],
            sf: f.sf,
        });
    }
    // time anchor: the first subframe; all later ones must agree with it
    if let Some(first) = ch.subframes.first() {
        let anchor = (first.epoch, first.sf.start_time());
        let consistent = ch.subframes.iter().all(|s| {
            let pred = anchor.1 + (s.epoch as f64 - anchor.0 as f64) * 1e-3;
            (pred - s.sf.start_time()).abs() < 1e-6
        });
        if consistent {
            ch.time_anchor = Some(anchor);
        }
    }
    // ephemeris: subframes 1, 2, 3 that parse and agree on IODE/IODC
    let pick = |id: u8| -> Vec<&Subframe> {
        ch.subframes
            .iter()
            .filter(|s| s.sf.id == id && s.sf.all_ok())
            .map(|s| &s.sf)
            .collect()
    };
    'outer: for s1 in pick(1) {
        for s2 in pick(2) {
            for s3 in pick(3) {
                if let Some(e) = decode_ephemeris(ch.acq.prn, s1, s2, s3, cfg.week_base) {
                    ch.eph = Some(e);
                    ch.eph_from_signal = true;
                    break 'outer;
                }
            }
        }
    }
    ch.page18 = ch.subframes.iter().find_map(|s| decode_page18(&s.sf));
    if ch.eph.is_none() {
        if let Some(e) = cfg.assist_ephemeris_for(ch.acq.prn, ch.time_anchor.map(|a| a.1)) {
            ch.eph = Some(e);
        }
    }
    ch
}

/// A channel locked onto a cross-correlation side lobe demodulates the
/// stronger satellite's data. Subframes 1-3 are unique to each satellite,
/// so two channels holding an identical one (same TOW, same words) are
/// tracking the same signal: keep the stronger, reject the other.
pub fn reject_duplicates(chs: &mut [Channel]) {
    let n = chs.len();
    for i in 0..n {
        for j in 0..n {
            if i == j || chs[i].rejected.is_some() || chs[j].rejected.is_some() {
                continue;
            }
            let dup = chs[i].subframes.iter().any(|a| {
                (1..=3).contains(&a.sf.id)
                    && a.sf.all_ok()
                    && chs[j]
                        .subframes
                        .iter()
                        .any(|b| b.sf.tow_count == a.sf.tow_count && b.sf.all_ok() && b.sf.data == a.sf.data)
            });
            if dup && chs[j].acq.metric < chs[i].acq.metric {
                let strong = chs[i].acq.prn;
                let c = &mut chs[j];
                c.rejected = Some(format!("same navigation data as PRN {strong} (cross-correlation)"));
                c.eph = None;
                c.time_anchor = None;
            }
        }
    }
}

impl ReceiverConfig {
    fn assist_ephemeris_for(&self, prn: u8, t: Option<f64>) -> Option<Ephemeris> {
        let t = t?;
        self.assist_ephemeris
            .iter()
            .filter(|e| e.prn == prn)
            .min_by(|a, b| {
                let da = crate::consts::wrap_week(a.toe - t).abs();
                let db = crate::consts::wrap_week(b.toe - t).abs();
                da.partial_cmp(&db).unwrap()
            })
            .filter(|e| crate::consts::wrap_week(e.toe - t).abs() < 4.0 * 3600.0)
            .cloned()
    }
}

/// Run the whole chain on a recording.
pub fn run(sig: &Signal, cfg: &ReceiverConfig) -> RunResult {
    let mut times = StageTimes::default();
    let t = Instant::now();
    let mut acq = acquire(sig, &cfg.prns, &cfg.acq);
    acq.sort_by(|a, b| b.metric.partial_cmp(&a.metric).unwrap());
    times.acquisition = t.elapsed().as_secs_f64();

    let detected: Vec<AcqResult> = acq
        .iter()
        .filter(|a| a.detected)
        .take(cfg.max_channels)
        .cloned()
        .collect();
    let starts: Vec<TrackStart> = detected
        .iter()
        .map(|a| TrackStart {
            prn: a.prn,
            sample: cfg.acq.start_sample + a.code_start,
            doppler: a.doppler,
        })
        .collect();
    let t = Instant::now();
    let tracks = track_all(sig, &starts, &cfg.track, cfg.threads);
    times.tracking = t.elapsed().as_secs_f64();

    let t = Instant::now();
    let mut channels: Vec<Channel> = detected
        .into_iter()
        .zip(tracks)
        .map(|(a, tr)| decode_channel(a, tr, cfg))
        .collect();
    reject_duplicates(&mut channels);
    times.decoding = t.elapsed().as_secs_f64();

    let t = Instant::now();
    let iono_sig = channels.iter().find_map(|c| c.page18.map(|p| p.iono));
    let iono = iono_sig.or(cfg.assist_iono);
    let dt_ls = channels.iter().find_map(|c| c.page18.map(|p| p.dt_ls));
    let week = channels
        .iter()
        .find_map(|c| c.eph.as_ref().filter(|_| c.eph_from_signal).map(|e| e.week));
    let usable: Vec<&Channel> = channels
        .iter()
        .filter(|c| c.eph.is_some() && c.time_anchor.is_some())
        .collect();
    let fs = sig.fe.fs;
    let mut fixes = Vec::new();
    let mut fix_samples = Vec::new();
    let mut t0_gps = None;
    if usable.len() >= 4 {
        let lookup = |p: u8| usable.iter().find(|c| c.acq.prn == p).and_then(|c| c.eph.clone());
        let step = fs * cfg.fix_interval_ms as f64 * 1e-3;
        // first instant where at least 4 channels are timed
        let lo = usable
            .iter()
            .filter_map(|c| c.first_lock.map(|k| c.track.epochs[k].sample))
            .fold(0.0f64, f64::max);
        let hi = usable
            .iter()
            .map(|c| c.track.epochs.last().map(|e| e.sample).unwrap_or(0.0))
            .fold(f64::INFINITY, f64::min);
        let obs_at = |n: f64| -> Vec<Obs> {
            usable
                .iter()
                .filter_map(|c| {
                    c.t_sv_at(n).map(|t_sv| Obs {
                        prn: c.acq.prn,
                        t_sv,
                        cn0: c.cn0_at(n),
                    })
                })
                .collect()
        };
        let mut n = (lo / step).ceil() * step;
        // receiver clock: start 70 ms after the latest transmit time, then
        // steer once so the clock bias is near zero
        let mut clock: Option<(f64, f64)> = None; // (sample, receiver time)
        let mut x = [0.0f64; 4];
        while n < hi {
            let obs = obs_at(n);
            if obs.len() >= 4 {
                let (n0, t0) = *clock.get_or_insert_with(|| {
                    let tmax = obs.iter().map(|o| o.t_sv).fold(f64::MIN, f64::max);
                    (n, tmax + 0.070)
                });
                let t_rcv = t0 + (n - n0) / fs;
                if let Some(mut f) = solve(&obs, &lookup, iono.as_ref(), t_rcv, x, &cfg.pvt) {
                    if fixes.is_empty() {
                        // steer the receiver clock and redo this epoch
                        let t0s = t0 - f.clock_bias / C;
                        clock = Some((n0, t0s));
                        t0_gps = Some(t0s - n0 / fs);
                        let t_rcv = t0s + (n - n0) / fs;
                        if let Some(f2) = solve(&obs, &lookup, iono.as_ref(), t_rcv, [0.0; 4], &cfg.pvt) {
                            f = f2;
                        }
                    }
                    let dops: Vec<(u8, f64)> = usable
                        .iter()
                        .filter_map(|c| c.doppler_at(n).map(|d| (c.acq.prn, d)))
                        .collect();
                    f.velocity = solve_velocity(&f, &dops, &lookup, &obs);
                    x = [f.pos[0], f.pos[1], f.pos[2], f.clock_bias];
                    fixes.push(f);
                    fix_samples.push(n);
                }
            }
            n += step;
        }
    }
    times.navigation = t.elapsed().as_secs_f64();
    RunResult {
        acq,
        channels,
        fixes,
        fix_samples,
        iono,
        iono_from_signal: iono_sig.is_some(),
        dt_ls,
        week,
        times,
        t0_gps,
        signal_seconds: sig.duration(),
        fs,
    }
}
