# snapshot-gps

A GPS position from **12 milliseconds** of raw satellite signal, computed by my own RISC-V CPU plus my own
correlator accelerator (in cycle-accurate simulation), and checked against a full software receiver that
listens to the same recording for 100 seconds.

A conventional GPS receiver, including my [skyfix](https://github.com/useless-husband/skyfix) and the
reference receiver in this repository, has to *read* each satellite's orbit (the ephemeris) out of the 50 bit/s
navigation message: at least 18 s of uninterrupted signal, typically about 30 s. A *snapshot* receiver records
a few milliseconds, which is enough to measure where each satellite's code is but not to read anything, and
takes the orbits, a time accurate to a few seconds and a position accurate to ~100 km from elsewhere (here: the
IGS broadcast-ephemeris archive). The radio is on 2,500 times shorter. The price is a harder solver
(*coarse-time navigation*) and a search that must work on very little signal.

This is a **learning reimplementation of published snapshot-GNSS ideas**, principally SnapperGPS (Beuchert and
Rogers, Oxford, 2021-2023), with one addition of my own: the acquisition runs on a hardware accelerator
designed for one-bit samples, driven by firmware on [rv32-pipeline](https://github.com/useless-husband/rv32-pipeline),
the RV32IM core I wrote earlier. It is receive-only and file-based: nothing here transmits.

[Results page](docs/results.html) · [Course-style report](docs/report.md) · [Design](docs/DESIGN.md) ·
[Synthesis report](hw/synth/report.md) · [Mutation check](docs/mutants.md) · [中文說明](README.zh-TW.md) ·
[導讀（給初學者）](docs/導讀.zh-TW.md)

## Results

All numbers come from the public GNSS-SDR sample recording (CTTC rooftop near Barcelona, 2013-04-04, 100 s of
16-bit I/Q at 4 MS/s) with that day's IGS broadcast ephemeris file. **197 snapshots** are cut from the
recording every 0.5 s and each is solved on its own. The prior is 10 km from the antenna at height 0 and the
clock is 2 s wrong, unless stated. The reference is the full receiver's mean position over the 100 s
(13.8 m from the GNSS-SDR track shipped with the recording; both are listed on the results page).

| snapshot | samples | fixes within 200 m | median horizontal error | 95th percentile | wrong fixes accepted |
|---|---|---:|---:|---:|---:|
| 1 ms | 16-bit | 99.5% | 38.3 m | 123.5 m | 1 |
| 1 ms | **1-bit** | 92.9% | 59.7 m | 174.8 m | 4 |
| 2 ms | 1-bit | 100% | 29.8 m | 87.2 m | 0 |
| 4 ms | 1-bit | 100% | 20.4 m | 57.8 m | 0 |
| 12 ms | 16-bit | 100% | 10.1 m | 30.1 m | 0 |
| **12 ms** | **1-bit** | **100%** | **13.2 m** | **36.8 m** | **0** |
| 12 ms | 1-bit, accelerator's arithmetic | 100% | 14.6 m | 37.2 m | 0 |

How coarse the inputs may be (12 ms, one bit): every snapshot still solves with the prior up to **150 km**
away (98% at 200 km, 88% at 250 km, 59% at 300 km) and the clock up to **180 s** wrong (87% at 240 s, 2% at
300 s). The solver also recovers the true time, to a median of 9 ms. Five satellites give a 23.8 m median,
six 14.8 m, seven 14.3 m. SnapperGPS reports 97% reliability and an 11 m median on a harder data set (thousands of
snapshots, many outdoors in motion); these numbers are for one static rooftop antenna and are not a comparison.

**The chip.** Five real 12 ms one-bit snapshots run through the simulated SoC (core + accelerator + 128 KiB
RAM):

| | |
|---|---|
| accelerator results | 120 of 120 jobs bit-exact with the Rust model (peak, sum and a hash of all 4,000 powers) |
| firmware fix vs the host pipeline | under 1 micrometre apart, on every snapshot |
| errors vs the full receiver | 9.8, 16.7, 17.6, 27.5, 38.2 m (7 satellites each) |
| cycles per fix | 56.1 million: 23.3 M accelerator (24 jobs x 972,302), 3.8 M reading results, 21.8 M coarse-time navigation in soft-float, 7.2 M visibility prediction |
| time per fix | 1.12 s at an assumed 50 MHz (the core's logic-only critical path is 7.8 ns; nothing is timed after place and route) |
| resources (Yosys, Spartan-7 XC7S50) | accelerator 9,554 LUTs, 13,390 FFs, 8 BRAM36, 2 DSP; whole SoC 18,882 LUTs (58%), 17,151 FFs (26%), 46.5 BRAM36 (62%), 6 DSP |

**With the core's floating-point unit (0.3.0).** rv32-pipeline 0.2.0 gave the core an optional FPU (the RISC-V
F and D extensions, parameter `FPU`). The SoC can be built either way, and `make soc-real` runs every snapshot
on both: the soft-float firmware on the RV32IM SoC, and the same firmware source compiled with hardware double
(`-march=rv32imfd -mabi=ilp32d`) on the SoC whose core has the FPU. Mean of the five real snapshots:

| Phase | soft-float, RV32IM | hardware double, RV32IMFD | speed-up |
|---|---:|---:|---:|
| visibility prediction | 7,152,108 | 442,097 | 16.2x |
| acquisition (accelerator jobs + reading results) | 27,112,304 | 26,708,100 | 1.02x |
| ... of which the accelerator | 23,335,248 | 23,335,248 | 1.00x |
| coarse-time navigation solve | 21,812,772 | 1,369,448 | 15.9x |
| **total per fix** | **56,114,236** | **28,556,664** | **1.97x** |
| time per fix at an assumed 50 MHz | 1.12 s | 0.57 s | |

The CPU's own work drops from 32.8 M to 5.2 M cycles (6.3x); the fix as a whole is only twice as fast because
the accelerator's 23.3 M cycles do not change and now are 82% of it. Both builds print the same fix, digit for
digit (a*b+c is not contracted into fused multiply-adds, so the two perform the same IEEE operations), and all
120 accelerator jobs stay bit-exact. The price: the SoC grows from 18,882 to 25,513 LUTs (78% of the XC7S50;
it still fits), from 17,151 to 18,700 flip-flops and from 6 to 18 DSP48E1. The core's logic-only longest path
is 8.0 ns with the FPU against 7.8 ns without (rv32-pipeline's estimate; no place and route here either).

Benchmarks were measured on a shared Apple M5 (10 cores) while other jobs were running. The host pipeline needs
about 19 ms of one core per 12 ms snapshot.

## A run

```
$ make snap          # one 12 ms one-bit snapshot, 10 s into the recording
snapshot: 12 ms at 10.000 s, 1 bit per I/Q, float correlator
PRN  elev  pred.Doppler  searched  code phase  peak/mean  thresh  found
  1  65.2        -1221      7054     3805.69       43.2     3.3  yes
 11  43.9        -2831      5444      213.29       23.4     3.3  yes
 13  22.0         3761     12036     2044.78        4.5     3.3  yes
 17  38.9         1646      9921      147.64       23.0     3.3  yes
 20  76.4           56      8331     1037.31       23.2     3.3  yes
 23  47.6         2620     10895     1307.88       31.9     3.3  yes
 31  16.1          866      9391      978.41        3.0     3.3  -
 32  58.1        -1848      6427     3525.03       41.1     3.3  yes
fix: 41.274825 N 1.987610 E 103 m  (7 sats, RMS 4.0 m, HDOP 3.2, time correction +0.024 s, accepted)
moved 19.6 km from the prior; computed in 35 ms
error vs --truth: 7.4 m horizontal
```

The prior is Barcelona's city centre (19.6 km away) and the time is the recording's start rounded down to the
second. "searched" includes the front end's own frequency error of +8,275 Hz (`make calibrate` measures it once;
it is a property of the radio, like SnapperGPS's per-device calibration).

```
$ make soc-real      # the same kind of snapshot on the simulated chip (one of five shown)
accelerator jobs bit-exact: 24/24
detections agreeing:        8/8
fix: firmware vs host 4.633e-7 m, time 1.8e-11 s; 7 satellites, accepted
firmware position 41.274801 N 1.987504 E 104.2 m: 16.7 m horizontal from the reference
cycles: load 37052, predict 7147463, acquire 27115293, accel 23335248, solve 21771186, total 56070994, geom 70
PASS
```

## How it works

```
 recording ──► 12 ms, signs of I and Q only (12 kB)
                    │
 ephemerides ─┐     ▼
 coarse time ─┼─► which satellites are up, and their Doppler (± 1 frequency bin of 250 Hz)
 coarse place ┘     │
                    ▼   per satellite and bin: one accelerator job
              ┌───────────────────────────────────────────────┐
              │ C/A code generator ─► code memory (4,000 bits)│
              │ carrier NCO (8 phases) ─► wipe-off: y ∈ {±1,±3}│
              │ 200 lanes = 200 code phases per pass, 20 passes│
              │ per ms: I²+Q² summed over 12 ms ─► 4,000 powers│
              └───────────────────────────────────────────────┘
                    │  firmware: peak, peak/mean test, sub-sample interpolation
                    ▼
              code phases = satellite time modulo 1 ms
                    │  coarse-time navigation: rebuild the whole milliseconds
                    ▼  relative to the strongest satellite; solve x, y, z, clock and time error
              position (and the true time)
```

* **Acquisition without tracking.** Each millisecond is correlated coherently against the replica code and the
  milliseconds are added as powers, so a navigation-bit flip inside the snapshot costs nothing. A CFAR test on
  peak/mean (threshold from the Gamma distribution, false-alarm rate 1e-3 per satellite) decides; the peak is
  refined to a fraction of a sample assuming a triangular correlation shape.
* **Coarse-time navigation.** A code phase only says where the satellite's clock is *within* the current
  millisecond. With an approximate position and time, the whole milliseconds are reconstructed relative to the
  strongest satellite; five unknowns (position, a common bias that absorbs the receiver clock, and the
  coarse-time error, which is observable because every satellite moves at a different range rate) are solved by
  Gauss-Newton; the reconstruction is repeated from the new solution until it stops changing; if the residuals
  stay large, every subset with one or two satellites removed is tried, and the best subset's solution is used
  to try all satellites again (as SnapperGPS's LS-SAC does).
* **The accelerator** (`hw/accel/snap_corr.sv`) keeps 200 code phases in flight: the replica code runs through a
  200-bit shift register so lane *j* sees it delayed by *j* samples, and each lane adds ±*y* into 16-bit I and Q
  accumulators. After each millisecond a one-cycle gap copies the sums to shadow registers (and clears the
  lanes with the flip-flops' own reset); one shared squarer then reads them through a multiplexer and adds
  I²+Q² into the result memory while the lanes already work on the next millisecond. A job takes
  `2 + 4000 + 20 x (199 + 12 x 4001 + 204) = 972,302` cycles for 12 ms; the testbench checks this formula
  exactly for every job.
* **The SoC** is rv32-pipeline's core copied unmodified (`hw/rv32`, with the source commit and SHA-256 of every
  file), the accelerator, an I/O responder and RAM. In the RV32IM configuration there is no floating-point
  unit, so the firmware's `double` arithmetic comes from compiler-rt's soft-float builtins, built from source at
  a pinned LLVM commit; with the core's FPU (`FPU=1`, see above) the same source is compiled to F/D
  instructions and only the four conversions between `double` and 64-bit integers remain library calls. Double
  precision is needed: a satellite 26,000 km away must be placed to a millimetre (11 significant digits; `float`
  has 7). sin, cos, atan2 and sqrt are my own (`fw/fmath.c`, tested against the C library to 2-3 units in the
  last place).

## Verification

| command | what it checks | result |
|---|---|---|
| `make test` | 73 Rust unit and integration tests (plus `make fw-test`): C/A codes vs IS-GPS-200, correlators (FFT vs direct sum, bit-exact), CTN from exact code phases with priors up to 150 km and clocks up to 60 s off (25 seeded trials, error < 1 mm), outlier removal, light time vs the independent signal generator (< 1 mm), synthetic one-bit snapshots, CFAR false-alarm rate, the full receiver | all pass |
| `make accel-test` | the accelerator RTL against the Rust model, word for word over all 4,000 powers, 7 jobs (1-14 ms, PRN 1-32, frequencies up to ±2 MHz) at 200 and 128 lanes; cycle formula; invalid configurations; writes during a job | bit-exact, cycles exact |
| `make fw-test` | `fw/fmath.c` against the C library on 2 million random arguments (part of `make test`) | ≤ 6.6e-16 relative |
| `make soc-test` | a synthetic snapshot through the whole SoC: every accelerator job, every detection and the fix against the host | 24/24 jobs, fix 0.5 µm from the host, 6.0 m from the truth |
| `make soc-real` | five real snapshots through the SoC (needs `make data`) | all pass, see above |
| `make sweep` | the experiment above: 31 settings x 197 snapshots | out/snap |
| `make mutants` | 50 deliberate one-line bugs in the Rust code, the RTL and the firmware; the matching checks must fail for each | 50 of 50 caught ([mutants.md](docs/mutants.md)) |
| `make synth` | Yosys synthesis of the accelerator and the SoC for the XC7S50; fails if it does not fit | [report](hw/synth/report.md) |

## Limitations

* **One static antenna, one recording, one day.** 197 snapshots from 100 s share the same sky (7 satellites)
  and the same multipath; they are not independent the way SnapperGPS's data set is. Moving receivers, other
  front ends and other sample rates are untested on real data.
* **Not on silicon or an FPGA.** The SoC runs only in Verilator; the synthesis figures are Yosys cell counts
  without place and route, timing or power. The 50 MHz clock is an assumption.
* **The front-end frequency error is calibrated** once with a wide search (as SnapperGPS does); a radio whose
  oscillator drifts by more than ~250 Hz between snapshots would need more frequency bins, each one more
  accelerator job (972,302 cycles) per satellite.
* **Accuracy floor.** No maximum-likelihood or direct-position-estimation refinement (SnapperGPS's further
  steps), no height aiding, no carrier phase. Snapshot positions are several times noisier than the full
  receiver's single fixes (1.9 m per horizontal axis): HDOP is worse with the extra time unknown (3.2 against
  1.7) and 12 ms averages far less noise than tracking does.
* **The clock may be off by at most about 3 minutes**, the position by about 200 km; beyond that the whole
  milliseconds cannot be reconstructed and no search over time hypotheses is attempted.
* **Navigation in soft-float dominates the CPU time** on the RV32IM configuration (22 M cycles, 300 k per
  satellite geometry evaluation); SnapperGPS sidesteps this by solving in the cloud, and the core's FPU cuts it
  to 1.4 M. With the FPU the accelerator is 82% of a fix, so the next gain would have to come from there (fewer
  or shorter jobs), not from the CPU. The firmware does not use the FPU's square-root instruction or fused
  multiply-add: its sqrt stays the C routine of the soft-float build so that both builds give identical results.
  The CPU also reads the 4,000 results of every job one
  uncached load at a time (3.8 M cycles); a peak finder in hardware would remove that.

## Related work

* **SnapperGPS** (J. Beuchert and A. Rogers, "SnapperGPS: Algorithms for Energy-Efficient Low-Cost Location
  Estimation Using GNSS Signal Snapshots", SenSys 2021; J. Beuchert, A. Matthes, A. Rogers, "SnapperGPS: Open
  Hardware for Energy-Efficient, Low-Cost Wildlife Location Tracking with Snapshot GNSS", arXiv 2207.06310).
  The source of this project's approach: 12 ms at ~4 MS/s and one bit, non-coherent millisecond integration,
  coarse-time navigation with satellite selection, per-device frequency calibration. Their receiver only
  records; positions are computed in the cloud (Python, optionally GPU). Here the computation runs on an
  embedded CPU plus accelerator, and the algorithms are a simplified subset (no MLE/DPE refinement, no
  Galileo/BeiDou).
* **GNSS-SDR** (CTTC): a full C++ software receiver; the recording used here is its sample data, and its
  position track is one of the two references.
* **SoftGNSS** (K. Borre et al., *A Software-Defined GPS and Galileo Receiver*): the classic MATLAB tracking
  receiver that the reference receiver here follows.
* **numpy-gps**: a GPS and Galileo tracking receiver in pure NumPy.
* **skyfix** (my own): a conventional software receiver that reads the ephemeris from ~30 s of signal.
* **rv32-pipeline** (my own): the RV32IM core reused here unmodified.

To my knowledge, an open-source correlator accelerator for one-bit GPS snapshots, tested bit-exact against a
software model and driven by firmware that solves coarse-time navigation on a soft-float RV32IM core, has not
been published in this form; the individual ideas all have.

## Build and run

Requirements: Rust (stable), Python 3, `make`, `curl`; for the hardware part Verilator 5, Yosys and LLVM with
the RISC-V target (clang and ld.lld; the CI uses LLVM 23 from apt.llvm.org). Double-clicking `跑跑看.command`
on macOS walks through everything in Chinese.

```
make test          # Rust tests and the firmware maths (real-data tests say SKIPPED without the data)
make data          # 1.1 GB recording + IGS files, SHA-256 checked, never committed
make snap          # one snapshot fix;   make sweep: the whole experiment (~25 s)
make hw-test       # lint, copied-CPU checksums, accelerator RTL vs the model, synthetic snapshot on the SoC
make soc-real      # five real snapshots on the SoC, soft-float and with the FPU, and the comparison
make fw-bench      # cycle costs of floating-point building blocks, soft-float and with the FPU
make synth         # Yosys resource figures
make page          # docs/results.html from out/ (make demo runs everything)
```

The full reference receiver is still here: `snapshot-gps run` (acquisition, tracking, navigation-message decoding
and PVT; `make real`, and `make synthetic` on a generated recording with exact truth), which provides the
reference position and the true time of every sample.

## Licences and data

MIT (`LICENSE`), copyright useless-husband. `hw/rv32` is my own MIT-licensed rv32-pipeline (see
`hw/rv32/SOURCE.md`). compiler-rt (Apache-2.0 with LLVM exception), the GNSS-SDR recording and the IGS files are
downloaded at build time and never committed.
