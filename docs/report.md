# Snapshot GPS on a RISC-V SoC with a one-bit correlator accelerator

*Course-style final report of this repository. All figures are reproduced by the commands named in each
section; raw outputs are written to `out/` and summarised on the [results page](results.html).*

## Abstract

A GPS position normally needs about 30 s of signal, because the receiver must read the satellites' orbits
from a 50 bit/s data message. Snapshot receivers record only milliseconds and take the orbits from the
internet instead. I re-implemented the snapshot approach of SnapperGPS (Beuchert and Rogers, 2021) in Rust,
evaluated it on 197 snapshots of a public 100 s recording, and moved its computation onto a chip design: a
correlator accelerator for one-bit samples (SystemVerilog) and C firmware on my own RV32IM core, simulated
cycle by cycle. With 12 ms of one-bit samples, every snapshot gave a position within 200 m of the reference;
the median horizontal error was 13.2 m (95th percentile 36.8 m), with a prior up to 150 km off and a clock up
to 180 s off. On the simulated chip a fix takes 56 million cycles (1.1 s at an assumed 50 MHz), its
accelerator results are bit-identical to a software model, and its positions agree with the software pipeline
to under a micrometre.

## 1. Problem

A GPS satellite transmits a 1,023-chip pseudorandom code every millisecond, modulated by 50 bit/s data that
contains its orbit (the ephemeris, in subframes 1-3, repeated every 30 s). A receiver measures, for each
satellite, the time the received signal was sent; with four or more satellites and their positions it solves
for its own position and clock.

The expensive part is not the measurement but the reading: to know the satellite positions the receiver must
track the signal long enough to decode the ephemeris, at least 18 s and typically 30 s. For a wildlife tag that
wants one position an hour for a year, keeping the radio and the processor on for 30 s per fix dominates the
energy budget. A snapshot receiver records a few milliseconds, stores them, and computes the position later
(SnapperGPS: in the cloud) using ephemerides downloaded from the International GNSS Service. The recording
yields only each satellite's code phase, the transmit time *modulo 1 ms*, which is what makes the navigation
problem different.

The goals were: (1) a snapshot pipeline evaluated against ground truth as a function of snapshot length,
quantisation, number of satellites and prior error; (2) the same pipeline on hardware I designed, verified
against the software.

## 2. Data and ground truth

* Signal: GNSS-SDR sample recording, CTTC rooftop (Castelldefels, Spain), 2013-04-04 06:23 GPS time, 100 s of
  complex 16-bit samples at 4 MS/s, zero IF. Seven satellites are usable (PRN 1, 11, 13, 17, 20, 23, 32).
* Orbits: IGS broadcast ephemeris file `brdc0940.13n` of that day (downloaded with a SHA-256 check).
* Reference position: the mean of 993 fixes of the conventional receiver in this repository, which tracks all
  100 s, decodes the navigation message (identical in every field to the IGS file for all seven satellites) and
  solves PVT: 41.274835 N, 1.987697 E, 72.4 m; single fixes scatter by 1.9 m horizontally. The GNSS-SDR track
  shipped with the recording, itself a software-receiver fix, lies 13.8 m away; both are reported.
* True time: the conventional receiver's clock solution gives the GPS time of every sample (a straight line in
  sample index fits it to 0.86 microseconds RMS).

## 3. Method

### 3.1 Capture and quantisation

A snapshot of N = 4,000 K samples (K milliseconds) is cut from the recording. In the one-bit mode only the signs
of I and Q are kept (2 bits per complex sample; 12 ms is 12 kB), as a comparator-based front end would deliver
them.

### 3.2 Acquisition

For each satellite above 5 degrees at the prior position and coarse time, the expected Doppler is computed
from the ephemeris (static receiver) and the front end's frequency error (measured once, +8,275 Hz, by a
±15 kHz search on one snapshot) is added. Three frequency bins, 250 Hz apart, are searched. For frequency f the
correlation power at code phase k is

```
y[n]     = x[n] exp(-j 2 pi f n / fs)
c_m[k]   = sum over n in millisecond m of  y[n] code[(n - k) mod 4000]
P[k]     = sum over m = 0..K-1 of |c_m[k]|^2
```

Coherent sums last one code period; they are added non-coherently, so a data-bit flip costs nothing. Under
noise only, each P[k] / mean(P) follows a Gamma(K, 1/K) distribution, so the detection threshold for a
false-alarm probability of 1e-3 per satellite over 3 x 4,000 cells is `Q^-1(K, 1e-3 / 12000) / K` (3.3 for
K = 12, 16.3 for K = 1). On 512 noise-only one-bit searches through the accelerator model there were 2 false
alarms where 0.5 are expected (with so few trials, 2 or more happens 9% of the time; the test allows 3).

The peak is refined assuming a triangular correlation amplitude a(x) = A (1 - |x - d| / W): with a_-1, a_0, a_+1
the square roots of the powers around the peak, `d = (a_+1 - a_-1) / (2 (a_0 - min(a_-1, a_+1)))`, exact for any
W. The code phase is assigned to the middle of the snapshot, where the code's drift against the samples
(code Doppler and the 5.3 ppm sample clock error) averages out.

### 3.3 Coarse-time navigation

Let phi_i be satellite i's transmit time modulo 1 ms at the epoch, t_c the coarse time, p0 the prior.

1. Predict each satellite's transmit time T_i(p0, t_c). Take the strongest satellite r as reference:
   `off = wrap(phi_r - T_r)`, then the whole milliseconds `N_i = round((T_i + off - phi_i) / 1 ms)` and the
   pseudoranges `rho_i = c (t_c - N_i 1 ms - phi_i)`.
2. Model `rho_i = |s_i(t_c + dt - tau_i) - p| + atm_i - c dt_sv,i + b` with five unknowns: position p, a bias b
   that absorbs the receiver clock and the reference's millisecond guess, and the coarse-time error dt. The
   Jacobian row is `[-u_i, 1, rdot_i]` where u_i is the line of sight and rdot_i the range rate: a time error
   moves each satellite by its own range rate, which makes dt observable with five or more satellites.
3. Gauss-Newton to convergence (step under 0.1 mm), repeat step 1 from the new solution until N_i stops
   changing.
4. Accept if the RMS residual is under 60 m (with more than five satellites), the height is between -500 m and
   10 km and the solution is within 400 km and 600 s of the prior. Otherwise try every subset with one, then
   two satellites removed, keep the passing subset with the smallest RMS, and finally try all satellites again
   starting from it.

The satellite geometry includes the Sagnac rotation, the satellite clock with relativistic term and T_GD, the
broadcast Klobuchar ionosphere and an elevation-only troposphere (2.47 m / (sin e + 0.0121)).

## 4. Hardware

### 4.1 Accelerator

`hw/accel/snap_corr.sv` computes exactly the P[k] of section 3.2 for one-bit samples, with the carrier
replaced by an 8-entry table of values (±2, ±1), (±1, ±2) indexed by the top three bits of a 32-bit phase
accumulator. 200 lanes each accumulate one code phase; a shift register delays the replica code by one sample
per lane; a C/A code generator writes the 4,000-sample code into a 1-bit memory at the start of each job.
Per job: `2 + 4000 + P (L - 1 + K (4000 + 1) + L + 4)` cycles with L lanes and P = ceil(4000 / L) passes;
972,302 cycles for 12 ms at 200 lanes. Registers, the result memory and the sample memory are on the CPU's
I/O bus.

### 4.2 SoC and firmware

The rv32-pipeline core (5-stage RV32IM with caches and branch prediction, my earlier project, copied unmodified)
plus the accelerator, an I/O responder and RAM. The firmware (C, clang 23, -O2) loads the samples into the
accelerator, predicts visible satellites, runs one job per satellite and bin, finds peaks, and solves section
3.3 in double precision using compiler-rt's soft-float routines and its own sin, cos, atan2 and sqrt.
Since 0.3.0 the core can also be built with its floating-point unit (rv32-pipeline 0.2.0, parameter `FPU`), and
the same firmware source compiled for hardware double; section 5.5 measures the difference.

## 5. Results

### 5.1 Error versus snapshot length and quantisation (`make sweep`)

197 snapshots per row, prior 10 km away at height 0, clock 2 s wrong. "Success" = an accepted fix within 200 m
horizontally of the reference; "wrong" = accepted but further away. Errors are horizontal, over accepted fixes.

| length | bits | success | wrong | median | 68% | 95% | median 3D | median vs GNSS-SDR | satellites found |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 ms | 16 | 99.5% | 1 | 38.3 m | 57.2 m | 123.5 m | 76.8 m | 40.0 m | 6.0 |
| 1 ms | 1 | 92.9% | 4 | 59.7 m | 78.6 m | 174.8 m | 105.6 m | 60.3 m | 5.7 |
| 2 ms | 16 | 100% | 0 | 24.7 m | 33.4 m | 72.0 m | 47.4 m | 25.9 m | 6.4 |
| 2 ms | 1 | 100% | 0 | 29.8 m | 40.9 m | 87.2 m | 54.9 m | 29.2 m | 6.2 |
| 4 ms | 16 | 100% | 0 | 19.3 m | 25.6 m | 47.6 m | 36.3 m | 23.2 m | 7.0 |
| 4 ms | 1 | 100% | 0 | 20.4 m | 27.5 m | 57.8 m | 44.7 m | 23.2 m | 6.6 |
| 12 ms | 16 | 100% | 0 | 10.1 m | 15.1 m | 30.1 m | 20.0 m | 16.9 m | 7.7 |
| 12 ms | 1 | 100% | 0 | 13.2 m | 19.5 m | 36.8 m | 26.4 m | 15.8 m | 7.2 |
| 12 ms, accelerator arithmetic | 1 | 100% | 0 | 14.6 m | 20.3 m | 37.2 m | 28.2 m | 17.1 m | 7.2 |
| 12 ms, one frequency bin | 1 | 100% | 0 | 12.9 m | 20.7 m | 39.1 m | 26.5 m | 17.6 m | 7.3 |

Longer snapshots find weaker satellites (PRN 13 at about 40 dB-Hz needs several milliseconds) and average
more noise. One-bit quantisation costs about 2 dB of signal-to-noise ratio, which shows most at 1 ms where
detections are marginal: 10 of the 197 one-bit 1 ms snapshots produced no accepted fix and 4 produced a
wrong one.

### 5.2 How coarse may the prior and the time be? (12 ms, one bit)

| prior error | 1 km | 30 | 60 | 100 | 150 | 200 | 250 | 300 km |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| success | 100% | 100% | 100% | 100% | 100% | 98.0% | 88.3% | 58.9% |

| clock error | 0 s | 10 | 30 | 60 | 120 | 180 | 240 | 300 s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| success | 100% | 100% | 100% | 100% | 100% | 100% | 86.8% | 1.5% |

Inside these limits the accuracy does not depend on the prior (median 12.9-14.9 m). The failures beyond them
are the whole-millisecond reconstruction (section 3.3, step 1) going wrong, as the half-millisecond budget
predicts; the checks reject almost all of them (one wrong fix accepted at 300 km and one at 300 s). The
solver also recovers the time: 9 ms median error from a 2 s error.

### 5.3 Number of satellites (12 ms, one bit, strongest k used)

| satellites | 5 | 6 | 7 | all found (7.2 on average) |
|---|---:|---:|---:|---:|
| median / 95% | 23.8 / 80.2 m | 14.8 / 33.1 m | 14.3 / 39.0 m | 13.2 / 36.8 m |

Five satellites leave no redundancy for the five unknowns: a fix cannot be checked by its residuals, and the
geometry is weak.

### 5.4 On the chip (`make soc-real`)

| snapshot start | 5 s | 23.5 s | 47 s | 71 s | 96.5 s |
|---|---:|---:|---:|---:|---:|
| error vs reference | 27.5 m | 38.2 m | 9.8 m | 16.7 m | 17.6 m |
| firmware vs host | 0.66 µm | 0.23 µm | 0.19 µm | 0.46 µm | 0.71 µm |
| cycles | 56.15 M | 56.15 M | 56.06 M | 56.07 M | 56.15 M |

Cycle breakdown (within 0.2% for all five): copying samples 0.04 M, visibility prediction 7.2 M, acquisition
27.1 M (accelerator 23.3 M, the CPU reading 24 x 4,000 results 3.8 M), navigation 21.8 M (70 satellite-geometry
evaluations at about 300,000 cycles each). Measured soft-float costs: add 165, multiply 223, divide 333
cycles; sin 6,850; atan2 14,700; one orbit with velocity 125,000.

Synthesis (Yosys, XC7S50): accelerator 9,554 LUTs, 13,390 flip-flops, 8 BRAM36, 2 DSP48; whole SoC with
128 KiB RAM 18,882 LUTs (58%), 17,151 flip-flops (26%), 46.5 BRAM36 (62%), 6 DSP48.

### 5.5 With the core's floating-point unit (`make soc-real`, `make fw-bench`)

Section 5.4 leaves 21.8 M cycles, 39% of a fix, in soft-float arithmetic. The follow-up project gave the core
an FPU (RV32F and RV32D; a multi-cycle unit that holds an instruction in EX for 5 cycles for an add, multiply
or fused multiply-add and 32 for a double-precision divide or square root). Here the SoC is built with it and
the firmware with `-march=rv32imfd -mabi=ilp32d -ffp-contract=off`; nothing in the firmware source changes.
Mean of the same five snapshots, in simulated cycles:

| Phase | soft-float, RV32IM | hardware double, RV32IMFD | speed-up |
|---|---:|---:|---:|
| copy samples to the accelerator | 37,052 | 37,019 | 1.00x |
| visibility prediction | 7,152,108 | 442,097 | 16.18x |
| acquisition (accelerator jobs + reading results) | 27,112,304 | 26,708,100 | 1.02x |
| ... of which the accelerator | 23,335,248 | 23,335,248 | 1.00x |
| coarse-time navigation solve | 21,812,772 | 1,369,448 | 15.93x |
| total per fix | 56,114,236 | 28,556,664 | 1.97x |
| time per fix at an assumed 50 MHz | 1.12 s | 0.57 s | |

Building blocks (`make fw-bench`, cycles per call, soft-float -> with the FPU): add 34 -> 7, multiply 89 -> 7,
divide 169 -> 34, sqrt 3,203 -> 207, sin 6,850 -> 358, atan2 14,723 -> 831, one orbit with velocity
124,855 -> 6,304, ECEF to geodetic 95,679 -> 5,235.

What the numbers say. The two floating-point phases get 16 times faster, close to what the FPU's own benchmark
measured (18.8x on double-precision kernels). The CPU's work outside the accelerator falls from 32.8 M to
5.2 M cycles. The fix as a whole only halves, which is Amdahl's law at work: the accelerator's 23.3 M cycles
were 42% of a fix and are now 82%, and reading 96,000 results one uncached load at a time (3.4 M) is now
larger than all the navigation mathematics.

Correctness. Both builds print the same fix, digit for digit, on all five snapshots (and on the synthetic one
of `make soc-test`), because without contraction into fused multiply-adds the compiler emits the same sequence
of IEEE operations, and the FPU and compiler-rt both round them correctly. The firmware's fix stays within
0.71 micrometres of the host's, and 120 of 120 accelerator jobs are bit-exact, as before. Not used: the FPU's
square-root instruction (the firmware keeps its own `f_sqrt`, 207 cycles against the instruction's 32, so that
the two builds stay identical) and fused multiply-add.

Cost (Yosys, XC7S50): the SoC with the FPU is 25,513 LUTs (78.3%), 18,700 flip-flops (28.7%), 46.5 BRAM36 and
18 DSP48: 6,676 LUTs, 1,549 flip-flops and 12 DSP48 more. It still fits, with a fifth of the LUTs left. The
core's logic-only longest path is 8.0 ns with the FPU and 7.8 ns without (the integer multiplier in both
cases), so the assumed 50 MHz is neither more nor less justified than before: nothing here is placed, routed or
timed.

## 6. Verification

* Accelerator: 7 jobs (1 to 14 ms; PRN 1, 2, 7, 13, 20, 32; frequencies from -1.23 MHz to +2.0 MHz) compared
  word by word with the Rust model at 200 and 128 lanes; the model itself is checked against a direct
  time-domain sum. Cycle counts are checked against the formula. On the chip, every job of five real
  snapshots matches the model's peak, sum and hash of all powers.
* Navigation: exact code phases generated from the model recover position to under 1 mm and time to under
  1 microsecond for 25 seeded priors up to 150 km and clocks up to 60 s; the light-time model agrees with the
  independent signal generator to 1 mm; a wrong code phase is removed by the subset search.
* End to end: synthetic one-bit snapshots with exact truth (8 satellites, 45 dB-Hz) give fixes within 25 m
  with both correlators; real snapshots are tested against the reference (`tests/real_snapshot.rs`).
* Mutation check: 50 deliberate one-line bugs across the Rust code, the RTL and the firmware
  ([mutants.md](mutants.md)).

## 7. Discussion

The snapshot results reproduce the shape of SnapperGPS's findings on a much smaller data set: one bit at
about 4 MS/s and 12 ms is enough for a reliable fix with a median error of about 10-15 m. They should not be
compared directly: this is one static antenna with seven satellites and no motion, while SnapperGPS's data set
contains thousands of snapshots from moving receivers, and their accuracy comes partly from refinement steps
(maximum-likelihood estimation, direct position estimation) not implemented here.

On the chip, correlation and navigation cost about the same number of cycles. The accelerator does 4.6 billion
one-bit complex multiply-adds in 23 M cycles; the rest of the time is spent where a small CPU is weakest,
double precision without an FPU. SnapperGPS avoids this by computing in the cloud. A device that must compute
locally would gain most from an FPU, or from a smarter navigation schedule (a satellite's geometry barely
changes between Gauss-Newton iterations and could be reused).

## 8. Conclusion

From 12 ms of one-bit samples, a broadcast ephemeris file, a prior within 150 km and a clock within 3 minutes,
every one of 197 snapshots produced a position, with a 13 m median error. The same computation runs on a
simulated RISC-V SoC with a dedicated correlator, bit-exact with the software model, in 56 million cycles.

## References

1. J. Beuchert, A. Rogers. SnapperGPS: Algorithms for Energy-Efficient Low-Cost Location Estimation Using GNSS
   Signal Snapshots. ACM SenSys 2021.
2. J. Beuchert, A. Matthes, A. Rogers. SnapperGPS: Open Hardware for Energy-Efficient, Low-Cost Wildlife Location
   Tracking with Snapshot GNSS. arXiv 2207.06310, 2023.
3. F. van Diggelen. A-GPS: Assisted GPS, GNSS, and SBAS. Artech House, 2009 (chapter 4, coarse-time navigation).
4. IS-GPS-200, Navstar GPS Space Segment / Navigation User Interfaces.
5. K. Borre, D. Akos, N. Bertelsen, P. Rinder, S. H. Jensen. A Software-Defined GPS and Galileo Receiver.
   Birkhäuser, 2007.
6. C. Fernández-Prades et al. GNSS-SDR: an open-source tool for researchers and developers. ION GNSS 2011.
