# Design

The repository holds three things that check each other:

1. **the snapshot receiver** (`src/snapshot/`, Rust): 1-14 ms of samples in, a position out, with no tracking
   and no navigation-message decoding;
2. **the chip** (`hw/`, `fw/`): the same pipeline split between a correlator accelerator in SystemVerilog and
   C firmware on the rv32-pipeline RV32IM core, simulated with Verilator;
3. **the reference receiver** (`src/*.rs`, Rust): a conventional tracking receiver that listens to the whole
   recording and provides the reference position and the true time of every sample.

The maths of each stage is in [report.md](report.md); this document is about structure, the problems that took
thought, and the alternatives that were rejected.

## Part 1: the snapshot receiver

### Data flow

| step | file | input -> output |
|---|---|---|
| capture | `capture.rs` | recording, start, length -> samples (16-bit with the mean removed, or the signs of I and Q) |
| visibility | `acquire.rs: candidates` | ephemerides, coarse time, prior -> PRNs above 5 degrees with predicted Doppler |
| correlation | `corr.rs` | samples, PRN, frequency -> 4,000 non-coherent powers (float FFT, or the accelerator's integer model) |
| detection | `acquire.rs: acquire_prn` | 3 frequency bins of powers -> peak, peak/mean, CFAR decision, sub-sample code phase |
| observation | `acquire.rs: to_obs` | code phase -> satellite time modulo 1 ms at the snapshot's middle |
| navigation | `ctn.rs` | observations, ephemerides, coarse time, prior -> position, bias, time correction, checks |
| experiment | `experiment.rs` | 197 snapshots x 31 settings -> `out/snap/runs.csv`, `summary.json` |

`process()` in `src/snapshot/mod.rs` strings the steps together; the same function, with the accelerator model
as correlator, produces what the firmware must print (`soc.rs`).

### Problems that took thought

**The measurement epoch.** Over 12 ms the code drifts against the samples (code Doppler up to 3 chips/s, and
this front end's sample clock runs 5.3 ppm slow), by up to 0.2 samples, 15 m. The non-coherent sum is a peak
averaged over the snapshot, so the code phase is assigned to the *middle* of the snapshot, where that bias
vanishes to first order (`epoch_offset`).

**Whole milliseconds.** A code phase fixes the satellite's clock only modulo 1 ms (300 km of range). The
reconstruction predicts each satellite's transmit time from the prior and the coarse time and picks the whole
milliseconds that agree with the prediction *relative to the strongest satellite*. The error budget of that
step is half a millisecond of relative range: a prior error moves relative ranges by up to about twice itself
(satellites on opposite horizons) and a time error by the difference of range rates (up to ~1.6 km/s) times the
error, which is why the measured limits are about 200 km and 3 minutes. Two additions made it robust inside
those limits: the reconstruction is repeated from each new solution until the whole milliseconds stop changing,
and when one satellite had to be dropped, all satellites are tried again from the subset's solution (LS-SAC's
last step). Before the second addition, seeded trials with exact observations at 128 km / 34 s and at
94 km / 59 s needed a satellite dropped; after it, all 25 trials with priors up to 150 km and clocks up to
60 s off recover the position to under 1 mm.

**Precision of times.** Times of week are about 4e5 s, where one f64 step is 58 ps (1.7 cm of light travel).
Pseudoranges are therefore formed from small terms: the coarse time split into whole milliseconds plus a
fraction, so the fraction's rounding is common to all satellites and goes into the bias. Found by the
exact-observation test, which first came out at 9.5 mm instead of zero.

**One orbit evaluation per satellite.** The light time needs the satellite position at a transmit time that
depends on the range. Evaluating the orbit three times (light time) plus twice more (a velocity by central
difference) made each satellite geometry cost about 500,000 cycles on the soft-float core. The geometry now
evaluates the orbit and its analytic velocity once, 75 ms before reception, and moves the satellite linearly
along that velocity for the light-time iterations (the flight time is within 10 ms of 75 ms; the neglected
acceleration term is below 0.1 mm). A test compares the result with the signal generator, which solves the
light time independently in an inertial frame with exact orbit evaluations: they agree to under 1 mm.

**Frequency error of the front end.** All satellites in this recording appear 8.3 kHz high: the front end's
oscillator is 5.3 ppm slow (the full receiver measures -5.28 ppm from the clock drift). SnapperGPS calibrates
such an offset per device; `calibrate()` does it once with a ±15 kHz search on one snapshot and the median of
measured minus predicted Doppler. After that, three bins of 250 Hz around each prediction are enough (one bin
gives the same results on this recording).

### Trade-offs rejected

* **Coherent integration over 12 ms.** More gain on paper, but a navigation-bit flip inside the snapshot cancels
  it, and the frequency must be known to ~40 Hz instead of ~250 Hz (twelve times as many bins).
* **Doppler as measurements.** SnapperGPS can use Doppler to bootstrap a position without a prior. Here a prior
  is assumed (a city, a cell tower, the last fix), which is the usual snapshot setting.
* **Maximum-likelihood or direct position estimation.** SnapperGPS's best accuracy comes from these; they need
  many more correlations per fix (a grid of position hypotheses). Left out to keep the chip's work bounded.

## Part 2: the chip

### Division of labour

| work | where | why |
|---|---|---|
| carrier wipe-off, code generation, correlation, squaring, summing | accelerator | 4.6 billion complex one-bit multiply-adds per snapshot (4,000 phases x 48,000 samples x 24 jobs); hopeless on a 50 MHz scalar core |
| peak search, CFAR test, interpolation | firmware | 4,000 comparisons per job, data-dependent; cheap on the CPU |
| satellite prediction, coarse-time navigation, checks | firmware | branches, iterations, subsets: software's job; needs double precision |
| sample capture | (not modelled) | the firmware copies the samples into the accelerator; a real chip would let the front end write them |

### The accelerator

**Lanes, not FFTs.** An FFT correlator needs multipliers and a 4,000-point memory per stage; with one-bit samples
the time-domain product is a sign flip, so a lane is a 16-bit adder with a sign multiplexer. 200 lanes
cover 200 code phases per pass over the samples; 20 passes cover the 4,000 phases of a period. The replica
code goes through a 200-bit shift register, so lane j sees the code delayed by j samples and no lane needs its
own code generator.

**Carrier table.** The NCO's top three phase bits select one of eight complex values (±2, ±1), (±1, ±2): all of
magnitude sqrt(5), each within 4.1 degrees of its sector's centre. Wiped-off samples are then odd integers in
-3..3 (3 bits). The phase quantisation costs about 0.2 dB; the sweep shows 14.6 m instead of 13.2 m median for
the float correlator on the same one-bit samples.

**Width of everything.** A lane accumulates at most 3 x 4,000 per millisecond (16 bits signed). A power is at
most 2 x 12,000^2, and 14 of them fit in 32 bits, so the result memory cannot overflow for jobs up to 14 ms
(`MAX_CHUNKS`; a test checks the bound at 4.092 MS/s).

**Area.** The first version dumped the lanes through a 3,200-bit shadow shift chain (a 2:1 multiplexer per bit)
and cleared each accumulator with a multiplexer in its adder path: 19,700 LUTs. Two changes halved it:
(1) one idle "gap" cycle after each millisecond, in which every lane copies its sums to a shadow register
with a clock enable and clears its accumulator with the flip-flop's synchronous reset (both free in a 7-series
slice), costing 12 cycles per pass; (2) the dump unit reads the shadows through a 200:1 multiplexer instead
of shifting them. Now 9,554 LUTs, 13,390 flip-flops (12,800 of them are the lanes).

**Cycle budget.** Per job: 2 cycles of start, 4,000 to write the code memory, and per pass 199 priming cycles,
one cycle per sample plus one gap per millisecond, 200 dump cycles and 4 pipeline cycles:
`2 + 4000 + 20 x (199 + 12 x 4001 + 204) = 972,302` for 12 ms (one cycle less when the lane count does not
divide 4,000). The testbench checks it exactly for every job at 200 and 128 lanes. Throughput is one sample per
cycle per lane; doubling the lanes halves the passes.

**Bus interface.** The core's uncached accesses are whole 16-byte line transactions, and for loads the word
select stays inside the D-cache. Each accelerator word therefore sits on its own line (word i at
`0x2000_0000 + 16 i`) and reads return the word in all four lanes. This wastes address space, not hardware.

### The SoC and the firmware

The core is copied unmodified (`hw/rv32/SOURCE.md` lists the commit and SHA-256 of every file). `soc.sv` adds
an I/O responder that acknowledges in one cycle; the RAM is rv32-pipeline's memory model in simulation and
128 KiB of block RAM in the synthesis top. The firmware is linked for 128 KiB (program below 64 KiB, data blob
at 0x8001_0000, samples at 0x8001_4000, stack at the top).

**Soft-float.** Three choices were considered. *Fixed point*: a satellite 26,000 km away placed to 1 mm needs
about 45 bits, and Kepler's equation, the rotations and the least squares each have a different scale, so every
variable would need its own Q format and overflow proof. *Single precision*: 24-bit mantissas place a
satellite to about 2 m before any arithmetic. *Double precision in software*: compiler-rt's builtins are the
code clang itself expects for targets without an FPU, IEEE-correct, and need no changes to the algorithms. The
cost was measured on the simulated core (`make fw-bench`): add 34, multiply 89, divide 169 cycles (warm caches). The
builtins are fetched from llvm-project at the commit of LLVM 23.1.2 (a sparse checkout of
`compiler-rt/lib/builtins`, about 4 s) and compiled for rv32im; only the 16 source files the firmware needs are
built (the 64-bit integer divisions come from rv32-pipeline's runtime).

**Library functions** (`fmath.c`): sin and cos by a three-part Cody-Waite reduction and Taylor kernels to
degree 19-20; atan by two angle halvings to |x| < 0.2 and a series; sqrt by four Newton steps from an
exponent-halving guess. `make fw-test` compiles the file for the host with FMA contraction off (so every
operation rounds exactly as the soft-float builtins do) and compares with the C library on 2 million
arguments: at most 2.2e-16 absolute for sin and cos, 6.6e-16 relative for atan2, 1 ulp for sqrt.

**Host and firmware agree because they are the same algorithm.** `fw/gnss.c` ports `ctn.rs`, `ephem.rs`
(`position_velocity`), `coords.rs` and `atmos.rs` function by function, with the same iteration counts and the
same order of decisions (reference satellite, subset order, stable sort by detection strength). The only
differences are in the last bits of sin, atan2 and sqrt, which move the fix by less than a micrometre.

**What the firmware prints.** One line per accelerator job (PRN, bin, NCO word, peak index, peak, sum, an FNV-1a
hash of all 4,000 powers, cycles), one per detection, the fix, and a cycle breakdown. `snapshot-gps soc-check`
parses that and compares it with `expect.txt`, written by `soc-prep` from the host pipeline running the
accelerator's bit-exact model. A job matches only if all seven numbers are identical.

### Trade-offs rejected (chip)

* **More lanes.** 400 lanes would halve the accelerator time but roughly double its area (each lane is 64
  flip-flops and about 40 LUTs); with the navigation already taking as many cycles as the correlation, the
  CPU is the next bottleneck.
* **A peak finder in hardware.** It would save the 3.8 M cycles the CPU spends reading results; kept out so that
  the firmware sees every power and the bit-exact check covers the whole result memory.
* **A floating-point unit** was rejected for 0.2.0: the obvious fix for the 21.8 M navigation cycles, but it
  would have meant modifying the owner's core, which this project reuses unmodified. It was then built where
  it belongs, in rv32-pipeline (0.2.0, behind the core's parameter `FPU`), and 0.3.0 here copies that core
  again, still unmodified, and builds the SoC and the firmware both ways (`soc` / `soc_sim` parameter `FPU`;
  firmware objects in `build/fw` and `build/fw_fd`). The soft-float RV32IM configuration stays the default and
  stays tested, because it is the smaller chip (18,882 against 25,513 LUTs) and the reference the hardware
  double results are compared with: `make soc-test` and `make soc-real` run both and `tools/fpu_compare.py`
  fails if the two fixes of a snapshot differ. The firmware is compiled with `-ffp-contract=off` and keeps its
  own `f_sqrt` for exactly that reason; using FSQRT.D and fused multiply-add would save a little more and give
  up the digit-for-digit comparison.

## Part 3: the reference receiver

![architecture](architecture.svg)

### Shape of the program

The receiver is a batch pipeline over a recording, not a streaming real-time receiver:

1. `io.rs` memory-maps the file. Every tracking channel reads its own 1 ms blocks at its own pace, so channels
   can run on separate threads without a shared sample buffer.
2. `acq.rs` searches all 32 PRNs on the first 10 ms (per-PRN work is spread over 4 threads).
3. `track.rs` runs one channel per detected satellite from the hand-over point to the end of the file and
   records every 1 ms code period (`Epoch`: the fractional sample index where the period started, the six
   correlator outputs, discriminators, NCO frequencies, C/N0, lock flags).
4. `navmsg.rs` works on the recorded prompt values afterwards: bit synchronisation, frame synchronisation,
   parity and decoding.
5. `receiver.rs` turns the records into pseudoranges at common sample instants every 100 ms and calls
   `pvt.rs` for each epoch.

Doing navigation-message processing after tracking (instead of inside the loop) keeps the tracking loop free of
state machines and lets every later stage be a pure function of the recorded epochs, which is what makes the
stages unit-testable on their own. The cost is memory (about 40 bytes per channel per millisecond: 4 MB per
channel for the 100 s recording), which is irrelevant at this scale.

### Language and dependencies

Rust (stable, edition 2021). The work is a tight numeric inner loop (per sample: one table lookup for the
carrier, three code lookups, six multiply-adds) that must run many times faster than real time, plus a lot of
bit-level work on navigation words; Rust gives C-like speed for the first and checked integer handling for the
second, without a garbage collector or an interpreter in the loop. Python was rejected for the core (an inner
loop per sample in Python would be about 100x slower than real time); it is used only for figures.

Dependencies are deliberately two: `rustfft` (the FFT in acquisition) and `memmap2` (file mapping). All GPS
signal processing, the navigation-message codec, orbit and clock models, coordinate frames, atmosphere models,
least squares and the 4x4 linear algebra are written here. There is no serde: a 150-line JSON writer is enough.

### Hard problems and how they were solved

#### Time keeping to a fraction of a nanosecond

A pseudorange is the difference between the receive time and the transmit time read from the signal; 1 ns is
30 cm. The transmit time of a sample is assembled from three exact pieces:

* the TOW in the hand-over word of a decoded subframe (the GPS time of the next subframe start, in 6 s units),
* the count of whole C/A code periods (exactly 1 ms of satellite time each) since that subframe started,
* the fraction of the current code period, from the tracked code phase.

Tracking therefore records, for every code period, the *fractional* sample index at which it began
(`pos - rem_code / code_step`). The transmit time at any sample is then a linear interpolation between two such
records (`Channel::t_sv_at`). All channels are sampled at the same instants (every 100 ms of samples), so the
receiver clock is a single unknown per epoch.

All times are `f64` seconds of week; at 3.7e5 s one unit in the last place is 58 ps (1.7 cm). The unit test that
recovers a position from perfect pseudoranges is limited by exactly this (2.6 cm), which is documented in the
test. Splitting times into integer milliseconds plus a fraction would remove that floor; it is not worth the
complexity next to metres of real-world error.

#### Pull-in after acquisition

Acquisition leaves up to half a bin (125 Hz) of frequency error. A 15 Hz Costas PLL cannot pull that in, and a
wide FLL at 1 ms integration is too noisy at 35 dB-Hz (the first version lost 14% of the time at 35 dB-Hz and
never locked at 33). The fix is a three-step hand-over:

1. 200 ms open loop: the carrier NCO is held at the acquisition frequency while the DLL already runs. The prompt
   values are squared (removing the +-1 data bits) and a DFT of the squared sequence finds the line at twice
   the frequency error (`refine_frequency`). This leaves a few Hz.
2. 300 ms of FLL alone (5 Hz) removes the rest.
3. The second-order PLL (15 Hz) closes, assisted by a 0.5 Hz FLL.

With this the synthetic sweep locks at 33 dB-Hz. The remaining threshold matches the textbook rule that a
Costas loop needs 3-sigma phase jitter below 15 degrees (reached near 31-32 dB-Hz for 15 Hz and 1 ms).

#### Detection threshold that holds on real data

The first detector normalised the search grid by its global mean. On the CTTC recording it declared 24 of 32
PRNs present. Two causes were found:

* an ADC start-up transient in samples 9-16 (amplitudes of 50 sigma), which leaks into every cell. A pulse
  blanker (zero samples above 8 robust sigmas, estimated from the median absolute value) removes it at no cost
  on clean data;
* a noise floor that is not flat across Doppler (front-end filtering and interference). Normalising each
  Doppler bin by its own mean (cell-averaging CFAR along code phase) fixes that.

After both, 9 detections remain: the 7 real satellites and 2 just above threshold, which fail to reach carrier
lock and are dropped by the lock detector in about a second. On noise-only synthetic data the measured
false-alarm rate is below the design value, as the theory (correlated cells make the union bound conservative)
predicts.

#### Cross-correlation of strong satellites

C/A codes are only about 24 dB apart, so a 50 dB-Hz satellite produces side lobes in other PRNs' grids at
Doppler offsets of whole kHz. The synthetic test found one. Two defences:

* acquisition flags a detection that is 10 dB weaker than another and offset from it by n x 1 kHz
  (`flag_cross_correlation`); it is still tracked, because dropping it would sometimes drop a real weak
  satellite;
* a channel that is really tracking another satellite's side lobe demodulates that satellite's data. Subframes
  1-3 are unique per satellite, so two channels with an identical subframe at the same TOW are the same signal;
  the weaker one is rejected (`reject_duplicates`).

#### Making tests that can fail

The generator and the receiver share some code (the orbit model, the clock model, the message encoder). A bug
in shared code would cancel out in an end-to-end test. Each shared piece therefore has a check against data
this code did not produce:

| shared code | independent check |
|---|---|
| C/A code generator | IS-GPS-200 octal table of the first ten chips, all 32 PRNs |
| parity and message decoder | real words received from PRN 1 must pass parity and decode to the IGS broadcast record bit for bit |
| orbit model | broadcast orbits vs IGS final orbits for 7 satellites over 90 minutes |
| Earth rotation | the generator solves light time in an inertial frame; the receiver uses ECEF plus a Sagnac rotation |
| geodetic conversion | the IOGP Guidance Note 7-2 worked example |

Rows 1-18 of [mutants.md](mutants.md) are these receiver's mutants. One early mutant (mean anomaly decoded as unsigned) survived and turned out to be
*equivalent*: an angle decoded as unsigned differs by exactly 2 pi, which the orbit equations do not see. It was
replaced by a non-equivalent signedness bug (T_GD).

### Trade-offs rejected (reference receiver)

* **Streaming architecture.** A real receiver processes samples as they arrive. For a file-based study tool the
  batch design is simpler to test, and nothing in the signal processing depends on the choice.
* **Carrier-smoothed pseudoranges and longer integration after bit sync.** Both would reduce noise (1 m single-fix
  noise is dominated by the 1 ms DLL); left as future work so the core stays a textbook single-point receiver.
* **Weighted least squares / RAIM.** With 7 satellites and no outliers in the data an unweighted solution is
  easier to explain; the residuals are reported per satellite so a reader can see that no satellite is wrong.
* **Floating-point equality in tests.** Results are compared with tolerances everywhere (`libm` differs between
  macOS and Linux), and the noise generator only uses `ln` and `sqrt`.
