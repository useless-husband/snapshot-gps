# Design

This document explains how the receiver is put together, the problems that took real thought, and the
alternatives that were considered and rejected. The maths of each stage is in [report.md](report.md).

![architecture](architecture.svg)

## Shape of the program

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

## Language and dependencies

Rust (stable, edition 2021). The work is a tight numeric inner loop (per sample: one table lookup for the
carrier, three code lookups, six multiply-adds) that must run many times faster than real time, plus a lot of
bit-level work on navigation words; Rust gives C-like speed for the first and checked integer handling for the
second, without a garbage collector or an interpreter in the loop. Python was rejected for the core (an inner
loop per sample in Python would be about 100x slower than real time); it is used only for figures.

Dependencies are deliberately two: `rustfft` (the FFT in acquisition) and `memmap2` (file mapping). All GPS
signal processing, the navigation-message codec, orbit and clock models, coordinate frames, atmosphere models,
least squares and the 4x4 linear algebra are written here. There is no serde: a 150-line JSON writer is enough.

## Hard problems and how they were solved

### Time keeping to a fraction of a nanosecond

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

### Pull-in after acquisition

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

### Detection threshold that holds on real data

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

### Cross-correlation of strong satellites

C/A codes are only about 24 dB apart, so a 50 dB-Hz satellite produces side lobes in other PRNs' grids at
Doppler offsets of whole kHz. The synthetic test found one. Two defences:

* acquisition flags a detection that is 10 dB weaker than another and offset from it by n x 1 kHz
  (`flag_cross_correlation`); it is still tracked, because dropping it would sometimes drop a real weak
  satellite;
* a channel that is really tracking another satellite's side lobe demodulates that satellite's data. Subframes
  1-3 are unique per satellite, so two channels with an identical subframe at the same TOW are the same signal;
  the weaker one is rejected (`reject_duplicates`).

### Making tests that can fail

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

`make mutants` applies 18 one-line bugs and checks that the suite fails for each (results in
[mutants.md](mutants.md)). One early mutant (mean anomaly decoded as unsigned) survived and turned out to be
*equivalent*: an angle decoded as unsigned differs by exactly 2 pi, which the orbit equations do not see. It was
replaced by a non-equivalent signedness bug (T_GD).

## Trade-offs rejected

* **Streaming architecture.** A real receiver processes samples as they arrive. For a file-based study tool the
  batch design is simpler to test, and nothing in the signal processing depends on the choice.
* **Carrier-smoothed pseudoranges and longer integration after bit sync.** Both would reduce noise (1 m single-fix
  noise is dominated by the 1 ms DLL); left as future work so the core stays a textbook single-point receiver.
* **Weighted least squares / RAIM.** With 7 satellites and no outliers in the data an unweighted solution is
  easier to explain; the residuals are reported per satellite so a reader can see that no satellite is wrong.
* **Floating-point equality in tests.** Results are compared with tolerances everywhere (`libm` differs between
  macOS and Linux), and the noise generator only uses `ln` and `sqrt`.
