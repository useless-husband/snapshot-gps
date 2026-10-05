# Changelog

## 0.2.0 - 2026-10-05

The project becomes a snapshot receiver on a chip (renamed from soft-gps to snapshot-gps; crate `snapgps`,
binary `snapshot-gps`). The tracking receiver of 0.1.0 stays as the reference.

Snapshot receiver (`src/snapshot/`):

- Snapshots of 1-14 ms cut from a recording, at full resolution or re-quantised to the signs of I and Q.
- Visibility and Doppler prediction from broadcast ephemerides, a coarse position and a coarse time; per-device
  front-end frequency calibration (`snapshot-gps calibrate`).
- Acquisition with non-coherent millisecond integration over a few frequency bins, CFAR test on peak/mean,
  triangular sub-sample interpolation; float FFT correlator and a bit-exact model of the accelerator.
- Coarse-time navigation: whole-millisecond reconstruction relative to the strongest satellite, five unknowns
  (position, bias, coarse-time error), repeated reconstruction, subset search for outliers with re-inclusion.
- The experiment (`snapshot-gps sweep`, `make sweep`): 197 snapshots x 31 settings of length, quantisation,
  prior error, clock error, satellites and frequency bins, against the reference receiver.

Chip (`hw/`, `fw/`):

- Correlator accelerator in SystemVerilog: 200 lanes, carrier NCO with an 8-phase table, C/A code generator,
  shadow registers and a shared squarer, MMIO registers, sample and result memories; exact cycle formula.
- SoC with the rv32-pipeline core (copied unmodified, provenance and checksums in `hw/rv32/SOURCE.md`), I/O
  responder, simulation and synthesis tops; Verilator harnesses.
- Firmware in C: accelerator driver, peak search, satellite prediction and coarse-time navigation in double
  precision with compiler-rt's soft-float builtins (fetched at a pinned LLVM commit) and its own sin, cos,
  atan2 and sqrt.
- Host/firmware bridge (`soc-prep`, `soc-check`): every accelerator job and the fix compared with the host.
- Yosys synthesis for the Spartan-7 XC7S50 (`make synth`), mutation check across Rust, RTL and firmware.

Documentation: README in English and Chinese, design notes, course-style report, beginner's guide, static
results page, double-click launcher.

## 0.1.0 - 2026-10-05

First complete version (as soft-gps): a conventional GPS L1 C/A software receiver.

- Sample input: i8/i16/u8 interleaved IQ and i8/i16 real samples, any sample rate and IF, memory-mapped.
- C/A code generator (G1/G2 LFSRs) checked against the IS-GPS-200 octal table for all 32 PRNs.
- Acquisition: FFT parallel code-phase search over Doppler bins, coherent + non-coherent integration,
  per-bin CFAR threshold from the Gamma distribution, pulse blanking, cross-correlation flagging.
- Tracking: early/prompt/late DLL, Costas PLL with FLL assist, open-loop frequency refinement at hand-over,
  M2M4 C/N0, phase-lock detector.
- Navigation message: bit and frame sync, IS-GPS-200 parity, subframes 1-3 and subframe 4 page 18.
- Navigation: pseudoranges, satellite orbit and clock (relativistic, T_GD), Sagnac, Klobuchar,
  Saastamoinen, iterative least squares, DOP, Doppler velocity and clock drift.
- Synthetic signal generator with exact truth; RINEX 2 / SP3 readers for independent checks.
