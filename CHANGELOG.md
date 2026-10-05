# Changelog

## 0.3.0 - 2026-10-06

The SoC can use the core's new floating-point unit.

- `hw/rv32` is rv32-pipeline at `dcf1080` (0.2.0: the F and D extensions behind the core's parameter `FPU`),
  still copied unmodified; the SHA-256 list of `make check-rv32` covers the 12 new files.
- `soc`, `soc_sim` and `soc_fpga` take a parameter `FPU` (default 0, the RV32IM SoC of 0.2.0);
  `build/soc_sim_fd` is the simulated SoC with the FPU.
- The firmware is also built with hardware double (`build/fw_fd`, `-march=rv32imfd -mabi=ilp32d
  -ffp-contract=off`); its source is unchanged.
- `make soc-test` and `make soc-real` run both configurations; `tools/fpu_compare.py` prints cycles by phase
  and fails if the two fixes of a snapshot differ. `make fw-bench` measures the building blocks both ways.
- Measured on five real snapshots: 56.1 M -> 28.6 M cycles per fix (1.97x), navigation solve 21.8 M -> 1.37 M
  (15.9x), visibility prediction 7.15 M -> 0.44 M (16.2x); identical fixes; 120 of 120 accelerator jobs
  bit-exact.
- `make synth` also synthesises the SoC with the FPU: 25,513 LUTs (78.3% of the XC7S50), 18,700 flip-flops,
  46.5 BRAM36, 18 DSP48E1 (18,882 / 17,151 / 46.5 / 6 without).
- Results page, READMEs, report section 5.5 and the beginner's guide describe the comparison.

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
