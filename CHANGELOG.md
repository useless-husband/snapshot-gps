# Changelog

## 0.1.0 - 2026-10-05

First complete version.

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
- Results page (`make demo`), mutation check (`make mutants`), double-click launcher.
