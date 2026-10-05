#!/usr/bin/env python3
"""Soft-float against hardware-double firmware, per position fix.

    python3 tools/fpu_compare.py out/soc

Reads the check results `make soc-real` writes for each real snapshot:
real_<start>.json (soft-float firmware on the RV32IM SoC) and
real_fd_<start>.json (hardware-double firmware on the SoC with the FPU),
and prints a Markdown comparison: cycles by phase, speed-up, time at the
assumed clock, and whether the two fixes agree.  Exits non-zero if a run
is missing, reported a problem, or the two fixes of a snapshot differ.
"""

import json
import sys
from pathlib import Path

CLOCK_MHZ = 50.0   # an assumption, as everywhere in this project (nothing is timed after place and route)
PHASES = [("load", "copy samples to the accelerator"), ("predict", "predict visible satellites"),
          ("acquire", "acquisition (accelerator jobs + reading results)"), ("accel", "... of which the accelerator"),
          ("solve", "coarse-time navigation solve"), ("total", "total per fix")]


def main():
    d = Path(sys.argv[1] if len(sys.argv) > 1 else "out/soc")
    soft = {p.stem[len("real_"):]: json.loads(p.read_text()) for p in sorted(d.glob("real_*.json"))
            if not p.stem.startswith("real_fd_")}
    hard = {p.stem[len("real_fd_"):]: json.loads(p.read_text()) for p in sorted(d.glob("real_fd_*.json"))}
    if not soft or set(soft) != set(hard):
        sys.exit(f"need matching real_*.json and real_fd_*.json in {d} (run make soc-real)")
    bad = [k for k in soft if soft[k]["problems"] or hard[k]["problems"]]
    if bad:
        sys.exit(f"runs with problems: {bad}")
    n = len(soft)
    mean = lambda runs, ph: sum(r["cycles"][ph] for r in runs.values()) / n
    print(f"Mean of {n} real 12 ms snapshots (starts {', '.join(sorted(soft, key=float))} s), simulated cycles.\n")
    print("| Phase | soft-float, RV32IM | hardware double, RV32IMFD | speed-up |")
    print("|---|---:|---:|---:|")
    for ph, label in PHASES:
        a, b = mean(soft, ph), mean(hard, ph)
        print(f"| {label} | {a:,.0f} | {b:,.0f} | {a / b:.2f}x |")
    a, b = mean(soft, "total"), mean(hard, "total")
    cpu_a, cpu_b = a - mean(soft, "accel"), b - mean(hard, "accel")
    print(f"| time per fix at an assumed {CLOCK_MHZ:.0f} MHz | {a / CLOCK_MHZ / 1e6:.2f} s | "
          f"{b / CLOCK_MHZ / 1e6:.2f} s | |")
    print(f"\nCPU work outside the accelerator: {cpu_a:,.0f} -> {cpu_b:,.0f} cycles ({cpu_a / cpu_b:.1f}x).")
    worst = max(max(soft[k]["fix_diff_m"], hard[k]["fix_diff_m"]) for k in soft)
    same = all(soft[k]["fix_diff_m"] == hard[k]["fix_diff_m"] and soft[k]["err_h_m"] == hard[k]["err_h_m"]
               for k in soft)
    jobs = sum(r["jobs_bit_exact"] for r in hard.values()), sum(r["jobs"] for r in hard.values())
    print(f"Accelerator jobs bit-exact with the host model in the hardware-double runs: {jobs[0]} of {jobs[1]}.")
    print(f"Largest difference between a firmware fix and the host's fix: {worst * 1e6:.2f} micrometres"
          + (" (the two firmware builds print the same fix, digit for digit)." if same else "."))
    if not same:
        diff = [k for k in soft if soft[k]["fix_diff_m"] != hard[k]["fix_diff_m"]]
        sys.exit(f"the soft-float and hardware-double fixes differ on snapshots {diff}")


if __name__ == "__main__":
    main()
