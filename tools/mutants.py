#!/usr/bin/env python3
"""Mutation check: apply deliberate one-line bugs, one at a time, and run the
test suite. Every mutant must make at least one test fail ("killed"); a
surviving mutant means the tests cannot see that bug.

Usage: python3 tools/mutants.py [--write docs/mutants.md] [--only N]
The source file is always restored, even on Ctrl-C.
"""
import argparse
import os
import re
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (file, original text, mutated text, what the bug means)
MUTANTS = [
    ("src/ca.rs", "    (1, 9),\n    (2, 10),", "    (1, 8),\n    (2, 10),",
     "wrong G2 phase-selector tap for PRN 5"),
    ("src/navmsg.rs", "&[1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20, 23],", "&[1, 2, 3, 5, 6, 10, 11, 12, 13, 14, 17, 18, 20],",
     "parity bit D25 misses data bit d23"),
    ("src/navmsg.rs", "const PARITY_PREV: [u32; 6] = [0, 1, 0, 1, 1, 0];", "const PARITY_PREV: [u32; 6] = [0, 1, 0, 1, 0, 0];",
     "parity bit D29 uses D29* instead of D30*"),
    ("src/navmsg.rs", "self.tow_count as f64 * 6.0 - 6.0", "self.tow_count as f64 * 6.0",
     "HOW TOW taken as the start of this subframe instead of the next"),
    ("src/navmsg.rs", "tgd: s1.sbits(197, 8) as f64", "tgd: s1.bits(197, 8) as f64",
     "group delay T_GD decoded as unsigned (two's complement ignored)"),
    ("src/pvt.rs", "    let a = OMEGA_E * tau;", "    let a = 0.0 * OMEGA_E * tau;",
     "Earth-rotation (Sagnac) correction dropped"),
    ("src/ephem.rs", "let rel = F_REL * self.e * self.sqrt_a * ek.sin();", "let rel = -F_REL * self.e * self.sqrt_a * ek.sin();",
     "relativistic clock term with the wrong sign"),
    ("src/ephem.rs", "+ rel - self.tgd", "+ rel + self.tgd",
     "group delay T_GD with the wrong sign"),
    ("src/ephem.rs", "- OMEGA_E * self.toe;", "+ OMEGA_E * self.toe;",
     "Earth rotation since the week start added instead of subtracted in Omega_k"),
    ("src/ephem.rs", "let dr = self.crs * s2 + self.crc * c2;", "let dr = self.crc * s2 + self.crs * c2;",
     "radius harmonic corrections C_rs and C_rc swapped"),
    ("src/track.rs", "(1.0 - cfg.el_spacing) * (e_mag - l_mag) / (e_mag + l_mag)", "(1.0 - cfg.el_spacing) * (l_mag - e_mag) / (e_mag + l_mag)",
     "DLL discriminator sign inverted"),
    ("src/track.rs", "code_freq = CHIP_RATE * (1.0 + doppler / F_L1) + k_dll * dll;", "code_freq = CHIP_RATE + k_dll * dll;",
     "no carrier aiding of the code loop"),
    ("src/receiver.rs", "epoch: first_bit + starts[f.bit_index],", "epoch: first_bit + starts[f.bit_index] + 1,",
     "subframe start placed 1 ms late (bit-to-code-epoch alignment)"),
    ("src/acq.rs", "let threshold = gamma_q_inv(k, pfa_cell);", "let threshold = gamma_q_inv(k / 2, pfa_cell);",
     "detection threshold from the wrong number of degrees of freedom"),
    ("src/coords.rs", "h = p * lat.cos() + (z + e2 * n * s) * s - n;", "h = p * lat.cos() + z * s - n;",
     "ellipsoidal height formula missing the e^2 N sin(lat) term"),
    ("src/atmos.rs", "let x = 2.0 * GPS_PI * (tl - 50_400.0) / per;", "let x = 2.0 * GPS_PI * (tl - 43_200.0) / per;",
     "Klobuchar peak at 12:00 instead of 14:00 local time"),
    ("src/atmos.rs", "* pres / (1.0 - 0.002_66 * (2.0 * rx.lat).cos() - 0.000_28 * h / 1e3) / z.cos();", "* pres / (1.0 - 0.002_66 * (2.0 * rx.lat).cos() - 0.000_28 * h / 1e3);",
     "dry troposphere not mapped to the elevation"),
    ("src/io.rs", "let i = i16::from_le_bytes([c[0], c[1]]);", "let i = i16::from_be_bytes([c[0], c[1]]);",
     "16-bit samples read big-endian"),
]


def run_tests():
    t = time.time()
    # The real-recording test is skipped so that the result reflects the
    # suite that CI runs (CI does not download the 1.1 GB archive).
    env = dict(os.environ, SNAPGPS_CTTC="/nonexistent")
    p = subprocess.run(["cargo", "test", "--release", "-j", "4"], cwd=ROOT, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1200)
    out = p.stdout
    failed = re.findall(r"^test (\S+) \.\.\. FAILED", out, re.M)
    if p.returncode != 0 and not failed:
        failed = ["(build error)"] if "error[" in out or "error:" in out else ["(non-zero exit)"]
    return p.returncode != 0, failed, time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write")
    ap.add_argument("--only", type=int)
    a = ap.parse_args()
    rows = []
    for i, (f, old, new, what) in enumerate(MUTANTS, 1):
        if a.only and i != a.only:
            continue
        path = os.path.join(ROOT, f)
        src = open(path, encoding="utf-8").read()
        if src.count(old) != 1:
            print(f"#{i}: pattern found {src.count(old)} times in {f}", file=sys.stderr)
            sys.exit(2)
        try:
            open(path, "w", encoding="utf-8").write(src.replace(old, new))
            killed, tests, secs = run_tests()
        finally:
            open(path, "w", encoding="utf-8").write(src)
        status = "killed" if killed else "SURVIVED"
        print(f"#{i:2} {status:8} {secs:5.0f} s  {f}: {what}  <- {', '.join(tests[:3])}", flush=True)
        rows.append((i, f, what, status, tests))
    if a.write:
        path = os.path.join(ROOT, a.write)
        table = {}
        if a.only and os.path.exists(path):
            # keep the other rows of an earlier full run
            for line in open(path, encoding="utf-8"):
                m = re.match(r"^\| (\d+) \| `([^`]+)` \| ([^|]+) \| (\w+) \| (.*) \|$", line.rstrip("\n"))
                if m:
                    table[int(m.group(1))] = line.rstrip("\n")
        for i, f, what, status, tests in rows:
            t = ", ".join(f"`{x}`" for x in tests[:3]) or "-"
            table[i] = f"| {i} | `{f}` | {what} | {status} | {t} |"
        with open(path, "w", encoding="utf-8") as w:
            w.write("# Mutation check\n\n")
            w.write("Each row is a deliberate one-line bug applied on its own; `cargo test --release` must fail.\n")
            w.write("Generated by `make mutants` (`tools/mutants.py`). The real-recording test is skipped, so the\n")
            w.write("result reflects the suite that CI runs.\n\n")
            w.write("| # | File | Bug | Result | First failing tests |\n|---|---|---|---|---|\n")
            for i in sorted(table):
                w.write(table[i] + "\n")
            k = sum(1 for line in table.values() if "| killed |" in line)
            w.write(f"\n{k} of {len(table)} mutants killed.\n")
    survivors = [r for r in rows if r[3] != "killed"]
    sys.exit(1 if survivors else 0)


if __name__ == "__main__":
    main()
