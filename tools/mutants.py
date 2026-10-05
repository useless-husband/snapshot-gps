#!/usr/bin/env python3
"""Mutation check: apply deliberate one-line bugs, one at a time, and run the
tests that should see them. Every mutant must make at least one check fail
("killed"); a surviving mutant means the tests cannot see that bug.

Three kinds of mutant, each with its own check:
  rust   the Rust code         -> cargo test --release (as CI runs it)
  rtl    the accelerator RTL   -> make accel-test (bit-exact vectors, cycles)
  soc    firmware and SoC glue -> make fw-test soc-test (host vs firmware)

Usage: python3 tools/mutants.py [--write docs/mutants.md] [--only N] [--kind K]
The source file is always restored, even on Ctrl-C.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (file, original text, mutated text, what the bug means[, kind])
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
    ("src/ephem.rs", "u.sin());\n        let om = self.omega0 + (self.omega_dot - OMEGA_E) * tk - OMEGA_E * self.toe;",
     "u.sin());\n        let om = self.omega0 + (self.omega_dot - OMEGA_E) * tk + OMEGA_E * self.toe;",
     "Earth rotation since the week start added instead of subtracted in Omega_k"),
    ("src/ephem.rs", "let dr = self.crs * s2 + self.crc * c2;\n        let di = self.cis * s2 + self.cic * c2;\n        let u = phi + du;\n        let r = a * (1.0 - self.e * ce) + dr;\n        let i = self.i0 + di + self.idot * tk;\n        let (xp, yp) = (r * u.cos()",
     "let dr = self.crc * s2 + self.crs * c2;\n        let di = self.cis * s2 + self.cic * c2;\n        let u = phi + du;\n        let r = a * (1.0 - self.e * ce) + dr;\n        let i = self.i0 + di + self.idot * tk;\n        let (xp, yp) = (r * u.cos()",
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
    # ---- snapshot receiver (Rust)
    ("src/snapshot/capture.rs", "words[i / 16] |= b << (2 * (i % 16));", "words[i / 16] |= b << (2 * (i % 16) + 1);",
     "one-bit sample memory packed with I and Q shifted by one bit"),
    ("src/snapshot/corr.rs", "[(2, 1), (1, 2), (-1, 2)", "[(1, 2), (2, 1), (-1, 2)",
     "carrier table: first two sectors swapped"),
    ("src/snapshot/corr.rs", "(xi * c + xq * s, xq * c - xi * s)", "(xi * c + xq * s, xq * c + xi * s)",
     "carrier wipe-off multiplies by the carrier instead of its conjugate (Q part)"),
    ("src/snapshot/acquire.rs", "((ap - am) / (2.0 * den)).clamp(-0.5, 0.5)", "((am - ap) / (2.0 * den)).clamp(-0.5, 0.5)",
     "sub-sample peak interpolation moves the wrong way"),
    ("src/snapshot/acquire.rs", "snap.samples_per_ms() as f64 * (snap.n_ms() as f64 - 1.0) / 2.0",
     "snap.samples_per_ms() as f64 * snap.n_ms() as f64 / 2.0",
     "measurement epoch half a millisecond late"),
    ("src/snapshot/ctn.rs", "let off = wrap_ms(obs[r].phi - geo[r].t_sv);", "let off = 0.0 * wrap_ms(obs[r].phi - geo[r].t_sv);",
     "whole milliseconds rounded per satellite, not relative to the reference"),
    ("src/snapshot/ctn.rs", "let h = [-g.los[0], -g.los[1], -g.los[2], 1.0, g.range_rate];",
     "let h = [-g.los[0], -g.los[1], -g.los[2], 1.0, -g.range_rate];",
     "coarse-time column of the Jacobian with the wrong sign"),
    ("src/snapshot/ctn.rs", "        sat = earth_rotation(pos, tau);\n        tau = norm(sub(sat, p)) / C;",
     "        sat = pos;\n        tau = norm(sub(sat, p)) / C;",
     "no Earth rotation during the signal flight (Sagnac)"),
    ("src/ephem.rs", "let u_dot = nu_dot * (1.0 + 2.0 * (self.cus * c2 - self.cuc * s2));",
     "let u_dot = nu_dot * (1.0 + 2.0 * (self.cuc * c2 - self.cus * s2));",
     "satellite velocity: argument-of-latitude harmonics swapped"),
    # ---- accelerator RTL
    ("hw/accel/snap_corr.sv", "3'd1: begin cc = 3'sd1;  ss = 3'sd2;  end", "3'd1: begin cc = 3'sd2;  ss = 3'sd1;  end",
     "carrier table entry 1 wrong", "rtl"),
    ("hw/accel/snap_corr.sv", "yq = (b_qb ? -cc : cc) - (b_ib ? -ss : ss);", "yq = (b_qb ? -cc : cc) + (b_ib ? -ss : ss);",
     "wipe-off: Q part multiplies by the carrier, not its conjugate", "rtl"),
    ("hw/accel/ca_gen.sv", "6'd13: begin t1 = 4'd6; t2 = 4'd7;  end", "6'd13: begin t1 = 4'd6; t2 = 4'd8;  end",
     "C/A code generator: wrong G2 tap for PRN 13", "rtl"),
    ("hw/accel/ca_gen.sv", "g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]", "g2[1] ^ g2[2] ^ g2[7] ^ g2[8] ^ g2[9]",
     "C/A code generator: G2 feedback misses stage 6", "rtl"),
    ("hw/accel/snap_corr.sv", "localparam logic [AW:0]   CODE_STEP = 1023;", "localparam logic [AW:0]   CODE_STEP = 1024;",
     "code-rate accumulator steps 1024 chips per period", "rtl"),
    ("hw/accel/snap_corr.sv", "if (prime_cnt == LANES_M2) begin", "if (prime_cnt == LANES_M1) begin",
     "one priming step too many: every lane one code phase off", "rtl"),
    ("hw/accel/snap_corr.sv", "res_mem[d1_addr] <= d1_first ? d1_p : res_q + d1_p;", "res_mem[d1_addr] <= res_q + d1_p;",
     "result memory not cleared by the first millisecond of a job", "rtl"),
    ("hw/accel/snap_corr.sv", "b_chunk <= chunk - 4'd1;", "b_chunk <= chunk;",
     "dump unit told the wrong millisecond", "rtl"),
    ("hw/accel/snap_corr.sv", "phase <= phase + freq;", "phase <= phase + freq + 32'd1;",
     "carrier NCO one LSB fast", "rtl"),
    ("hw/accel/snap_corr.sv", "if (io_req && io_we && region == 2'd2 && !busy", "if (io_req && io_we && region == 2'd2",
     "sample memory writable while a job runs", "rtl"),
    ("hw/accel/snap_corr.sv", "ai <= ai + (lane_code[j] ? c_n_i : c_y_i);", "ai <= ai + (lane_code[j] ? c_n_q : c_y_q);",
     "lanes accumulate Q into the I sum", "rtl"),
    ("hw/accel/snap_corr.sv", "assign lane_code = {sr[LANES-2:0], c_code};", "assign lane_code = {c_code, sr[LANES-2:0]};",
     "lanes see the code shift register in the wrong order", "rtl"),
    ("hw/accel/snap_corr.sv", "&& !dump_busy && !d1_valid) begin", "&& !dump_busy) begin",
     "job ends before the last power is written", "rtl"),
    # ---- firmware and SoC glue
    ("hw/soc/soc.sv", ".io_addr({bus_addr[19:4], 2'b00})", ".io_addr({bus_addr[17:2], 2'b00})",
     "SoC: accelerator words at a 4-byte instead of a 16-byte stride", "soc"),
    ("fw/gnss.c", "        ek -= d;", "        ek += d;", "firmware: Newton step for Kepler's equation with the wrong sign", "soc"),
    ("fw/gnss.c", "double x = 2.0 * GPS_PI * (tl - 50400.0) / per;", "double x = 2.0 * GPS_PI * (tl - 43200.0) / per;",
     "firmware: Klobuchar peak at 12:00 instead of 14:00 local time", "soc"),
    ("fw/gnss.c", "vec3 r = {{ca * s.v[0] + sa * s.v[1], -sa * s.v[0] + ca * s.v[1], s.v[2]}};",
     "vec3 r = {{ca * s.v[0] + sa * s.v[1], sa * s.v[0] + ca * s.v[1], s.v[2]}};",
     "firmware: Earth-rotation matrix not orthogonal", "soc"),
    ("fw/gnss.c", "nw[i] = (int64_t)f_round((geo[i].t_sv + off - obs[i].phi) / MS);",
     "nw[i] = (int64_t)f_floor((geo[i].t_sv + off - obs[i].phi) / MS);",
     "firmware: whole milliseconds rounded down instead of to nearest", "soc"),
    ("fw/main.c", "    double d = (ap - am) / (2.0 * den);", "    double d = (am - ap) / (2.0 * den);",
     "firmware: peak interpolation moves the wrong way", "soc"),
    ("fw/main.c", "return (uint32_t)(int64_t)f_round(f / fs * 4294967296.0);",
     "return (uint32_t)(int64_t)f_round(f / fs * 4294967296.0 + 1.0);",
     "firmware: carrier NCO word one LSB high", "soc"),
    ("fw/main.c", "o.phi = f_rem_euclid(epoch - dets[i].code_phase, (double)spm) / bl->fs;",
     "o.phi = f_rem_euclid(dets[i].code_phase - epoch, (double)spm) / bl->fs;",
     "firmware: code phase turned into satellite time with the wrong sign", "soc"),
    ("fw/fmath.c", "    p = p * -z + 1.0 / 5040.0;", "    p = p * -z + 1.0 / 5041.0;",
     "firmware maths: wrong r^7 coefficient of sin", "soc"),
    ("src/snapshot/blob.rs", "        e.crc,\n        e.crs,", "        e.crs,\n        e.crc,",
     "data blob: ephemeris fields C_rc and C_rs swapped", "soc"),
]


def clean(mutated_file):
    """Delete what make would build from the mutated file. GNU make 3.81
    compares whole-second timestamps, so a binary built from a mutant in the
    same second as the source is restored would otherwise be reused."""
    gone = []
    if mutated_file.startswith("hw/"):
        gone = ["build/accel_tb", "build/accel_tb_l128", "build/soc_sim", "build/soc_sim_fd", "build/vm_accel",
                "build/vm_accel_l128", "build/vm_soc", "build/vm_soc_fd"]
    elif mutated_file.startswith("fw/"):
        gone = ["build/fw", "build/fw_fd", "build/fmath_test"]
    for g in gone:
        p = os.path.join(ROOT, g)
        if os.path.isdir(p):
            shutil.rmtree(p)
        elif os.path.exists(p):
            os.remove(p)


def run(cmd, env=None, timeout=1800):
    t = time.time()
    p = subprocess.run(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       timeout=timeout)
    return p.returncode, p.stdout, time.time() - t


def run_tests(kind):
    if kind == "rtl":
        code, out, secs = run(["make", "accel-test"])
        failed = sorted(set(re.findall(r"^(job \d+): .*(?:MISMATCH|WRONG|timeout)", out, re.M)))
        if code != 0 and not failed:
            failed = ["(build or harness failure)"] if "FAIL" not in out else ["accel-test"]
        return code != 0, failed, secs
    if kind == "soc":
        code, out, secs = run(["make", "fw-test", "soc-test"])
        failed = []
        if re.search(r"^FAIL$", out, re.M):
            failed.append("fw-test")
        for line in re.findall(r"^problem: (.*)$", out, re.M):
            for key, label in (("accelerator jobs differ", "jobs differ"), ("detections agree", "detections differ"),
                               ("fix differs", "fix differs"), ("fix status", "fix status"),
                               ("no cycles line", "no output"), ("one side only", "fix missing")):
                if key in line and label not in failed:
                    failed.append(label)
        if re.search(r"exit code [1-9]", out):
            failed.append("firmware stopped with an error")
        if code != 0 and not failed:
            failed = ["soc-test"]
        return code != 0, failed, secs
    # The real-recording tests are skipped so that the result reflects the
    # suite that CI runs (CI does not download the 1.1 GB archive).
    env = dict(os.environ, SNAPGPS_CTTC="/nonexistent")
    code, out, secs = run(["cargo", "test", "--release", "-j", "4"], env=env)
    failed = re.findall(r"^test (\S+) \.\.\. FAILED", out, re.M)
    if code != 0 and not failed:
        failed = ["(build error)"] if "error[" in out or "error:" in out else ["(non-zero exit)"]
    return code != 0, failed, secs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write")
    ap.add_argument("--only", type=int)
    ap.add_argument("--kind", choices=["rust", "rtl", "soc"])
    a = ap.parse_args()
    rows = []
    # the unmutated code must pass every check that will be used, or a
    # "killed" result would mean nothing (a missing tool, a stale build)
    kinds = sorted({(m[4] if len(m) > 4 else "rust") for i, m in enumerate(MUTANTS, 1)
                    if not (a.only and i != a.only) and not (a.kind and (m[4] if len(m) > 4 else "rust") != a.kind)})
    for kind in kinds:
        failed_base, tests, secs = run_tests(kind)
        if failed_base:
            print(f"baseline {kind} checks fail without any mutant ({', '.join(tests[:3])}); fix that first",
                  file=sys.stderr)
            sys.exit(2)
        print(f"baseline {kind} checks pass ({secs:.0f} s)", flush=True)
    for i, m in enumerate(MUTANTS, 1):
        f, old, new, what = m[:4]
        kind = m[4] if len(m) > 4 else "rust"
        if (a.only and i != a.only) or (a.kind and kind != a.kind):
            continue
        path = os.path.join(ROOT, f)
        src = open(path, encoding="utf-8").read()
        if src.count(old) != 1:
            print(f"#{i}: pattern found {src.count(old)} times in {f}", file=sys.stderr)
            sys.exit(2)
        try:
            open(path, "w", encoding="utf-8").write(src.replace(old, new))
            clean(f)
            killed, tests, secs = run_tests(kind)
        finally:
            open(path, "w", encoding="utf-8").write(src)
            clean(f)
        status = "killed" if killed else "SURVIVED"
        print(f"#{i:2} {status:8} {secs:5.0f} s  {f}: {what}  <- {', '.join(tests[:3])}", flush=True)
        rows.append((i, f, what, status, tests, kind))
    if a.write:
        path = os.path.join(ROOT, a.write)
        table = {}
        if (a.only or a.kind) and os.path.exists(path):
            # keep the other rows of an earlier full run
            for line in open(path, encoding="utf-8"):
                m = re.match(r"^\| (\d+) \| ", line)
                if m:
                    table[int(m.group(1))] = line.rstrip("\n")
        for i, f, what, status, tests, kind in rows:
            t = ", ".join(f"`{x}`" for x in tests[:3]) or "-"
            table[i] = f"| {i} | {kind} | `{f}` | {what} | {status} | {t} |"
        with open(path, "w", encoding="utf-8") as w:
            w.write("# Mutation check\n\n")
            w.write("Each row is a deliberate one-line bug applied on its own; the checks of its kind must fail:\n")
            w.write("`rust` = `cargo test --release`, `rtl` = `make accel-test` (the accelerator bit for bit against\n")
            w.write("the Rust model, and its cycle budget), `soc` = `make fw-test soc-test` (the firmware on the\n")
            w.write("simulated SoC against the host). Generated by `make mutants` (`tools/mutants.py`). The\n")
            w.write("real-recording tests are skipped, so the result reflects what CI runs.\n\n")
            w.write("| # | Kind | File | Bug | Result | First failing checks |\n|---|---|---|---|---|---|\n")
            for i in sorted(table):
                w.write(table[i] + "\n")
            k = sum(1 for line in table.values() if "| killed |" in line)
            w.write(f"\n{k} of {len(table)} mutants killed.\n")
    survivors = [r for r in rows if r[3] != "killed"]
    sys.exit(1 if survivors else 0)


if __name__ == "__main__":
    main()
