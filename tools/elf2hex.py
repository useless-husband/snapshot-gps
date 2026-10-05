#!/usr/bin/env python3
"""Build the simulated RAM image for the SoC: the program's loadable ELF
segments plus optional data files, as a $readmemh file of 32-bit words
indexed from the RAM base (0x80000000).

  python3 tools/elf2hex.py fw.elf -o ram.hex [--data ADDR=FILE.hex ...]

Each --data file holds one hex word per line and is placed at ADDR.
Overlaps between the program (including .bss) and the data are an error.
"""
import argparse
import struct
import sys

RAM_BASE = 0x80000000
RAM_SIZE = 0x00100000


def elf_segments(path):
    data = open(path, "rb").read()
    if data[:4] != b"\x7fELF" or data[4] != 1 or data[5] != 1:
        sys.exit(f"{path}: not a 32-bit little-endian ELF file")
    phoff, = struct.unpack_from("<I", data, 28)
    phentsize, phnum = struct.unpack_from("<HH", data, 42)
    segs = []
    for i in range(phnum):
        p_type, p_offset, _vaddr, p_paddr, p_filesz, p_memsz = struct.unpack_from("<IIIIII", data, phoff + i * phentsize)
        if p_type == 1 and p_memsz:  # PT_LOAD
            segs.append((p_paddr, data[p_offset:p_offset + p_filesz], p_memsz))
    return segs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("elf")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--data", action="append", default=[], help="ADDR=FILE.hex")
    a = ap.parse_args()
    words = {}
    used = []
    for addr, blob, memsz in elf_segments(a.elf):
        if addr % 4 or addr < RAM_BASE or addr + memsz > RAM_BASE + RAM_SIZE:
            sys.exit(f"segment at {addr:#x} outside RAM")
        used.append((addr, addr + memsz, "program"))
        blob = blob + b"\0" * (-len(blob) % 4)
        for i in range(0, len(blob), 4):
            words[(addr - RAM_BASE + i) // 4] = struct.unpack_from("<I", blob, i)[0]
    for spec in a.data:
        addr_s, path = spec.split("=", 1)
        addr = int(addr_s, 0)
        vals = [int(l, 16) for l in open(path) if l.strip()]
        end = addr + 4 * len(vals)
        for lo, hi, what in used:
            if addr < hi and lo < end:
                sys.exit(f"{path} at {addr:#x}-{end:#x} overlaps {what} at {lo:#x}-{hi:#x}")
        used.append((addr, end, path))
        for i, v in enumerate(vals):
            words[(addr - RAM_BASE) // 4 + i] = v
    with open(a.out, "w") as f:
        prev = None
        for idx in sorted(words):
            if prev is None or idx != prev + 1:
                f.write(f"@{idx:x}\n")
            f.write(f"{words[idx]:08x}\n")
            prev = idx
    print(f"{a.out}: " + ", ".join(f"{what.split('/')[-1]} {lo:#x}-{hi:#x}" for lo, hi, what in used))


if __name__ == "__main__":
    main()
