# snapshot-gps -- run every target from the repository root.
#
# All paths are relative on purpose: the checkout may live in a directory
# whose name contains spaces or non-ASCII characters.

CARGO ?= cargo
PY ?= python3
JOBS ?= 4
BIN := target/release/snapshot-gps

REC := data/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN.dat
# Reference: mean of the GNSS-SDR track shipped in the archive (horizontal only)
REF := 41.2748011,1.9875382
REAL_ARGS := --input $(REC) --format i16iq --fs 4e6 --doppler-span 15000 \
	--truth $(REF) --ref-nav data/brdc0940.13n --ref-sp3 data/igs17344.sp3 --threads $(JOBS)

.PHONY: all build test lint fmt data real synthetic demo bench mutants page clean snap calibrate sweep

# ------------------------------------------------------------ snapshot receiver
NAV := data/brdc0940.13n
# Barcelona city centre: the coarse prior of the demo, 19.6 km from the antenna
PRIOR := 41.3874,2.1686
# front-end frequency error measured by `make calibrate`
FE_OFFSET := 8275
# receiver clock at the first sample of the recording, rounded down to a second
T0 := 368603
SNAP_ARGS := --input $(REC) --nav $(NAV) --prior $(PRIOR) --truth 41.274835,1.987697

all: build

build:
	$(CARGO) build --release -j $(JOBS)

# unit, synthetic end-to-end and reference-data tests; the real-recording
# test runs only if `make data` has been done (otherwise it says SKIPPED)
test: fw-test
	$(CARGO) test --release -j $(JOBS)

# the hardware checks (Verilator, LLVM with the RISC-V target)
.PHONY: hw-test
hw-test: hw-lint check-rv32 accel-test soc-test

lint:
	$(CARGO) fmt --check
	$(CARGO) clippy --release -j $(JOBS) --all-targets -- -D warnings
	$(PY) -m py_compile tools/*.py

fmt:
	$(CARGO) fmt

# public data (1.1 GB download, SHA-256 checked)
data:
	sh scripts/fetch_data.sh

# the full receiver on a 27 s synthetic recording with known position (Taipei)
synthetic: build
	@mkdir -p out/synth
	$(BIN) synth --out out/synth/rec.bin --truth out/synth/truth.json --seconds 27 --seed 4
	$(BIN) run --input out/synth/rec.bin --format i8iq --fs 2.048e6 --doppler-span 6000 \
		--truth-json out/synth/truth.json --grid-prn auto --out out/synth --threads $(JOBS)

# the real recording: signal only, and with that day's broadcast Klobuchar
# coefficients (page 18 of subframe 4 is not transmitted in these 100 s)
real: build data
	$(BIN) run $(REAL_ARGS) --grid-prn auto --out out/real
	$(BIN) run $(REAL_ARGS) --assist-nav data/brdc0940.13n --out out/real-iono

# one 12 ms one-bit snapshot, 10 s into the recording -> a position
snap: build data
	$(BIN) fix $(SNAP_ARGS) --start 10 --time $$(($(T0) + 10)) --ms 12 --one-bit --fe-offset $(FE_OFFSET)

calibrate: build data
	$(BIN) calibrate --input $(REC) --nav $(NAV) --prior $(PRIOR) --time $(T0) --start 0.5

# the experiment: 197 snapshots x 31 settings, compared with the full receiver
out/real/fixes.csv:
	$(MAKE) real
sweep: build data out/real/fixes.csv
	$(BIN) sweep --input $(REC) --nav $(NAV) --reference out/real/fixes.csv --out out/snap --threads $(JOBS)

# docs/results.html from out/snap, out/soc, out/real and build/synth
page:
	$(PY) tools/snap_page.py --snap out/snap --soc out/soc --real out/real --bench out/soc/bench.txt \
		-o docs/results.html

demo: real sweep soc-real fw-bench synth page
	@echo "open docs/results.html"

# processing speed on the real recording, 1 and $(JOBS) threads
bench: build data
	$(BIN) run $(REAL_ARGS) --threads 1 --out out/bench1 | grep -E "speed|tracking \("
	$(BIN) run $(REAL_ARGS) --out out/bench | grep -E "speed|tracking \("

# 50 deliberate one-line bugs in the Rust code, the RTL and the firmware;
# each must make the matching checks fail (about 25 minutes)
mutants:
	$(PY) tools/mutants.py --write docs/mutants.md

clean:
	$(CARGO) clean
	rm -rf out

# ------------------------------------------------------------------ hardware
# Verilator writes C++ that is compiled with direct compiler calls (no
# Verilator makefiles: the checkout path may contain spaces or non-ASCII).
VERILATOR ?= verilator
CXX ?= c++
VROOT = $(shell $(VERILATOR) --getenv VERILATOR_ROOT 2>/dev/null)
VDEFS := -DVM_COVERAGE=0 -DVM_SC=0 -DVM_TIMING=0 -DVM_TRACE=0 -DVM_TRACE_FST=0 -DVM_TRACE_VCD=0 \
         -DVM_TRACE_SAIF=0
VFLAGS := --cc -O3 --x-assign fast --x-initial fast --noassert -Wno-fatal
VCXX = $(CXX) -std=c++17 -O2 -w $(VDEFS) -Ibuild/$(1) -I$(VROOT)/include -I$(VROOT)/include/vltstd \
  build/$(1)/*.cpp $(VROOT)/include/verilated.cpp $(VROOT)/include/verilated_threads.cpp
ACCEL_RTL := hw/accel/ca_gen.sv hw/accel/snap_corr.sv

.PHONY: hw-lint accel-test vectors

build/vectors/jobs.txt: build
	$(BIN) vectors --out build/vectors --seed 1

build/accel_tb: $(ACCEL_RTL) hw/sim/accel_tb.cpp
	rm -rf build/vm_accel
	mkdir -p build/vm_accel
	$(VERILATOR) $(VFLAGS) -Mdir build/vm_accel --top-module snap_corr $(ACCEL_RTL)
	$(call VCXX,vm_accel) hw/sim/accel_tb.cpp -o $@ -lpthread

# a second build with 128 lanes: 4000 is not a multiple of 128, so the
# last pass is partial
build/accel_tb_l128: $(ACCEL_RTL) hw/sim/accel_tb.cpp
	rm -rf build/vm_accel_l128
	mkdir -p build/vm_accel_l128
	$(VERILATOR) $(VFLAGS) -GLANES=128 -Mdir build/vm_accel_l128 --top-module snap_corr $(ACCEL_RTL)
	$(call VCXX,vm_accel_l128) hw/sim/accel_tb.cpp -o $@ -lpthread

# the accelerator against the Rust model, bit for bit, through its bus port
accel-test: build/accel_tb build/accel_tb_l128 build/vectors/jobs.txt
	./build/accel_tb build/vectors
	./build/accel_tb_l128 build/vectors

hw-lint:
	$(VERILATOR) --lint-only -Wall --top-module snap_corr $(ACCEL_RTL)
	$(VERILATOR) --lint-only -Wall -Wno-PINCONNECTEMPTY -Ihw/rv32/rtl --top-module soc_sim $(SOC_SIM_RTL)
	$(VERILATOR) --lint-only -Wall -Wno-PINCONNECTEMPTY -Ihw/rv32/rtl --top-module soc_sim "-GFPU=1'b1" $(SOC_SIM_RTL)
	$(VERILATOR) --lint-only -Wall -Wno-PINCONNECTEMPTY -Ihw/rv32/rtl --top-module soc_fpga $(SOC_RTL) hw/soc/soc_fpga.sv
	$(VERILATOR) --lint-only -Wall -Wno-PINCONNECTEMPTY -Ihw/rv32/rtl --top-module soc_fpga_fd $(SOC_RTL) hw/soc/soc_fpga.sv hw/soc/soc_fpga_fd.sv
	@echo "hw-lint: verilator -Wall clean (the core's unconnected debug ports are allowed)"

# ------------------------------------------------------------------ firmware
# RISC-V cross compiler: clang with the riscv32 target and lld (Homebrew's
# LLVM on macOS; CI installs clang-23/lld-23 from apt.llvm.org).
CLANG ?= $(if $(wildcard /opt/homebrew/opt/llvm/bin/clang),/opt/homebrew/opt/llvm/bin/clang,clang)
LLD ?= $(if $(wildcard /opt/homebrew/opt/lld/bin/ld.lld),/opt/homebrew/opt/lld/bin/ld.lld,ld.lld)
RVARCH := --target=riscv32-unknown-elf -march=rv32im_zicsr_zifencei -mabi=ilp32
RVCFLAGS := $(RVARCH) -O2 -ffreestanding -fno-builtin -nostdlib -fno-pic -Wall -Wextra -Ihw/rv32/runtime -Ifw

# soft-float: compiler-rt's builtins, fetched at a pinned commit (LLVM 23.1.2)
# and compiled for rv32im; never committed
TP := build/third_party
CRT_URL := https://github.com/llvm/llvm-project
CRT_SHA := 85ac560262434c9ccfc0c183ec22d4138ed647fb
CRT_DIR := $(TP)/llvm/compiler-rt/lib/builtins
# exactly the builtins the firmware's double arithmetic calls (the 64-bit
# integer division ones are in hw/rv32/runtime/rt.c already)
CRT_FUNCS := adddf3 subdf3 muldf3 divdf3 comparedf2 fixdfsi fixdfdi floatsidf floatunsidf floatdidf \
             floatundidf fixunsdfdi fixunsdfsi clzsi2 clzdi2 fp_mode
CRT_OBJ := $(addprefix build/crt/,$(addsuffix .o,$(CRT_FUNCS)))

$(TP)/llvm/.stamp:
	rm -rf $(TP)/llvm && mkdir -p $(TP)/llvm
	cd $(TP)/llvm && git init -q && git remote add origin $(CRT_URL) \
	  && git config core.sparseCheckout true \
	  && git sparse-checkout set --no-cone compiler-rt/lib/builtins/ compiler-rt/LICENSE.TXT \
	  && git fetch -q --depth 1 --filter=blob:none origin $(CRT_SHA) && git checkout -q FETCH_HEAD
	@touch $@

build/crt/%.o: $(TP)/llvm/.stamp
	@mkdir -p build/crt
	$(CLANG) $(RVARCH) -O2 -ffreestanding -nostdlib -fno-pic -w -I$(CRT_DIR) -c -o $@ $(CRT_DIR)/$*.c

# hardware double: the same firmware for the SoC built with the core's FPU
# (FPU=1).  Doubles are passed in f registers (ilp32d); a*b+c is not
# contracted into fused multiply-adds, so the arithmetic is operation for
# operation what the soft-float build does.  RV32 has no instruction that
# converts between double and 64-bit integers, so those four conversions
# still come from compiler-rt.
RVARCH_FD := --target=riscv32-unknown-elf -march=rv32imfd_zicsr_zifencei -mabi=ilp32d
RVCFLAGS_FD := $(RVARCH_FD) -O2 -ffreestanding -fno-builtin -nostdlib -fno-pic -Wall -Wextra -fno-math-errno \
               -ffp-contract=off -Ihw/rv32/runtime -Ifw
CRT_FUNCS_FD := fixdfdi fixunsdfdi floatdidf floatundidf
CRT_OBJ_FD := $(addprefix build/crt_fd/,$(addsuffix .o,$(CRT_FUNCS_FD)))
build/crt_fd/%.o: $(TP)/llvm/.stamp
	@mkdir -p build/crt_fd
	$(CLANG) $(RVARCH_FD) -O2 -ffreestanding -nostdlib -fno-pic -w -I$(CRT_DIR) -c -o $@ $(CRT_DIR)/$*.c

FW_SRC := fw/main.c fw/gnss.c fw/fmath.c
FW_HDR := fw/accel.h fw/blob.h fw/fmath.h fw/gnss.h
FW_OBJ := build/fw/crt0.o build/fw/rt.o build/fw/main.o build/fw/gnss.o build/fw/fmath.o

build/fw/crt0.o: hw/rv32/runtime/crt0.S
	@mkdir -p build/fw
	$(CLANG) $(RVCFLAGS) -c -o $@ $<
build/fw/rt.o: hw/rv32/runtime/rt.c
	@mkdir -p build/fw
	$(CLANG) $(RVCFLAGS) -Wno-unused-parameter -c -o $@ $<
build/fw/%.o: fw/%.c $(FW_HDR)
	@mkdir -p build/fw
	$(CLANG) $(RVCFLAGS) -c -o $@ $<

build/fw/fw.elf: $(FW_OBJ) $(CRT_OBJ) fw/link.ld
	$(LLD) -T fw/link.ld --gc-sections -o $@ $(FW_OBJ) $(CRT_OBJ)

FW_OBJ_FD := $(patsubst build/fw/%,build/fw_fd/%,$(FW_OBJ))
build/fw_fd/crt0.o: hw/rv32/runtime/crt0.S
	@mkdir -p build/fw_fd
	$(CLANG) $(RVCFLAGS_FD) -c -o $@ $<
build/fw_fd/rt.o: hw/rv32/runtime/rt.c
	@mkdir -p build/fw_fd
	$(CLANG) $(RVCFLAGS_FD) -Wno-unused-parameter -c -o $@ $<
build/fw_fd/%.o: fw/%.c $(FW_HDR)
	@mkdir -p build/fw_fd
	$(CLANG) $(RVCFLAGS_FD) -c -o $@ $<

build/fw_fd/fw.elf: $(FW_OBJ_FD) $(CRT_OBJ_FD) fw/link.ld
	$(LLD) -T fw/link.ld --gc-sections -o $@ $(FW_OBJ_FD) $(CRT_OBJ_FD)

.PHONY: fw fw-test fw-bench
fw: build/fw/fw.elf build/fw_fd/fw.elf

build/fw/bench.elf: build/fw/crt0.o build/fw/rt.o build/fw/bench.o build/fw/gnss.o build/fw/fmath.o $(CRT_OBJ)
	$(LLD) -T fw/link.ld --gc-sections -o $@ $(filter %.o,$^)
build/fw_fd/bench.elf: build/fw_fd/crt0.o build/fw_fd/rt.o build/fw_fd/bench.o build/fw_fd/gnss.o build/fw_fd/fmath.o \
    $(CRT_OBJ_FD)
	$(LLD) -T fw/link.ld --gc-sections -o $@ $(filter %.o,$^)

# fw/fmath.c on the host against the C library (no contraction to FMA, so
# the arithmetic is the same IEEE rounding the soft-float builtins do)
build/fmath_test: tests/fw/fmath_test.c fw/fmath.c fw/fmath.h
	@mkdir -p build
	$(CC) -std=c11 -O2 -ffp-contract=off -Wall -Wextra -o $@ tests/fw/fmath_test.c fw/fmath.c -lm
fw-test: build/fmath_test
	./build/fmath_test

# cycle cost of floating-point operations and navigation building blocks,
# soft-float on the RV32IM SoC and hardware double on the SoC with the FPU
fw-bench: build/soc_sim build/soc_sim_fd build/fw/bench.elf build/fw_fd/bench.elf
	python3 tools/elf2hex.py build/fw/bench.elf -o build/fw/bench.hex
	python3 tools/elf2hex.py build/fw_fd/bench.elf -o build/fw_fd/bench.hex
	@mkdir -p out/soc
	./build/soc_sim +program=build/fw/bench.hex | tee out/soc/bench.txt
	./build/soc_sim_fd +program=build/fw_fd/bench.hex | tee out/soc/bench_fd.txt

# the copied CPU files must match the SHA-256 list in hw/rv32/SOURCE.md
.PHONY: check-rv32
check-rv32:
	@mkdir -p build
	@sed -n 's/^\([0-9a-f]\{64\}\)  \(.*\)$$/\1  \2/p' hw/rv32/SOURCE.md > build/rv32.sha256
	@cd hw/rv32 && if command -v sha256sum >/dev/null 2>&1; then sha256sum -c --quiet ../../build/rv32.sha256; \
	  else shasum -a 256 -c --quiet ../../build/rv32.sha256; fi
	@echo "hw/rv32: $$(wc -l < build/rv32.sha256 | tr -d ' ') files match hw/rv32/SOURCE.md"

# ---------------------------------------------------------------------- SoC
RV32_RTL := $(addprefix hw/rv32/rtl/,decoder.sv fp_decoder.sv alu.sv regfile.sv lsu_align.sv csr_file.sv bpred.sv \
            divider.sv mem_arbiter.sv icache.sv dcache.sv fp_unpack.sv fp_roundup.sv fp_denorm.sv fp_round.sv \
            fp_f2i.sv fp_misc.sv fp_ds_step.sv fp_divsqrt.sv fp_fma.sv fpu.sv fp_regfile.sv core_pipe.sv)
SOC_RTL := $(RV32_RTL) $(ACCEL_RTL) hw/soc/soc.sv
SOC_SIM_RTL := $(SOC_RTL) hw/rv32/sim/mem_model.sv hw/soc/soc_sim.sv
# $(call ELF2HEX,directory,fw or fw_fd): the RAM image for one snapshot
ELF2HEX = python3 tools/elf2hex.py build/$(2)/fw.elf -o $(1)/ram$(patsubst fw%,%,$(2)).hex \
          --data 0x80010000=$(1)/blob.hex --data 0x80014000=$(1)/samples.hex

build/soc_sim: $(SOC_SIM_RTL) hw/rv32/rtl/rv_defs.svh hw/sim/soc_main.cpp
	rm -rf build/vm_soc
	mkdir -p build/vm_soc
	$(VERILATOR) $(VFLAGS) -Ihw/rv32/rtl -Mdir build/vm_soc --top-module soc_sim $(SOC_SIM_RTL)
	$(call VCXX,vm_soc) hw/sim/soc_main.cpp -o $@ -lpthread

# the SoC with the core's floating-point unit (RV32IMFD)
build/soc_sim_fd: $(SOC_SIM_RTL) hw/rv32/rtl/rv_defs.svh hw/sim/soc_main.cpp
	rm -rf build/vm_soc_fd
	mkdir -p build/vm_soc_fd
	$(VERILATOR) $(VFLAGS) -Ihw/rv32/rtl "-GFPU=1'b1" -Mdir build/vm_soc_fd --top-module soc_sim $(SOC_SIM_RTL)
	$(call VCXX,vm_soc_fd) hw/sim/soc_main.cpp -o $@ -lpthread

.PHONY: soc-test soc-real
# CI: a synthetic one-bit snapshot through the whole SoC, checked against the host
# (twice: soft-float firmware on the RV32IM SoC, hardware-double firmware on the SoC with the FPU)
soc-test: build build/soc_sim build/soc_sim_fd build/fw/fw.elf build/fw_fd/fw.elf
	$(BIN) soc-prep --out build/soc/synth --synthetic 1
	$(call ELF2HEX,build/soc/synth,fw)
	./build/soc_sim --max-cycles 300000000 +program=build/soc/synth/ram.hex > build/soc/synth/log.txt
	$(BIN) soc-check --dir build/soc/synth --log build/soc/synth/log.txt --json build/soc/synth/check.json
	$(call ELF2HEX,build/soc/synth,fw_fd)
	./build/soc_sim_fd --max-cycles 300000000 +program=build/soc/synth/ram_fd.hex > build/soc/synth/log_fd.txt
	$(BIN) soc-check --dir build/soc/synth --log build/soc/synth/log_fd.txt --json build/soc/synth/check_fd.json

# five real 12 ms one-bit snapshots through the SoC (needs `make data`);
# each is checked against the host and its fix against the full receiver
SOC_STARTS := 5 23.5 47 71 96.5
soc-real: build build/soc_sim build/soc_sim_fd build/fw/fw.elf build/fw_fd/fw.elf data
	@mkdir -p out/soc
	@for s in $(SOC_STARTS); do \
	  d=build/soc/real_$$s; \
	  $(BIN) soc-prep --out $$d $(SNAP_ARGS) --start $$s --time $(T0) --ms 12 --fe-offset $(FE_OFFSET) \
	    --truth 41.274835,1.987697,72.4 || exit 1; \
	  $(call ELF2HEX,$$d,fw) > /dev/null || exit 1; \
	  ./build/soc_sim +program=$$d/ram.hex > $$d/log.txt || exit 1; \
	  $(BIN) soc-check --dir $$d --log $$d/log.txt --json out/soc/real_$$s.json || exit 1; \
	  $(call ELF2HEX,$$d,fw_fd) > /dev/null || exit 1; \
	  ./build/soc_sim_fd +program=$$d/ram_fd.hex > $$d/log_fd.txt || exit 1; \
	  $(BIN) soc-check --dir $$d --log $$d/log_fd.txt --json out/soc/real_fd_$$s.json || exit 1; \
	done
	python3 tools/fpu_compare.py out/soc | tee out/soc/fpu.md

# ---------------------------------------------------------------- synthesis
.PHONY: synth
synth:
	mkdir -p build/synth/accel build/synth/soc build/synth/soc_fd
	yosys -q -l build/synth/accel/yosys.log hw/synth/accel.ys
	yosys -q -l build/synth/soc/yosys.log hw/synth/soc.ys
	yosys -q -l build/synth/soc_fd/yosys.log hw/synth/soc_fd.ys
	python3 tools/synth_report.py > hw/synth/report.md
	@cat hw/synth/report.md
