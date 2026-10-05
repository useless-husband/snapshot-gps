# snapshot-gps -- run every target from the repository root.
#
# All paths are relative on purpose: the checkout may live in a directory
# whose name contains spaces or non-ASCII characters.

CARGO ?= cargo
PY ?= python3
JOBS ?= 4
VENV := .venv
VPY := $(VENV)/bin/python
BIN := target/release/snapshot-gps

REC := data/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN/2013_04_04_GNSS_SIGNAL_at_CTTC_SPAIN.dat
# Reference: mean of the GNSS-SDR track shipped in the archive (horizontal only)
REF := 41.2748011,1.9875382
REAL_ARGS := --input $(REC) --format i16iq --fs 4e6 --doppler-span 15000 \
	--truth $(REF) --ref-nav data/brdc0940.13n --ref-sp3 data/igs17344.sp3 --threads $(JOBS)

.PHONY: all build test lint fmt data synth real demo bench mutants page clean snap calibrate sweep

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
test:
	$(CARGO) test --release -j $(JOBS)

lint:
	$(CARGO) fmt --check
	$(CARGO) clippy --release -j $(JOBS) --all-targets -- -D warnings
	$(PY) -m py_compile tools/plots.py tools/mutants.py

fmt:
	$(CARGO) fmt

# public data (1.1 GB download, SHA-256 checked)
data:
	sh scripts/fetch_data.sh

# 27 s synthetic recording with known position (Taipei), then process it
synth: build
	@mkdir -p out/synth
	$(BIN) synth --out out/synth/rec.bin --truth out/synth/truth.json --seconds 27 --seed 4
	$(BIN) run --input out/synth/rec.bin --format i8iq --fs 2.048e6 --doppler-span 6000 \
		--truth-json out/synth/truth.json --grid-prn auto --out out/synth --threads $(JOBS)

# the real recording: signal only, and with that day's broadcast Klobuchar
# coefficients (page 18 of subframe 4 is not transmitted in these 100 s)
real: build data
	$(BIN) run $(REAL_ARGS) --grid-prn auto --out out/real
	$(BIN) run $(REAL_ARGS) --assist-nav data/brdc0940.13n --out out/real-iono

$(VENV)/.ok: requirements.txt
	$(PY) -m venv $(VENV)
	$(VPY) -m pip install -q -r requirements.txt
	touch $(VENV)/.ok

# figures + docs/results.html from out/real, out/real-iono and out/synth
page: $(VENV)/.ok
	$(VPY) tools/plots.py --real out/real --real-iono out/real-iono --synth out/synth \
		--figures docs/figures --html docs/results.html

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

demo: synth real page
	@echo "open docs/results.html"

# processing speed on the real recording, 1 and $(JOBS) threads
bench: build data
	$(BIN) run $(REAL_ARGS) --threads 1 --out out/bench1 | grep -E "speed|tracking \("
	$(BIN) run $(REAL_ARGS) --out out/bench | grep -E "speed|tracking \("

# deliberate one-line bugs; each must make `cargo test` fail (~10 min)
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
	@echo "hw-lint: verilator -Wall clean"
