// Verilator testbench for the correlator accelerator (hw/accel/snap_corr.sv).
//
//   accel_tb VECTOR_DIR
//
// Loads samples.hex into the sample memory through the bus port, runs every
// job of jobs.txt, reads the SPM results back through the bus port and
// compares them word for word with expect_<i>.hex (from the Rust model,
// `snapshot-gps vectors`).  Also checks the cycle count of each job against
// the documented budget, that a job with an invalid configuration sets the
// error bit without running, and that writes during a job are ignored.
// Exit status 0 only if everything matches.
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "Vsnap_corr.h"
#include "verilated.h"

double sc_time_stamp() { return 0; }

static std::unique_ptr<Vsnap_corr> top;
static uint64_t cycle = 0;

static void tick()
{
    top->clk = 0;
    top->eval();
    top->clk = 1;
    top->eval();
    cycle++;
}

static void bus_write(uint32_t addr, uint32_t data)
{
    top->io_req = 1;
    top->io_we = 1;
    top->io_addr = addr;
    top->io_wdata = data;
    tick();
    top->io_req = 0;
    top->io_we = 0;
}

static uint32_t bus_read(uint32_t addr)
{
    top->io_req = 1;
    top->io_we = 0;
    top->io_addr = addr;
    tick();
    top->io_req = 0;
    top->eval();
    uint32_t v = top->io_rdata;
    tick();
    return v;
}

static std::vector<uint32_t> read_hex(const std::string &path)
{
    std::ifstream f(path);
    std::vector<uint32_t> v;
    std::string line;
    while (std::getline(f, line))
        if (!line.empty()) v.push_back((uint32_t)std::strtoul(line.c_str(), nullptr, 16));
    return v;
}

int main(int argc, char **argv)
{
    Verilated::commandArgs(argc, argv);
    if (argc < 2) {
        std::fprintf(stderr, "usage: accel_tb VECTOR_DIR\n");
        return 2;
    }
    std::string dir = argv[1];
    top = std::make_unique<Vsnap_corr>();
    top->rst = 1;
    for (int i = 0; i < 4; i++) tick();
    top->rst = 0;
    tick();

    uint32_t info = bus_read(0x14);
    const uint32_t lanes = info >> 16, spm = info & 0xffff;
    std::printf("accelerator: %u lanes, %u samples per code period\n", lanes, spm);

    std::vector<uint32_t> samples = read_hex(dir + "/samples.hex");
    for (size_t w = 0; w < samples.size(); w++) bus_write(0x20000 + 4 * (uint32_t)w, samples[w]);

    int failures = 0;
    std::ifstream jobs(dir + "/jobs.txt");
    unsigned prn, nch;
    std::string freq_s;
    int idx = 0;
    while (jobs >> prn >> freq_s >> nch) {
        uint32_t freq = (uint32_t)std::strtoul(freq_s.c_str(), nullptr, 16);
        bus_write(0x04, prn);
        bus_write(0x08, freq);
        bus_write(0x0c, nch);
        bus_write(0x00, 1);
        // writes while busy must be ignored
        bus_write(0x04, 5);
        bus_write(0x20000, ~samples[0]);
        uint64_t t0 = cycle;
        while (!(bus_read(0x00) & 2)) {
            if (cycle - t0 > 50000000ull) {
                std::printf("job %d: timeout\n", idx);
                return 1;
            }
        }
        uint32_t status = bus_read(0x00), cycles = bus_read(0x10);
        uint64_t passes = (spm + lanes - 1) / lanes;
        // the last pass ends a cycle early when its upper lanes lie beyond SPM
        uint64_t budget = 2 + spm + passes * (lanes - 1 + (uint64_t)nch * (spm + 1) + lanes + 4) - (spm % lanes ? 1 : 0);
        std::vector<uint32_t> exp = read_hex(dir + "/expect_" + std::to_string(idx) + ".hex");
        int bad = 0;
        uint32_t peak = 0, peak_k = 0;
        for (uint32_t k = 0; k < spm; k++) {
            uint32_t got = bus_read(0x10000 + 4 * k);
            if (got > peak) { peak = got; peak_k = k; }
            if (k >= exp.size() || got != exp[k]) {
                if (bad < 5)
                    std::printf("job %d PRN %u: power[%u] = %u, expected %u\n", idx, prn, k, got,
                                k < exp.size() ? exp[k] : 0);
                bad++;
            }
        }
        bool cyc_ok = cycles == budget;
        std::printf("job %d: PRN %2u, freq word %08x, %2u ms: %s, %u cycles (budget %" PRIu64 ")%s, peak %u at %u\n",
                    idx, prn, freq, nch, bad ? "MISMATCH" : "bit-exact", cycles, budget,
                    cyc_ok ? "" : " WRONG", peak, peak_k);
        if (status & 4) { std::printf("job %d: unexpected error bit\n", idx); failures++; }
        if (bad || !cyc_ok) failures++;
        idx++;
    }
    // invalid configurations: error bit set, nothing runs
    const unsigned bad_cfg[][2] = {{0, 1}, {33, 1}, {1, 0}, {1, 15}};
    for (auto &c : bad_cfg) {
        bus_write(0x04, c[0]);
        bus_write(0x0c, c[1]);
        bus_write(0x00, 1);
        uint32_t st = bus_read(0x00);
        if (st != 6) { std::printf("PRN %u, %u ms: status %u, expected done+error\n", c[0], c[1], st); failures++; }
    }
    uint32_t jobs_done = bus_read(0x18);
    if ((int)jobs_done != idx) { std::printf("job counter %u, expected %d\n", jobs_done, idx); failures++; }
    std::printf("%s: %d jobs, %d failures, %" PRIu64 " cycles simulated\n", failures ? "FAIL" : "PASS", idx, failures,
                cycle);
    top->final();
    top.reset();
    return failures ? 1 : 0;
}
