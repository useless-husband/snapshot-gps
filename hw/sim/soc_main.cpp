// Verilator harness for the whole SoC (hw/soc/soc_sim.sv).
//
//   soc_sim [--max-cycles N] +program=RAM.hex
//
// Loads the RAM image (program, data blob and samples; see
// tools/elf2hex.py), releases reset and runs until the program writes the
// exit register.  The program's console output goes to stdout; a summary
// line with the simulated cycles goes to stderr.
// Exit status: the program's exit code, or 3 if the cycle limit is reached.
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>

#include "Vsoc_sim.h"
#include "verilated.h"

double sc_time_stamp() { return 0; }

int main(int argc, char **argv)
{
    uint64_t max_cycles = 2000000000ull;
    for (int i = 1; i + 1 < argc; i++)
        if (!std::strcmp(argv[i], "--max-cycles")) max_cycles = std::strtoull(argv[i + 1], nullptr, 0);
    Verilated::commandArgs(argc, argv);
    auto top = std::make_unique<Vsoc_sim>();
    auto t0 = std::chrono::steady_clock::now();
    top->rst = 1;
    for (int i = 0; i < 5; i++) {
        top->clk = 0;
        top->eval();
        top->clk = 1;
        top->eval();
    }
    top->rst = 0;
    uint64_t cycle = 0;
    int code = 3;
    for (; cycle < max_cycles; cycle++) {
        top->clk = 0;
        top->eval();
        // the console and exit strobes are combinational from the bus
        // request; sample them before the edge that completes the access
        if (top->con_we) std::putchar(top->con_data);
        if (top->exit_we) {
            code = (int)(top->exit_data >> 1);
            top->clk = 1;
            top->eval();
            cycle++;
            break;
        }
        top->clk = 1;
        top->eval();
    }
    std::fflush(stdout);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr, "soc_sim: %" PRIu64 " cycles in %.1f s (%.2f M cycles/s), exit code %d%s\n", cycle, secs,
                 cycle / secs / 1e6, code, cycle >= max_cycles ? " (cycle limit)" : "");
    top->final();
    top.reset();
    return code;
}
