// The snapshot-GPS SoC without its RAM: the rv32-pipeline core (hw/rv32,
// unmodified), the correlator accelerator and the I/O responder.
//
// FPU = 0 builds the core as RV32IM (the firmware then does its double
// arithmetic with soft-float library calls); FPU = 1 adds the core's
// floating-point unit (RV32IMFD) for firmware built with hardware double.
//
// Address map (bit 31 set = cacheable RAM, served by the RAM port):
//   0x8000_0000  RAM (the RAM port; 1 MiB in simulation)
//   0x1000_0000  console: store a byte          (rv32-pipeline platform)
//   0x1000_0004  exit: store (code << 1) | 1    (rv32-pipeline platform)
//   0x2000_0000  accelerator, one 32-bit word per 16-byte line:
//                word i of snap_corr's bus port is at 0x2000_0000 + 16 i
//
// The core's uncached accesses are whole-line bus transactions that carry
// only the line address (a load's word select stays inside the D-cache),
// so each accelerator word gets its own line and reads return the word in
// all four lanes.  Every I/O access is acknowledged one cycle after the
// request.
module soc #(
    parameter int LANES = 200,
    parameter int SPM = 4000,
    parameter bit FPU = 1'b0
) (
    input  logic         clk,
    input  logic         rst,
    // RAM port (requests with address bit 31 set)
    output logic         ram_req,
    output logic         ram_we,
    output logic [31:0]  ram_addr,
    output logic [127:0] ram_wdata,
    output logic [15:0]  ram_wstrb,
    input  logic         ram_ack,
    input  logic [127:0] ram_rdata,
    // console and exit registers
    output logic         con_we,
    output logic [7:0]   con_data,
    output logic         exit_we,
    output logic [31:0]  exit_data
);
    logic         bus_req, bus_we, bus_ack;
    logic [31:0]  bus_addr;
    logic [127:0] bus_wdata, bus_rdata;
    logic [15:0]  bus_wstrb;

    core_pipe #(.FPU(FPU)) u_core (
        .clk(clk), .rst(rst), .bus_req(bus_req), .bus_we(bus_we), .bus_addr(bus_addr),
        .bus_wdata(bus_wdata), .bus_wstrb(bus_wstrb), .bus_ack(bus_ack), .bus_rdata(bus_rdata),
        .commit_valid(), .commit_pc(), .commit_insn(), .commit_trap(), .commit_cause(),
        .commit_rd_we(), .commit_rd(), .commit_rd_val(), .commit_mem_we(), .commit_mem_addr(),
        .commit_mem_wdata(), .commit_mem_wmask(), .commit_frd_we(), .commit_frd_val(), .commit_fflags(),
        .commit_mem_dbl(), .commit_mem_wdata_hi(), .perf_events(),
        .dbg_f_pc(), .dbg_f_seq(), .dbg_d_valid(), .dbg_d_seq(), .dbg_d_pc(), .dbg_d_insn(),
        .dbg_e_valid(), .dbg_e_seq(), .dbg_m_valid(), .dbg_m_seq(), .dbg_w_valid(), .dbg_w_seq(),
        .dbg_why());

    logic is_ram;
    assign is_ram = bus_addr[31];
    assign ram_req = bus_req && is_ram;
    assign ram_we = bus_we;
    assign ram_addr = bus_addr;
    assign ram_wdata = bus_wdata;
    assign ram_wstrb = bus_wstrb;

    // ------------------------------------------------------- I/O responder
    logic        io_pend, io_start, acc_sel;
    logic        acc_req;
    logic [31:0] acc_rdata;
    assign io_start = bus_req && !is_ram && !io_pend;
    assign acc_sel = bus_addr[31:20] == 12'h200;
    assign acc_req = io_start && acc_sel;

    always_ff @(posedge clk) begin
        if (rst) io_pend <= 1'b0;
        else io_pend <= io_start;
    end

    snap_corr #(.LANES(LANES), .SPM(SPM)) u_acc (
        .clk(clk), .rst(rst), .io_req(acc_req), .io_we(bus_we), .io_addr({bus_addr[19:4], 2'b00}),
        .io_wdata(bus_wdata[31:0]), .io_rdata(acc_rdata));

    // console and exit: the written word is the lane with strobes set
    logic plat_sel;
    assign plat_sel = bus_addr[31:4] == 28'h1000000;
    assign con_we = io_start && bus_we && plat_sel && bus_wstrb[3:0] != 4'd0;
    assign con_data = bus_wdata[7:0];
    assign exit_we = io_start && bus_we && plat_sel && bus_wstrb[7:4] != 4'd0;
    assign exit_data = bus_wdata[63:32];

    assign bus_ack = is_ram ? ram_ack : io_pend;
    assign bus_rdata = is_ram ? ram_rdata : (acc_sel ? {4{acc_rdata}} : 128'd0);

    logic unused;
    assign unused = &{1'b0, bus_wdata[127:64], bus_wstrb[15:8], bus_addr[3:0]};
endmodule
