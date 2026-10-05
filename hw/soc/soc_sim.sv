// Simulation top: the SoC with rv32-pipeline's latency-configurable memory
// model as its 1 MiB RAM (program image from +program=FILE.hex).
module soc_sim #(
    parameter int MEM_LATENCY = 10,
    parameter int LANES = 200,
    parameter bit FPU = 1'b0
) (
    input  logic        clk,
    input  logic        rst,
    output logic        con_we,
    output logic [7:0]  con_data,
    output logic        exit_we,
    output logic [31:0] exit_data
);
    logic         ram_req, ram_we, ram_ack;
    logic [31:0]  ram_addr;
    logic [127:0] ram_wdata, ram_rdata;
    logic [15:0]  ram_wstrb;

    soc #(.LANES(LANES), .FPU(FPU)) u_soc (
        .clk(clk), .rst(rst), .ram_req(ram_req), .ram_we(ram_we), .ram_addr(ram_addr),
        .ram_wdata(ram_wdata), .ram_wstrb(ram_wstrb), .ram_ack(ram_ack), .ram_rdata(ram_rdata),
        .con_we(con_we), .con_data(con_data), .exit_we(exit_we), .exit_data(exit_data));

    mem_model #(.LATENCY(MEM_LATENCY)) u_mem (
        .clk(clk), .rst(rst), .req(ram_req), .we(ram_we), .addr(ram_addr), .wdata(ram_wdata),
        .wstrb(ram_wstrb), .ack(ram_ack), .rdata(ram_rdata), .mmio_we(), .mmio_addr(), .mmio_wdata());
endmodule
