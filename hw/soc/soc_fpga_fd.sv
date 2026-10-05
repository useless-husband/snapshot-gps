// Synthesis top for the SoC with the core's floating-point unit (RV32IMFD):
// soc_fpga with FPU = 1.  For resource figures only, like soc_fpga.
module soc_fpga_fd (
    input  logic        clk,
    input  logic        rst,
    output logic        con_we,
    output logic [7:0]  con_data,
    output logic        exit_we,
    output logic [31:0] exit_data
);
    soc_fpga #(.FPU(1'b1)) u_top (
        .clk(clk), .rst(rst), .con_we(con_we), .con_data(con_data), .exit_we(exit_we), .exit_data(exit_data));
endmodule
