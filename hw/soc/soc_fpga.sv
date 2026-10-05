// Synthesis top for the Spartan-7 XC7S50: the SoC with 128 KiB of on-chip
// RAM (block RAM, one 16-byte line per access, byte strobes, acknowledged
// the cycle after the request).  The console and exit strobes are the
// chip's outputs.  This top is synthesised for resource figures only
// (make synth); it has not been placed, routed or run on a board, and the
// RAM image would still have to be loaded (bitstream initialisation or a
// boot loader, neither of which is part of this project).
module soc_fpga #(
    parameter int LANES = 200,
    parameter int RAM_LINES = 8192,           // 8192 x 16 bytes = 128 KiB
    parameter bit FPU = 1'b0                  // 1: the core with its floating-point unit
) (
    input  logic        clk,
    input  logic        rst,
    output logic        con_we,
    output logic [7:0]  con_data,
    output logic        exit_we,
    output logic [31:0] exit_data
);
    localparam int LW = $clog2(RAM_LINES);
    logic         ram_req, ram_we, ram_ack;
    logic [31:0]  ram_addr;
    logic [127:0] ram_wdata, ram_rdata;
    logic [15:0]  ram_wstrb;

    soc #(.LANES(LANES), .FPU(FPU)) u_soc (
        .clk(clk), .rst(rst), .ram_req(ram_req), .ram_we(ram_we), .ram_addr(ram_addr),
        .ram_wdata(ram_wdata), .ram_wstrb(ram_wstrb), .ram_ack(ram_ack), .ram_rdata(ram_rdata),
        .con_we(con_we), .con_data(con_data), .exit_we(exit_we), .exit_data(exit_data));

    logic          pend;
    logic [LW-1:0] line;
    assign line = ram_addr[4 +: LW];
    always_ff @(posedge clk) begin
        if (rst) pend <= 1'b0;
        else pend <= ram_req && !pend;
    end
    assign ram_ack = pend;

    // one byte-wide memory per lane of the line
    genvar b;
    generate
        for (b = 0; b < 16; b++) begin : g_byte
            logic [7:0] mem [0:RAM_LINES-1];
            logic [7:0] q;
            always_ff @(posedge clk) begin
                if (ram_req && !pend && ram_we && ram_wstrb[b]) mem[line] <= ram_wdata[8*b +: 8];
                q <= mem[line];
            end
            assign ram_rdata[8*b +: 8] = q;
        end
    endgenerate

    logic unused;
    assign unused = &{1'b0, ram_addr};
endmodule
