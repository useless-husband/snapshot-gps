// Snapshot correlator accelerator.
//
// One job = one PRN at one carrier frequency over NCHUNKS milliseconds of a
// one-bit snapshot.  The result is the non-coherent power at every one of
// the SPM code phases of one code period:
//
//   y[n]     = x[n] * (c - j s),  (c, s) = carrier table[phase[31:29]],
//              phase = n * FREQ (mod 2^32)
//   c_m[k]   = sum over n in millisecond m of y[n] * code[(n - k) mod SPM]
//   power[k] = sum over m of c_m[k].re^2 + c_m[k].im^2
//
// exactly as the bit-exact model HwModel in src/snapshot/corr.rs computes it.
//
// Datapath.  A job first writes the PRN's code, sampled at SPM samples per
// period, into a 1-bit code memory (SPM cycles, from a G1/G2 generator and
// a code-rate accumulator).  It then makes ceil(SPM / LANES) passes over the
// snapshot.  In each pass, LANES correlator lanes work on LANES adjacent
// code phases k0 .. k0+LANES-1 at once: the replica code is fed through a
// LANES-bit shift register, so lane j sees the code delayed by j samples,
// and every lane adds +-y[n] (one sample per cycle) into its own 16-bit I
// and Q accumulators.  At the end of each millisecond every lane copies its
// accumulators into shadow registers, and one squarer reads them through a
// LANES-to-1 multiplexer, one lane per cycle, and adds I^2 + Q^2 into the
// 32-bit result memory while the lanes already integrate the next
// millisecond.
//
// Cycle budget per job (N = NCHUNKS * SPM samples, P = ceil(SPM / LANES)):
//   2 + SPM + P * (LANES - 1 + N + NCHUNKS + LANES + 4), one less if LANES does not
//   divide SPM (checked by hw/sim/accel_tb.cpp)
//
// Register map (byte offsets in the accelerator's window):
//   0x00000  W: bit 0 = start a job.  R: bit 0 busy, bit 1 done, bit 2 error
//   0x00004  PRN (1..32)           0x00008  FREQ (carrier NCO word)
//   0x0000c  NCHUNKS (1..MAXCH)    0x00010  R: cycles of the last job
//   0x00014  R: {LANES, SPM}       0x00018  R: jobs completed
//   0x10000 + 4k   R: power[k], k < SPM          (valid while not busy)
//   0x20000 + 4w   W: sample word w (16 samples, bits 2i/2i+1 = I/Q sign of
//                  sample 16w+i, set = negative; written while not busy)
// The bus port takes one access per cycle; read data is valid the cycle
// after `io_req`.
module snap_corr #(
    parameter int LANES = 200,          // parallel code phases (>= 2)
    parameter int SPM = 4000,           // samples per millisecond (one code period)
    parameter int MAXCH = 14,           // most milliseconds per job (32-bit powers)
    parameter int SWORDS = 3500         // sample memory, 32-bit words
) (
    input  logic        clk,
    input  logic        rst,
    input  logic        io_req,
    input  logic        io_we,
    input  logic [17:0] io_addr,
    input  logic [31:0] io_wdata,
    output logic [31:0] io_rdata
);
    localparam int AW = $clog2(SPM);            // code phase / result address
    localparam int SW = $clog2(SWORDS);         // sample word address
    localparam int NW = SW + 4;                 // sample index
    localparam int CHFIT = SWORDS * 16 / SPM;   // milliseconds the sample memory holds
    localparam int CHMAX = MAXCH < CHFIT ? MAXCH : CHFIT;
    // sized copies of the parameters (no casts: older tools reject them)
    /* verilator lint_off WIDTHTRUNC */
    localparam logic [AW-1:0] SPM_M1 = SPM - 1;
    localparam logic [AW:0]   SPM_W = SPM;
    localparam logic [AW+1:0] SPM_W2 = SPM;
    localparam logic [AW-1:0] LANES_A = LANES;
    localparam logic [AW:0]   LANES_W = LANES;
    localparam logic [AW+1:0] LANES_W2 = LANES;
    localparam logic [AW+1:0] LANES_M1_W2 = LANES - 1;
    localparam logic [15:0]   LANES_M1 = LANES - 1;
    localparam logic [15:0]   LANES_M2 = LANES - 2;
    localparam logic [15:0]   LANES_16 = LANES;
    localparam logic [15:0]   SPM_16 = SPM;
    localparam logic [13:0]   SWORDS_14 = SWORDS;
    localparam logic [3:0]    CHMAX_4 = CHMAX;
    localparam logic [AW:0]   CODE_STEP = 1023;  // chips per period
    /* verilator lint_on WIDTHTRUNC */

    // ---------------------------------------------------------------- state
    localparam logic [2:0] S_IDLE = 3'd0, S_GEN = 3'd1, S_PRIME = 3'd2, S_STREAM = 3'd3,
                           S_GAP = 3'd4, S_WAIT = 3'd5;
    logic [2:0]  state;
    logic [5:0]  prn;
    logic [31:0] freq;
    logic [3:0]  nch;
    logic        done, err;
    logic [31:0] cycles, jobs;

    logic        busy;
    assign busy = state != S_IDLE;

    // ------------------------------------------------------------ memories
    logic        code_mem [0:SPM-1];
    logic [31:0] samp_mem [0:SWORDS-1];
    logic [31:0] res_mem  [0:SPM-1];

    // ------------------------------------------------------------- bus port
    logic        start;
    logic [1:0]  region;
    assign region = io_addr[17:16];
    assign start = io_req && io_we && region == 2'd0 && io_addr[15:2] == 14'd0 && io_wdata[0];

    logic        cpu_rd_res;
    logic [31:0] reg_q;
    always_ff @(posedge clk) begin
        if (rst) begin
            prn <= 6'd1;
            freq <= 32'd0;
            nch <= 4'd1;
            cpu_rd_res <= 1'b0;
            reg_q <= 32'd0;
        end else begin
            cpu_rd_res <= io_req && !io_we && region == 2'd1;
            if (io_req && io_we && region == 2'd0 && !busy) begin
                case (io_addr[15:2])
                    14'd1: prn <= io_wdata[5:0];
                    14'd2: freq <= io_wdata;
                    14'd3: nch <= io_wdata[3:0];
                    default: ;
                endcase
            end
            case (io_addr[15:2])
                14'd0: reg_q <= {29'd0, err, done, busy};
                14'd1: reg_q <= {26'd0, prn};
                14'd2: reg_q <= freq;
                14'd3: reg_q <= {28'd0, nch};
                14'd4: reg_q <= cycles;
                14'd5: reg_q <= {LANES_16, SPM_16};
                14'd6: reg_q <= jobs;
                default: reg_q <= 32'd0;
            endcase
        end
    end

    always_ff @(posedge clk)
        if (io_req && io_we && region == 2'd2 && !busy && io_addr[15:2] < SWORDS_14)
            samp_mem[io_addr[SW+1:2]] <= io_wdata;

    // result memory: one read port shared by the CPU (idle) and the dump
    // unit (busy), one write port for the dump unit
    logic [AW-1:0] res_raddr, dump_raddr;
    logic [31:0]   res_q;
    assign res_raddr = busy ? dump_raddr : io_addr[AW+1:2];
    always_ff @(posedge clk) res_q <= res_mem[res_raddr];
    assign io_rdata = cpu_rd_res ? res_q : reg_q;

    // ------------------------------------------------------- code generator
    logic          gen_init, gen_step, chip;
    logic [AW-1:0] gen_m;
    logic [AW:0]   gen_acc;                    // m * 1023 mod SPM
    logic [AW:0]   gen_next;
    ca_gen u_ca (.clk(clk), .init(gen_init), .step(gen_step), .prn(prn), .chip(chip));
    assign gen_next = gen_acc + CODE_STEP;
    assign gen_step = state == S_GEN && !gen_init && gen_next >= SPM_W;

    always_ff @(posedge clk)
        if (state == S_GEN) code_mem[gen_m] <= chip;

    // ------------------------------------------------- stream (stage A)
    // S_PRIME shifts LANES-1 code bits into the lanes' shift register (and
    // clears the accumulators); S_STREAM then issues one sample per cycle,
    // with one S_GAP cycle after each millisecond in which the lanes hand
    // their sums to the shadow registers and clear.
    logic [AW-1:0] k0;                         // first code phase of this pass
    logic [AW-1:0] ca;                         // code memory read address
    logic [15:0]   prime_cnt;
    logic [NW-1:0] n;                          // sample index
    logic [AW-1:0] in_chunk;
    logic [3:0]    chunk;
    logic [31:0]   phase;
    logic          a_step, a_samp, a_gap, a_clr;
    logic [3:0]    a_sel;
    logic          code_q;
    logic [31:0]   sword_q;

    assign a_step = state == S_PRIME || state == S_STREAM;
    assign a_samp = state == S_STREAM;
    assign a_gap = state == S_GAP;
    assign a_clr = state == S_PRIME;
    assign a_sel = n[3:0];

    always_ff @(posedge clk) begin
        code_q <= code_mem[ca];
        sword_q <= samp_mem[n[NW-1:4]];
    end

    // ------------------------------------------------- stage B: wipe-off
    logic        b_step, b_samp, b_gap, b_clr;
    logic [3:0]  b_chunk, b_sel;
    logic [2:0]  b_ph;
    logic [31:0] b_bits;
    logic        b_ib, b_qb;
    logic signed [2:0] cc, ss, yi, yq;

    assign b_bits = sword_q >> {b_sel, 1'b0};
    assign b_ib = b_bits[0];
    assign b_qb = b_bits[1];
    always_comb begin
        case (b_ph)
            3'd0: begin cc = 3'sd2;  ss = 3'sd1;  end
            3'd1: begin cc = 3'sd1;  ss = 3'sd2;  end
            3'd2: begin cc = -3'sd1; ss = 3'sd2;  end
            3'd3: begin cc = -3'sd2; ss = 3'sd1;  end
            3'd4: begin cc = -3'sd2; ss = -3'sd1; end
            3'd5: begin cc = -3'sd1; ss = -3'sd2; end
            3'd6: begin cc = 3'sd1;  ss = -3'sd2; end
            default: begin cc = 3'sd2; ss = -3'sd1; end
        endcase
        // y = x * (c - j s) with x = (+-1) + j (+-1)
        yi = (b_ib ? -cc : cc) + (b_qb ? -ss : ss);
        yq = (b_qb ? -cc : cc) - (b_ib ? -ss : ss);
    end

    // ------------------------------------------------- stage C: lanes
    logic        c_step, c_samp, c_gap, c_clr, c_code;
    logic [3:0]  c_chunk;
    logic signed [15:0] c_y_i, c_y_q, c_n_i, c_n_q;
    logic [LANES-1:0]   sr;                    // sr[j] = code bit lane j+1 sees next
    logic [LANES-1:0]   lane_code;

    always_ff @(posedge clk) begin
        b_step <= a_step && !rst;
        b_samp <= a_samp && !rst;
        b_gap <= a_gap && !rst;
        b_clr <= a_clr && !rst;
        b_chunk <= chunk - 4'd1;               // in S_GAP: the millisecond just finished
        b_sel <= a_sel;
        b_ph <= phase[31:29];
        c_step <= b_step && !rst;
        c_samp <= b_samp && !rst;
        c_gap <= b_gap && !rst;
        c_clr <= (b_gap || b_clr) && !rst;
        c_chunk <= b_chunk;
        c_code <= code_q;
        c_y_i <= {{13{yi[2]}}, yi};
        c_y_q <= {{13{yq[2]}}, yq};
        c_n_i <= -{{13{yi[2]}}, yi};
        c_n_q <= -{{13{yq[2]}}, yq};
        if (c_step) sr <= {sr[LANES-2:0], c_code};
    end
    assign lane_code = {sr[LANES-2:0], c_code};

    // lane j: accumulators for code phase k0 + j (cleared with the
    // flip-flops' synchronous reset), and a shadow copy of the last complete
    // millisecond that the dump unit reads through a multiplexer
    logic [LANES*16-1:0] sh_i_flat, sh_q_flat;
    genvar j;
    generate
        for (j = 0; j < LANES; j++) begin : g_lane
            logic signed [15:0] ai, aq, si, sq;
            always_ff @(posedge clk) begin
                if (c_clr) begin
                    ai <= 16'sd0;
                    aq <= 16'sd0;
                end else if (c_samp) begin
                    ai <= ai + (lane_code[j] ? c_n_i : c_y_i);
                    aq <= aq + (lane_code[j] ? c_n_q : c_y_q);
                end
                if (c_gap) begin
                    si <= ai;
                    sq <= aq;
                end
            end
            assign sh_i_flat[j*16 +: 16] = si;
            assign sh_q_flat[j*16 +: 16] = sq;
        end
    endgenerate

    // ------------------------------------------------------- dump unit
    // After each gap: LANES cycles, one lane per cycle: power = I^2 + Q^2,
    // written (first millisecond) or added into result[k0 + lane].
    localparam int LW = $clog2(LANES);
    logic                dump_busy;
    logic [3:0]          dump_chunk;
    logic [15:0]         dump_j;
    logic [AW:0]         dump_k;
    logic                d1_valid, d1_first;
    logic [AW-1:0]       d1_addr;
    logic [31:0]         d1_p;
    logic signed [15:0]  di, dq;
    logic signed [31:0]  pi, pq;

    assign dump_k = {1'b0, k0} + dump_j[AW:0];
    assign dump_raddr = dump_k < SPM_W ? dump_k[AW-1:0] : '0;
    assign di = sh_i_flat[dump_j[LW-1:0]*16 +: 16];
    assign dq = sh_q_flat[dump_j[LW-1:0]*16 +: 16];
    assign pi = di * di;
    assign pq = dq * dq;

    always_ff @(posedge clk) begin
        if (rst) begin
            dump_busy <= 1'b0;
            d1_valid <= 1'b0;
        end else begin
            d1_valid <= dump_busy && dump_k < SPM_W;
            d1_first <= dump_chunk == 4'd0;
            d1_addr <= dump_raddr;
            d1_p <= pi + pq;
            if (c_gap) begin
                dump_busy <= 1'b1;
                dump_j <= 16'd0;
                dump_chunk <= c_chunk;
            end else if (dump_busy) begin
                dump_j <= dump_j + 16'd1;
                if (dump_j == LANES_M1) dump_busy <= 1'b0;
            end
        end
    end

    always_ff @(posedge clk)
        if (d1_valid) res_mem[d1_addr] <= d1_first ? d1_p : res_q + d1_p;

    // ------------------------------------------------------- control
    // code address that primes a pass at code phase k: (-k - (LANES-1)) mod SPM,
    // for this pass (k0) and the next one (k0 + LANES)
    logic [AW+1:0] ca_tmp, ca_tmp_next;
    logic [AW:0]   ca_init, ca_init_next;
    assign ca_tmp = SPM_W2 - {2'b0, k0} - LANES_M1_W2;
    assign ca_init = ca_tmp[AW+1] ? ca_tmp[AW:0] + SPM_W : ca_tmp[AW:0];
    assign ca_tmp_next = SPM_W2 - {2'b0, k0} - LANES_W2 - LANES_M1_W2;
    assign ca_init_next = ca_tmp_next[AW+1] ? ca_tmp_next[AW:0] + SPM_W : ca_tmp_next[AW:0];

    logic bad_cfg;
    assign bad_cfg = prn == 6'd0 || prn > 6'd32 || nch == 4'd0 || nch > CHMAX_4;

    always_ff @(posedge clk) begin
        if (rst) begin
            state <= S_IDLE;
            done <= 1'b0;
            err <= 1'b0;
            cycles <= 32'd0;
            jobs <= 32'd0;
            gen_init <= 1'b0;
        end else begin
            gen_init <= 1'b0;
            if (busy) cycles <= cycles + 32'd1;
            case (state)
                S_IDLE: if (start) begin
                    done <= 1'b0;
                    err <= 1'b0;
                    cycles <= 32'd1;
                    if (bad_cfg) begin
                        done <= 1'b1;
                        err <= 1'b1;
                    end else begin
                        state <= S_GEN;
                        gen_m <= '0;
                        gen_acc <= '0;
                        gen_init <= 1'b1;
                        k0 <= '0;
                    end
                end
                S_GEN: if (!gen_init) begin
                    gen_acc <= gen_step ? gen_next - SPM_W : gen_next;
                    gen_m <= gen_m + 1'b1;
                    if (gen_m == SPM_M1) begin
                        state <= S_PRIME;
                        ca <= ca_init[AW-1:0];
                        prime_cnt <= 16'd0;
                    end
                end
                S_PRIME: begin
                    ca <= ca == SPM_M1 ? '0 : ca + 1'b1;
                    prime_cnt <= prime_cnt + 16'd1;
                    if (prime_cnt == LANES_M2) begin
                        state <= S_STREAM;
                        n <= '0;
                        in_chunk <= '0;
                        chunk <= 4'd0;
                        phase <= 32'd0;
                    end
                end
                S_STREAM: begin
                    ca <= ca == SPM_M1 ? '0 : ca + 1'b1;
                    n <= n + 1'b1;
                    phase <= phase + freq;
                    if (in_chunk == SPM_M1) begin
                        in_chunk <= '0;
                        chunk <= chunk + 4'd1;
                        state <= S_GAP;
                    end else begin
                        in_chunk <= in_chunk + 1'b1;
                    end
                end
                S_GAP: state <= chunk == nch ? S_WAIT : S_STREAM;
                S_WAIT: if (!b_step && !c_step && !b_gap && !c_gap && !dump_busy && !d1_valid) begin
                    if ({1'b0, k0} + LANES_W >= SPM_W) begin
                        state <= S_IDLE;
                        done <= 1'b1;
                        jobs <= jobs + 32'd1;
                    end else begin
                        k0 <= k0 + LANES_A;
                        state <= S_PRIME;
                        ca <= ca_init_next[AW-1:0];
                        prime_cnt <= 16'd0;
                    end
                end
                default: state <= S_IDLE;
            endcase
        end
    end

    logic unused;
    assign unused = &{1'b0, io_addr[1:0], b_bits[31:2], sr[LANES-1], ca_init[AW], ca_init_next[AW]};
endmodule
