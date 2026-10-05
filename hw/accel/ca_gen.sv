// GPS C/A code generator (IS-GPS-200 Figure 3-9): two 10-stage LFSRs, G1
// and G2, with the PRN chosen by two G2 phase-selector taps (Table 3-Ia).
// Bit i of each register is stage i+1.  `chip` is the current chip; `step`
// advances one chip; `init` reloads both registers with all ones.
module ca_gen (
    input  logic       clk,
    input  logic       init,
    input  logic       step,
    input  logic [5:0] prn,      // 1..32
    output logic       chip
);
    logic [9:0] g1, g2;
    logic [3:0] t1, t2;           // tap stage numbers, 1..10

    always_comb begin
        case (prn)
            6'd1:  begin t1 = 4'd2; t2 = 4'd6;  end
            6'd2:  begin t1 = 4'd3; t2 = 4'd7;  end
            6'd3:  begin t1 = 4'd4; t2 = 4'd8;  end
            6'd4:  begin t1 = 4'd5; t2 = 4'd9;  end
            6'd5:  begin t1 = 4'd1; t2 = 4'd9;  end
            6'd6:  begin t1 = 4'd2; t2 = 4'd10; end
            6'd7:  begin t1 = 4'd1; t2 = 4'd8;  end
            6'd8:  begin t1 = 4'd2; t2 = 4'd9;  end
            6'd9:  begin t1 = 4'd3; t2 = 4'd10; end
            6'd10: begin t1 = 4'd2; t2 = 4'd3;  end
            6'd11: begin t1 = 4'd3; t2 = 4'd4;  end
            6'd12: begin t1 = 4'd5; t2 = 4'd6;  end
            6'd13: begin t1 = 4'd6; t2 = 4'd7;  end
            6'd14: begin t1 = 4'd7; t2 = 4'd8;  end
            6'd15: begin t1 = 4'd8; t2 = 4'd9;  end
            6'd16: begin t1 = 4'd9; t2 = 4'd10; end
            6'd17: begin t1 = 4'd1; t2 = 4'd4;  end
            6'd18: begin t1 = 4'd2; t2 = 4'd5;  end
            6'd19: begin t1 = 4'd3; t2 = 4'd6;  end
            6'd20: begin t1 = 4'd4; t2 = 4'd7;  end
            6'd21: begin t1 = 4'd5; t2 = 4'd8;  end
            6'd22: begin t1 = 4'd6; t2 = 4'd9;  end
            6'd23: begin t1 = 4'd1; t2 = 4'd3;  end
            6'd24: begin t1 = 4'd4; t2 = 4'd6;  end
            6'd25: begin t1 = 4'd5; t2 = 4'd7;  end
            6'd26: begin t1 = 4'd6; t2 = 4'd8;  end
            6'd27: begin t1 = 4'd7; t2 = 4'd9;  end
            6'd28: begin t1 = 4'd8; t2 = 4'd10; end
            6'd29: begin t1 = 4'd1; t2 = 4'd6;  end
            6'd30: begin t1 = 4'd2; t2 = 4'd7;  end
            6'd31: begin t1 = 4'd3; t2 = 4'd8;  end
            6'd32: begin t1 = 4'd4; t2 = 4'd9;  end
            default: begin t1 = 4'd1; t2 = 4'd1; end   // taps cancel: G1 only
        endcase
    end

    // stage n is bit n-1; shifting by the stage number keeps every index constant
    logic [10:0] g2x;
    assign g2x = {g2, 1'b0};
    logic tap1, tap2;
    assign tap1 = |(g2x & (11'd1 << t1));
    assign tap2 = |(g2x & (11'd1 << t2));
    assign chip = g1[9] ^ tap1 ^ tap2;

    always_ff @(posedge clk) begin
        if (init) begin
            g1 <= 10'h3ff;
            g2 <= 10'h3ff;
        end else if (step) begin
            g1 <= {g1[8:0], g1[2] ^ g1[9]};
            g2 <= {g2[8:0], g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]};
        end
    end
endmodule
