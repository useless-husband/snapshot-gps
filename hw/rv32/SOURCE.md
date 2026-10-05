# Copied from rv32-pipeline

The CPU in this SoC is the owner's own RV32IM core with its optional
floating-point unit (F and D extensions, parameter `FPU`), copied unmodified from
[github.com/useless-husband/rv32-pipeline](https://github.com/useless-husband/rv32-pipeline)
(MIT License, copyright useless-husband) at commit
`dcf1080d275f813102d8f979ea03643a07f6f90e`:

* `rtl/` - the 5-stage pipelined core (`core_pipe`) with its branch predictor,
  instruction and data caches, iterative divider and bus arbiter, and the
  floating-point unit (`fpu.sv`, `fp_*.sv`; only instantiated when the
  core's parameter `FPU` is 1) (`rtl/` in the source repository);
* `sim/mem_model.sv` - the latency-configurable simulation memory
  (`rtl/sim/` there);
* `runtime/` - the bare-metal start-up code, linker script, console runtime
  and platform constants (`sw/runtime/` and `model/rv_platform.h` there).

Nothing here is edited; everything specific to this project lives in
`hw/accel`, `hw/soc` and `fw`. `make check-rv32` recomputes the SHA-256 of
each file and compares it with the list below.

```
8f0738202ca1bb4d9958ab255e62e4f63ad452601cb9660a67f346fe228392ce  rtl/alu.sv
d2198cf41c1acaafd6ce00b1ee878d36d85476c781a48f71256f570e410806d0  rtl/bpred.sv
663cd662af133a85e04829bb435578d2a73749f737420e3093ccf70a43ca5aff  rtl/core_pipe.sv
2a21f6b5cebafb619e32e89401c4c122123a5c3f4408b41efd6bd12a21b02970  rtl/csr_file.sv
3e1b46b3c58498d833cd333448d653b1cdb0baa921307f4bae7bf900db07dab7  rtl/dcache.sv
196021f80ff3fc68f8331e77bf8de68f04a5031278426c1e7db5092dc74d6c2f  rtl/decoder.sv
73743e04f8239a9f64b59288441c3c5a664f97c5269fe88165f627773fc7d36d  rtl/divider.sv
16bf7f8440d29163be02462d1d4121df5a7cf38879b09c203c4c18a2b9950479  rtl/fp_decoder.sv
c1c52fc886bda7df4e79539af71857f45e36137efdc55469a650fa4db7f9d1dc  rtl/fp_denorm.sv
898df9cfacec6c26c77107eafa3b49256e7bbc7aa75143bf369cce1c084538cc  rtl/fp_divsqrt.sv
0311d0dab7b9ea9cf9bba68faa3d16961f9a9b36a69653de7799a051c8037faf  rtl/fp_ds_step.sv
8e093d1241fbb66d6da3300b79d580b75ab7d4c3803e89f01350842348dc0f34  rtl/fp_f2i.sv
79549282c4d914f67eabbccda0f9ec15afde9c94daacb4118f6149b290cea306  rtl/fp_fma.sv
2052edf5764d7338cc00e286041b801f1614ff11f61ff0c4c5994cc9b380c60a  rtl/fp_misc.sv
45bf82571e9552bbf02ff4203e5c54497fbee28c4876ceb55a1642971dd83336  rtl/fp_regfile.sv
92aca6dcbe5257322f9cb17043ab5cf32652cd4483cabc3ade0c2ea71ab5272f  rtl/fp_round.sv
2876a83fb3b3121acc75e8bdf3187b771a62d208e6c0e05aac5f088aeef505b6  rtl/fp_roundup.sv
463bf80ab8e7681be795fbf80e33d3bb56483e669fe1d6f1ed40cdaf00c7f840  rtl/fp_unpack.sv
6bbddc02e71250062553b3bb259bad4609ef878dccd5560433b5fada434705a4  rtl/fpu.sv
df8d858d1ea18a34e42db9a7199a1615f529db0379a866bb4195e1aa756f1035  rtl/icache.sv
eca4d0c49eed0d7f96ec9df4143661b6fed93988437e10cf05539276a60487fb  rtl/lsu_align.sv
7cd6c42a12443c01995b90a7934132eb9410c8b7eed9d8ccd924b074c9b10c18  rtl/mem_arbiter.sv
6199bc5a06ab27898668f1e5b1fdc4a93d03f08ae9fb498988d04181407db8b7  rtl/regfile.sv
159efc833ec01ff115a624960bee48531922eeed6593d949fb26b90fd92b7f53  rtl/rv_defs.svh
adb0606eed449d02c4658a511f361257dd554d7e1bdd86d683e7894f2c4831ea  sim/mem_model.sv
be8237db471d63455489a105275ece37c4d34d544437f16ef7eb39a141cd3565  runtime/crt0.S
e4ea3c784d50f9d26ec9924420160a26076df494404fa84f9cf7957a4287f8d8  runtime/link.ld
0c9b81e86cb809a119bcf3fb54a17bf1ad9ef1e43bbf8be33d6f20a11dea9014  runtime/rt.c
726f6fcf74164023a2d70aea956185d03c419ac838078158a6ef1b89865638c8  runtime/rt.h
be31bebe41e3bb9fd5c9a0f95f44571ae616a12eba3d1171ce6b8076b2b10fdb  runtime/rv_platform.h
```
