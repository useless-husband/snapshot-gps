# Copied from rv32-pipeline

The CPU in this SoC is the owner's own RV32IM core, copied unmodified from
[github.com/useless-husband/rv32-pipeline](https://github.com/useless-husband/rv32-pipeline)
(MIT License, copyright useless-husband) at commit
`b4840455f11d08921632843af40bae3929631800`:

* `rtl/` - the 5-stage pipelined core (`core_pipe`) with its branch predictor,
  instruction and data caches, iterative divider and bus arbiter
  (`rtl/` in the source repository);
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
3b598c50c3416efb56e444193c7d0daf6d73f554c9649c7888ae182bd4c238de  rtl/core_pipe.sv
c73a0cee22ca51afffc5b07097c9833eeb51e5b1fd448db6f56c928e0013af1b  rtl/csr_file.sv
3e1b46b3c58498d833cd333448d653b1cdb0baa921307f4bae7bf900db07dab7  rtl/dcache.sv
282a6b2d217080a365e9bdee92bbbbfd55b8f3435576cf27e9ca6bba754d9eb5  rtl/decoder.sv
73743e04f8239a9f64b59288441c3c5a664f97c5269fe88165f627773fc7d36d  rtl/divider.sv
df8d858d1ea18a34e42db9a7199a1615f529db0379a866bb4195e1aa756f1035  rtl/icache.sv
eca4d0c49eed0d7f96ec9df4143661b6fed93988437e10cf05539276a60487fb  rtl/lsu_align.sv
7cd6c42a12443c01995b90a7934132eb9410c8b7eed9d8ccd924b074c9b10c18  rtl/mem_arbiter.sv
6199bc5a06ab27898668f1e5b1fdc4a93d03f08ae9fb498988d04181407db8b7  rtl/regfile.sv
dfba51a25d6a5dc4ba40d7ddb5c1277d3bc9b2f0383f32d1d1d3724a3f7e1e24  rtl/rv_defs.svh
adb0606eed449d02c4658a511f361257dd554d7e1bdd86d683e7894f2c4831ea  sim/mem_model.sv
e1fdaadc1b17f42e9bd4b75bce0eeded155e8a773febd5c8b8f9d5fcf55c5b6f  runtime/crt0.S
e4ea3c784d50f9d26ec9924420160a26076df494404fa84f9cf7957a4287f8d8  runtime/link.ld
0c9b81e86cb809a119bcf3fb54a17bf1ad9ef1e43bbf8be33d6f20a11dea9014  runtime/rt.c
726f6fcf74164023a2d70aea956185d03c419ac838078158a6ef1b89865638c8  runtime/rt.h
be31bebe41e3bb9fd5c9a0f95f44571ae616a12eba3d1171ce6b8076b2b10fdb  runtime/rv_platform.h
```
