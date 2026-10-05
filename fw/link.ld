/* Linker script of the firmware: rv32-pipeline's (hw/rv32/runtime/link.ld)
 * with the RAM cut to the 128 KiB the SoC has on chip (hw/soc/soc_fpga.sv).
 * Layout: program from 0x80000000 (below 64 KiB), data blob at 0x80010000,
 * samples at 0x80014000, stack below 0x80020000.  Original comment:
 * Linker script for programs on this platform: 1 MiB of RAM at 0x80000000,
 * the reset PC.  The stack starts at the top of RAM and grows down. */
OUTPUT_ARCH(riscv)
ENTRY(_start)

MEMORY
{
  RAM (rwx) : ORIGIN = 0x80000000, LENGTH = 128K
}

SECTIONS
{
  .text : {
    *(.text.init)
    *(.text .text.*)
  } > RAM
  .rodata : ALIGN(16) {
    *(.rodata .rodata.* .srodata .srodata.*)
  } > RAM
  .data : ALIGN(16) {
    *(.data .data.*)
    __global_pointer$ = . + 0x800;
    *(.sdata .sdata.*)
  } > RAM
  .bss (NOLOAD) : ALIGN(16) {
    __bss_start = .;
    *(.sbss .sbss.* .bss .bss.* COMMON)
    . = ALIGN(16);
    __bss_end = .;
  } > RAM
  _end = .;
  __stack_top = ORIGIN(RAM) + LENGTH(RAM);
  /DISCARD/ : { *(.comment) *(.riscv.attributes) *(.note*) *(.eh_frame*) }
}

/* the program must end below the data blob */
ASSERT(_end <= ORIGIN(RAM) + 64K, "program overlaps the data blob at 0x80010000")
