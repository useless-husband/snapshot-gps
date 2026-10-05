/* The correlator accelerator (hw/accel/snap_corr.sv) as seen from the core.
 * Each 32-bit word of the accelerator sits on its own 16-byte line (see
 * hw/soc/soc.sv). */
#ifndef ACCEL_H
#define ACCEL_H

#include <stdint.h>

#define ACC_BASE 0x20000000u
#define ACC_WORD(i) (*(volatile uint32_t *)(ACC_BASE + 16u * (uint32_t)(i)))
#define ACC_CTRL ACC_WORD(0)            /* W: 1 = start; R: busy | done << 1 | error << 2 */
#define ACC_PRN ACC_WORD(1)
#define ACC_FREQ ACC_WORD(2)            /* carrier NCO word: round(f / fs * 2^32) */
#define ACC_NCHUNKS ACC_WORD(3)
#define ACC_CYCLES ACC_WORD(4)          /* duration of the last job */
#define ACC_INFO ACC_WORD(5)            /* LANES << 16 | samples per millisecond */
#define ACC_JOBS ACC_WORD(6)
#define ACC_RESULT(k) ACC_WORD(0x4000u + (uint32_t)(k))
#define ACC_SAMPLE(w) ACC_WORD(0x8000u + (uint32_t)(w))

#define ACC_DONE 2u
#define ACC_ERROR 4u

#endif
