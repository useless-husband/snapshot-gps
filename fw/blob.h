/* The data blob the host loads next to the program: everything the
 * firmware needs besides the samples.  Written by `firmware_blob` in
 * src/snapshot/blob.rs; the layout here and there must agree (the host
 * writes little-endian 32-bit words, doubles as two words, low word first). */
#ifndef BLOB_H
#define BLOB_H

#include <stdint.h>

#define BLOB_MAGIC 0x53504753u          /* "SGPS" */
#define BLOB_VERSION 1u

/* broadcast ephemeris, in the order of eph_record() */
struct eph {
    double prn, week, toe, toc, af0, af1, af2, tgd, sqrt_a, e, m0, dn, omega0, omega_dot, i0, idot,
        omega, cuc, cus, crc, crs, cic, cis, pad;
};

struct blob {
    uint32_t magic, version, n_eph, n_ms, bins, has_iono;
    double t_first;                     /* coarse GPS time of the first sample, s of week */
    double prior[3];                    /* coarse position, ECEF m */
    double fe_offset;                   /* front-end frequency error, Hz */
    double fs;                          /* sample rate, Hz */
    double bin_hz;                      /* frequency bin spacing */
    double threshold;                   /* CFAR threshold on peak / mean */
    double mask_deg;                    /* elevation mask of the search */
    double max_rms, max_offset, max_dt; /* plausibility limits of the solution */
    double alpha[4], beta[4];           /* Klobuchar coefficients */
    struct eph eph[];
};

_Static_assert(__builtin_offsetof(struct blob, t_first) == 24, "blob layout");
_Static_assert(__builtin_offsetof(struct blob, eph) == 24 + 20 * 8, "blob layout");
_Static_assert(sizeof(struct eph) == 24 * 8, "eph layout");

#endif
