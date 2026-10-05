/* Navigation code of the firmware: a port of src/ephem.rs
 * (position_velocity), src/coords.rs, src/atmos.rs (Klobuchar) and
 * src/snapshot/ctn.rs (coarse-time navigation).  Same formulas, iteration
 * counts and order of decisions, so the host and the firmware agree to well
 * under a millimetre (checked by `make soc-test`). */
#ifndef GNSS_H
#define GNSS_H

#include "blob.h"

typedef struct {
    double v[3];
} vec3;

typedef struct {
    double lat, lon, h;
} geodetic;

struct ctn_cfg {
    int has_iono;
    double alpha[4], beta[4];
    int tropo;
    double max_rms, max_offset, max_dt;
    int max_drop;
};

struct sat_geom {
    double t_sv, range, range_rate, atm, clk, el, az;
    vec3 los;
};

struct rx_frame {
    vec3 p;
    geodetic geo;
    double enu[3][3];
    int near_ground;
};

struct code_obs {
    int prn;
    double phi;       /* satellite time at the epoch, modulo 1 ms, s */
    double metric;
};

#define MAX_SATS 16

struct ctn_fix {
    vec3 pos;
    double bias, dt, rms, hdop;
    int n, iterations, ok;
    int prns[MAX_SATS];
    int dropped[2], n_dropped;
};

void sat_position(const struct eph *e, double t, vec3 *pos, vec3 *vel, double *ecc_anomaly);
geodetic ecef_to_geodetic(vec3 r);
void rx_frame_init(struct rx_frame *f, vec3 p);
void sat_geom(const struct eph *e, const struct rx_frame *rx, double t, const struct ctn_cfg *cfg,
              struct sat_geom *g);
/* returns 1 and fills *fix if a solution was computed (fix->ok says whether
 * it passed the checks), 0 if there were too few satellites or it diverged */
int ctn_solve(const struct code_obs *obs, const struct eph *const *ephs, int n, double t_c, vec3 prior,
              const struct ctn_cfg *cfg, struct ctn_fix *fix);

extern unsigned long ctn_sat_geom_calls;

#endif
