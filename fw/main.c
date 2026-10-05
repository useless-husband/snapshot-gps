/* Snapshot GPS firmware: one position fix from one snapshot, on the
 * rv32-pipeline core with the correlator accelerator.
 *
 * The host places a data blob (fw/blob.h) at BLOB_ADDR and the one-bit
 * samples at SAMPLES_ADDR in RAM.  The firmware
 *   1. copies the samples into the accelerator's sample memory (in a real
 *      receiver the front end's capture logic would write it directly),
 *   2. predicts the visible satellites and their Doppler from the
 *      ephemerides, the coarse time and the coarse position,
 *   3. runs one accelerator job per satellite and frequency bin and finds
 *      the correlation peak, its strength and its sub-sample position,
 *   4. solves coarse-time navigation,
 * and prints everything in a line format that `snapshot-gps soc-check`
 * compares with the host's own pipeline (src/snapshot/mod.rs: process).
 */
#include <stdint.h>

#include "accel.h"
#include "blob.h"
#include "fmath.h"
#include "gnss.h"
#include "rt.h"

#define BLOB_ADDR 0x80010000u
#define SAMPLES_ADDR 0x80014000u
#define C_LIGHT 299792458.0
#define F_L1 1575.42e6

/* ------------------------------------------------------------- printing */
static void put_u64(uint64_t v)
{
    char buf[24];
    int n = 0;
    do {
        buf[n++] = (char)('0' + v % 10);
        v /= 10;
    } while (v);
    while (n)
        putchar(buf[--n]);
}

static void put_i64(int64_t v)
{
    if (v < 0) {
        putchar('-');
        put_u64((uint64_t)(-(v + 1)) + 1);
    } else {
        put_u64((uint64_t)v);
    }
}

/* a double as an integer in units of 10^-decimals, e.g. metres -> um */
static void put_fixed(double v, int decimals)
{
    double s = 1.0;
    for (int i = 0; i < decimals; i++)
        s *= 10.0;
    put_i64((int64_t)f_round(v * s));
}

static void put_str(const char *s)
{
    while (*s)
        putchar(*s++);
}

/* ------------------------------------------------------- acquisition */
struct cand {
    int prn;
    const struct eph *e;
    double el, doppler;
};

struct det {
    int prn, detected, peak;
    double freq, metric, code_phase;
};

static uint32_t nco_word(double f, double fs)
{
    return (uint32_t)(int64_t)f_round(f / fs * 4294967296.0);
}

/* acquire::interpolate */
static double interpolate(double pm, double p0, double pp)
{
    double am = f_sqrt(pm), a0 = f_sqrt(p0), ap = f_sqrt(pp);
    double den = a0 - (am < ap ? am : ap);
    if (den <= 0.0)
        return 0.0;
    double d = (ap - am) / (2.0 * den);
    if (d < -0.5)
        d = -0.5;
    if (d > 0.5)
        d = 0.5;
    return d;
}

static uint64_t accel_cycles;

/* acquire::acquire_prn on the accelerator */
static void acquire_prn(const struct blob *bl, int spm, int prn, double centre, struct det *d)
{
    double half = ((double)bl->bins - 1.0) / 2.0;
    int have = 0;
    uint32_t best_v = 0, best_pm = 0, best_pp = 0;
    uint64_t best_sum = 0;
    int best_k = 0;
    double best_f = 0.0;
    for (uint32_t bin = 0; bin < bl->bins; bin++) {
        double f = centre + ((double)bin - half) * bl->bin_hz;
        uint32_t w = nco_word(f, bl->fs);
        ACC_PRN = (uint32_t)prn;
        ACC_FREQ = w;
        ACC_NCHUNKS = bl->n_ms;
        ACC_CTRL = 1;
        uint32_t st;
        while (!((st = ACC_CTRL) & ACC_DONE))
            ;
        if (st & ACC_ERROR) {
            put_str("error: the accelerator rejected the job\n");
            exit(4);
        }
        uint32_t cyc = ACC_CYCLES;
        accel_cycles += cyc;
        /* peak (first maximum), sum and an FNV-1a hash of all powers */
        uint32_t v = 0, h = 2166136261u;
        uint64_t sum = 0;
        int k = 0;
        for (int i = 0; i < spm; i++) {
            uint32_t p = ACC_RESULT(i);
            sum += p;
            if (i == 0 || p > v) {
                v = p;
                k = i;
            }
            for (int b = 0; b < 4; b++)
                h = (h ^ ((p >> (8 * b)) & 0xffu)) * 16777619u;
        }
        put_str("job ");
        put_u64((uint64_t)prn);
        putchar(' ');
        put_u64(bin);
        putchar(' ');
        put_u64(w);
        putchar(' ');
        put_u64((uint64_t)k);
        putchar(' ');
        put_u64(v);
        putchar(' ');
        put_u64(sum);
        putchar(' ');
        put_u64(h);
        putchar(' ');
        put_u64(cyc);
        putchar('\n');
        if (!have || v > best_v) {
            have = 1;
            best_v = v;
            best_k = k;
            best_sum = sum;
            best_f = f;
            best_pm = ACC_RESULT((k + spm - 1) % spm);
            best_pp = ACC_RESULT((k + 1) % spm);
        }
    }
    double mean = (double)best_sum / (double)spm;
    d->prn = prn;
    d->freq = best_f;
    d->peak = best_k;
    d->metric = mean > 0.0 ? (double)best_v / mean : 0.0;
    d->detected = d->metric > bl->threshold;
    d->code_phase = f_rem_euclid((double)best_k + interpolate(best_pm, best_v, best_pp), (double)spm);
}

int main(void)
{
    const struct blob *bl = (const struct blob *)BLOB_ADDR;
    if (bl->magic != BLOB_MAGIC || bl->version != BLOB_VERSION) {
        put_str("error: no data blob\n");
        return 2;
    }
    uint32_t info = ACC_INFO;
    int spm = (int)(info & 0xffffu);
    int lanes = (int)(info >> 16);
    if ((double)spm != f_round(bl->fs / 1000.0) || bl->n_ms < 1 || bl->n_ms > 14 || bl->n_eph > 32) {
        put_str("error: blob does not match the accelerator\n");
        return 3;
    }
    put_str("snapshot-gps firmware: ");
    put_u64(bl->n_ms);
    put_str(" ms, ");
    put_u64((uint64_t)spm);
    put_str(" samples/ms, ");
    put_u64((uint64_t)lanes);
    put_str(" lanes\n");

    uint64_t c0 = rdcycle64();
    /* 1. samples into the accelerator */
    const uint32_t *samples = (const uint32_t *)SAMPLES_ADDR;
    uint32_t words = bl->n_ms * (uint32_t)spm / 16u;
    for (uint32_t w = 0; w < words; w++)
        ACC_SAMPLE(w) = samples[w];
    uint64_t c1 = rdcycle64();

    /* 2. candidates: acquire::candidates (no atmosphere) */
    struct ctn_cfg pred = {0};
    pred.tropo = 0;
    double epoch = (double)spm * ((double)bl->n_ms - 1.0) / 2.0;
    double t_epoch = bl->t_first + epoch / bl->fs;
    vec3 prior = {{bl->prior[0], bl->prior[1], bl->prior[2]}};
    struct rx_frame frame;
    rx_frame_init(&frame, prior);
    struct cand cands[32];
    int nc = 0;
    for (uint32_t i = 0; i < bl->n_eph; i++) {
        struct sat_geom g;
        sat_geom(&bl->eph[i], &frame, t_epoch, &pred, &g);
        double el_deg = g.el * (180.0 / 0x1.921fb54442d18p+1);
        if (el_deg > bl->mask_deg) {
            cands[nc].prn = (int)bl->eph[i].prn;
            cands[nc].e = &bl->eph[i];
            cands[nc].el = el_deg;
            cands[nc].doppler = -g.range_rate * F_L1 / C_LIGHT;
            put_str("cand ");
            put_u64((uint64_t)cands[nc].prn);
            putchar(' ');
            put_fixed(el_deg, 3);
            putchar(' ');
            put_fixed(cands[nc].doppler, 3);
            putchar('\n');
            nc++;
        }
    }
    uint64_t c2 = rdcycle64();

    /* 3. acquisition */
    struct det dets[32];
    struct code_obs obs[MAX_SATS];
    const struct eph *oe[MAX_SATS];
    int no = 0;
    for (int i = 0; i < nc; i++) {
        acquire_prn(bl, spm, cands[i].prn, cands[i].doppler + bl->fe_offset, &dets[i]);
        put_str("det ");
        put_u64((uint64_t)dets[i].prn);
        putchar(' ');
        put_u64((uint64_t)dets[i].detected);
        putchar(' ');
        put_fixed(dets[i].metric, 6);
        putchar(' ');
        put_fixed(dets[i].code_phase, 9);
        putchar(' ');
        put_fixed(dets[i].freq, 3);
        putchar('\n');
        if (dets[i].detected && no < MAX_SATS) {
            /* acquire::to_obs, inserted in order of decreasing metric
             * (stable, like the host's sort) */
            struct code_obs o;
            o.prn = dets[i].prn;
            o.phi = f_rem_euclid(epoch - dets[i].code_phase, (double)spm) / bl->fs;
            o.metric = dets[i].metric;
            int j = no;
            while (j > 0 && obs[j - 1].metric < o.metric) {
                obs[j] = obs[j - 1];
                oe[j] = oe[j - 1];
                j--;
            }
            obs[j] = o;
            oe[j] = cands[i].e;
            no++;
        }
    }
    uint64_t c3 = rdcycle64();

    /* 4. coarse-time navigation */
    struct ctn_cfg cfg;
    cfg.has_iono = (int)bl->has_iono;
    for (int i = 0; i < 4; i++) {
        cfg.alpha[i] = bl->alpha[i];
        cfg.beta[i] = bl->beta[i];
    }
    cfg.tropo = 1;
    cfg.max_rms = bl->max_rms;
    cfg.max_offset = bl->max_offset;
    cfg.max_dt = bl->max_dt;
    cfg.max_drop = 2;
    ctn_sat_geom_calls = 0;
    struct ctn_fix fix;
    int have = ctn_solve(obs, oe, no, t_epoch, prior, &cfg, &fix);
    uint64_t c4 = rdcycle64();
    if (have) {
        geodetic g = ecef_to_geodetic(fix.pos);
        const double deg = 180.0 / 0x1.921fb54442d18p+1;
        put_str("fix ");
        put_u64((uint64_t)fix.ok);
        putchar(' ');
        put_u64((uint64_t)fix.n);
        for (int i = 0; i < 3; i++) {
            putchar(' ');
            put_fixed(fix.pos.v[i], 6);
        }
        putchar(' ');
        put_fixed(fix.bias, 6);
        putchar(' ');
        put_fixed(fix.dt, 9);
        putchar(' ');
        put_fixed(fix.rms, 6);
        putchar(' ');
        put_fixed(fix.hdop, 6);
        putchar(' ');
        put_u64((uint64_t)fix.iterations);
        put_str(" dropped");
        for (int i = 0; i < fix.n_dropped; i++) {
            putchar(' ');
            put_u64((uint64_t)fix.dropped[i]);
        }
        putchar('\n');
        put_str("lla ");
        put_fixed(g.lat * deg, 9);
        putchar(' ');
        put_fixed(g.lon * deg, 9);
        putchar(' ');
        put_fixed(g.h, 3);
        putchar('\n');
    } else {
        put_str("nofix\n");
    }
    put_str("cycles load ");
    put_u64(c1 - c0);
    put_str(" predict ");
    put_u64(c2 - c1);
    put_str(" acquire ");
    put_u64(c3 - c2);
    put_str(" accel ");
    put_u64(accel_cycles);
    put_str(" solve ");
    put_u64(c4 - c3);
    put_str(" total ");
    put_u64(c4 - c0);
    put_str(" geom ");
    put_u64(ctn_sat_geom_calls);
    putchar('\n');
    return 0;
}
