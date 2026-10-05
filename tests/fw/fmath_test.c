/* Host-side test of fw/fmath.c against the C library.
 *
 * Built natively with -ffp-contract=off, so every + - * / is one IEEE
 * operation with round-to-nearest, exactly what compiler-rt's soft-float
 * does on the RISC-V core: the errors measured here are the firmware's.
 * Random arguments come from a fixed-seed generator (seed printed).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>

#include "../../fw/fmath.h"

static uint64_t state = 0x5eed2013ull;
static double uniform(void)  /* [0, 1) */
{
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return (double)(state >> 11) * 0x1p-53;
}

static int failures;
static void expect(const char *what, double err, double limit)
{
    printf("%-34s max error %.3g (limit %.3g)%s\n", what, err, limit, err <= limit ? "" : "  FAIL");
    if (!(err <= limit))
        failures++;
}

int main(void)
{
    printf("seed 0x5eed2013\n");
    double e_sin = 0, e_cos = 0, e_big = 0, e_atan = 0, e_sqrt = 0, e_sub = 0, e_misc = 0;
    for (int i = 0; i < 2000000; i++) {
        double x = (uniform() - 0.5) * 200.0;           /* orbit angles, |x| < 100 */
        e_sin = fmax(e_sin, fabs(f_sin(x) - sin(x)));
        e_cos = fmax(e_cos, fabs(f_cos(x) - cos(x)));
        double s, c;
        f_sincos(x, &s, &c);
        e_misc = fmax(e_misc, fabs(s - f_sin(x)) + fabs(c - f_cos(x)));
        double big = (uniform() - 0.5) * 2e5;           /* e.g. OMEGA_E * toe and bigger */
        e_big = fmax(e_big, fabs(f_sin(big) - sin(big)) / fmax(1.0, fabs(big) * 0x1p-52));
        double y = (uniform() - 0.5) * pow(10.0, 14.0 * uniform() - 7.0);
        double z = (uniform() - 0.5) * pow(10.0, 14.0 * uniform() - 7.0);
        double a = atan2(y, z);
        e_atan = fmax(e_atan, fabs(f_atan2(y, z) - a) / fmax(fabs(a), 1e-300));
        double q = pow(10.0, 600.0 * uniform() - 300.0);
        e_sqrt = fmax(e_sqrt, fabs(f_sqrt(q) - sqrt(q)) / sqrt(q));
        double sub = uniform() * 0x1p-1030;
        if (sub > 0)
            e_sub = fmax(e_sub, fabs(f_sqrt(sub) - sqrt(sub)) / sqrt(sub));
    }
    expect("sin, |x| < 100 (absolute)", e_sin, 4e-16);
    expect("cos, |x| < 100 (absolute)", e_cos, 4e-16);
    expect("sincos == sin, cos", e_misc, 0.0);
    expect("sin, |x| < 1e5 (absolute)", e_big, 4e-16);
    expect("atan2, 14 decades (relative)", e_atan, 1e-15);
    expect("sqrt, 1e-300..1e300 (relative)", e_sqrt, 2.3e-16);
    expect("sqrt, subnormal (relative)", e_sub, 2.3e-16);
    /* exact functions */
    int bad = 0;
    const double r[] = {2.5, -2.5, 0.49999999999999994, -0.5, 1e300, 3.7, -3.7, 4503599627370495.5};
    for (unsigned i = 0; i < sizeof r / sizeof r[0]; i++) {
        if (f_round(r[i]) != round(r[i])) bad++;
        if (f_floor(r[i]) != floor(r[i])) bad++;
    }
    for (int i = 0; i < 100000; i++) {
        double x = (uniform() - 0.5) * 1e5;
        double m = f_rem_euclid(x, 4000.0);
        double ref = fmod(x, 4000.0);
        if (ref < 0) ref += 4000.0;
        if (m != ref || m < 0 || m >= 4000.0) bad++;
    }
    expect("round, floor, rem_euclid mismatches", bad, 0);
    const double pi = acos(-1.0); /* M_PI is not in strict C11 */
    expect("atan2 axes", fabs(f_atan2(1, 0) - pi / 2) + fabs(f_atan2(-1, -1) + 0.75 * pi) + fabs(f_atan2(0, -1) - pi),
           1e-15);
    printf("%s\n", failures ? "FAIL" : "PASS");
    return failures ? 1 : 0;
}
