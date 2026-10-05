/* Double-precision maths for a core without a floating-point unit.
 *
 * The four basic operations, comparisons and integer conversions on
 * `double` are compiled into calls to compiler-rt's soft-float builtins
 * (fetched at a pinned commit, see the Makefile); they are IEEE 754 with
 * round-to-nearest.  This file adds the few library functions the
 * navigation code needs.  Accuracy targets are a few units in the last
 * place (about 1e-16 relative), far below anything that matters for a
 * position: an orbit evaluated with them differs from the host's libm by
 * well under a micrometre.
 */
#include "fmath.h"

#include <stdint.h>

typedef union {
    double d;
    uint64_t u;
} dbits;

static const double TWO52 = 4503599627370496.0;   /* 2^52: larger doubles are integers */

double f_fabs(double x)
{
    dbits b = {x};
    b.u &= ~(1ull << 63);
    return b.d;
}

/* truncation toward zero for |x| < 2^52 */
static double trunc52(double x)
{
    return (double)(int64_t)x;
}

double f_floor(double x)
{
    if (!(f_fabs(x) < TWO52))
        return x;                      /* already an integer, inf or nan */
    double t = trunc52(x);
    return t > x ? t - 1.0 : t;
}

double f_round(double x)               /* half away from zero */
{
    if (!(f_fabs(x) < TWO52))
        return x;
    double t = trunc52(x);
    double r = x - t;                  /* exact */
    if (r >= 0.5)
        t += 1.0;
    else if (r <= -0.5)
        t -= 1.0;
    return t;
}

double f_rem_euclid(double x, double y) /* y > 0; result in [0, y) */
{
    double r = x - f_floor(x / y) * y;
    if (r < 0.0)
        r += y;
    if (r >= y)
        r -= y;
    return r;
}

double f_sqrt(double x)
{
    if (x == 0.0 || x != x)
        return x;
    if (x < 0.0)
        return (x - x) / (x - x);      /* nan */
    dbits b = {x};
    int e = (int)((b.u >> 52) & 0x7ff) - 1023;
    if (e > 1023)
        return x;                      /* inf */
    /* start within a factor of 2 of the root: 2^floor(e/2) */
    dbits g;
    g.u = (uint64_t)((e >> 1) + 1023) << 52;
    double y = g.d;
    for (int i = 0; i < 7; i++)        /* Newton: error 0.42 -> 0.09 -> 4e-3 -> ... -> 1e-22 */
        y = 0.5 * (y + x / y);
    return y;
}

/* pi/2 in three parts of 33, 33 and 53 bits: k * P1 and k * P2 are exact
 * for |k| < 2^20, so the reduction below is accurate for |x| < 1e6 */
static const double P1 = 0x1.921fb54400000p+0;
static const double P2 = 0x1.0b4611a600000p-34;
static const double P3 = 0x1.3198a2e037073p-69;
static const double TWO_OVER_PI = 0x1.45f306dc9c883p-1;

/* sin and cos of r, |r| <= pi/4, by Taylor series to r^19 and r^20
 * (truncation error < 1e-19) */
static double ksin(double r)
{
    double z = r * r;
    double p = 1.0 / 121645100408832000.0;          /* 1/19! */
    p = p * -z + 1.0 / 355687428096000.0;           /* 1/17! */
    p = p * -z + 1.0 / 1307674368000.0;
    p = p * -z + 1.0 / 6227020800.0;
    p = p * -z + 1.0 / 39916800.0;
    p = p * -z + 1.0 / 362880.0;
    p = p * -z + 1.0 / 5040.0;
    p = p * -z + 1.0 / 120.0;
    p = p * -z + 1.0 / 6.0;
    return r - r * z * p;
}

static double kcos(double r)
{
    double z = r * r;
    double p = 1.0 / 2432902008176640000.0;         /* 1/20! */
    p = p * -z + 1.0 / 6402373705728000.0;          /* 1/18! */
    p = p * -z + 1.0 / 20922789888000.0;
    p = p * -z + 1.0 / 87178291200.0;
    p = p * -z + 1.0 / 479001600.0;
    p = p * -z + 1.0 / 3628800.0;
    p = p * -z + 1.0 / 40320.0;
    p = p * -z + 1.0 / 720.0;
    p = p * -z + 1.0 / 24.0;
    return 1.0 - z * (0.5 - z * p);
}

void f_sincos(double x, double *s, double *c)
{
    double k = f_round(x * TWO_OVER_PI);
    double r = ((x - k * P1) - k * P2) - k * P3;
    double sr = ksin(r), cr = kcos(r);
    switch ((int64_t)k & 3) {
    case 0: *s = sr; *c = cr; break;
    case 1: *s = cr; *c = -sr; break;
    case 2: *s = -sr; *c = -cr; break;
    default: *s = -cr; *c = sr; break;
    }
}

double f_sin(double x)
{
    double s, c;
    f_sincos(x, &s, &c);
    return s;
}

double f_cos(double x)
{
    double s, c;
    f_sincos(x, &s, &c);
    return c;
}

static const double PI = 0x1.921fb54442d18p+1;
static const double PI_2 = 0x1.921fb54442d18p+0;

/* atan(x) for x >= 0: fold to [0, 1], halve the angle twice with
 * atan(x) = 2 atan(x / (1 + sqrt(1 + x^2))) so |x| <= tan(pi/16) = 0.199,
 * then the Taylor series to x^29 (truncation error < 1e-21) */
static double katan(double x)
{
    int inv = x > 1.0;
    if (inv)
        x = 1.0 / x;
    x = x / (1.0 + f_sqrt(1.0 + x * x));
    x = x / (1.0 + f_sqrt(1.0 + x * x));
    double z = x * x;
    double p = 1.0 / 29.0;
    for (int n = 27; n >= 1; n -= 2)
        p = 1.0 / (double)n - z * p;
    double r = 4.0 * x * p;
    return inv ? PI_2 - r : r;
}

double f_atan2(double y, double x)
{
    if (x == 0.0) {
        if (y == 0.0)
            return 0.0;
        return y > 0.0 ? PI_2 : -PI_2;
    }
    double a = katan(f_fabs(y / x));
    if (x > 0.0)
        return y < 0.0 ? -a : a;
    return y < 0.0 ? a - PI : PI - a;
}
