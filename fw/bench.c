/* Cycle cost of the firmware's floating-point building blocks on the
 * simulated core (make fw-bench).  Each line: cycles per call, averaged
 * over a warm loop whose own overhead (the same loop storing x) is measured
 * and subtracted. */
#include <stdint.h>

#include "fmath.h"
#include "gnss.h"
#include "rt.h"

static volatile double sink;
#define N 200

/* each loop runs once to warm the caches, then once measured */
#define LOOP(expr)                                               \
    for (int i = 0; i < N; i++) {                                \
        double x = 0.37 + (double)i * 0.011;                     \
        (void)x;                                                 \
        sink = (expr);                                           \
    }
#define MEASURE(var, expr)                                       \
    do {                                                         \
        LOOP(expr);                                              \
        uint64_t t0_ = rdcycle64();                              \
        LOOP(expr);                                              \
        var = rdcycle64() - t0_;                                 \
    } while (0)
#define TIME(label, expr)                                        \
    do {                                                         \
        uint64_t t_;                                             \
        MEASURE(t_, expr);                                       \
        uint64_t d_ = t_ > base ? (t_ - base) / N : 0;           \
        printf("%-28s %6u cycles\n", label, (unsigned)d_);       \
    } while (0)

int main(void)
{
    uint64_t base;
    MEASURE(base, x);
    volatile double y = 1.234567, z = 7.654321;
    TIME("add (__adddf3)", x + y);
    TIME("multiply (__muldf3)", x * y);
    TIME("divide (__divdf3)", x / z);
    TIME("compare and convert back", (double)(x < y));
    TIME("sqrt", f_sqrt(x));
    TIME("sin", f_sin(x));
    TIME("sincos", ({ double s, c; f_sincos(x, &s, &c); s + c; }));
    TIME("atan2", f_atan2(x, y));
    struct eph e = {.prn = 1, .toe = 367200, .toc = 367200, .sqrt_a = 5153.6, .e = 0.01, .m0 = 1.0,
                    .i0 = 0.96, .omega = 0.5, .omega0 = -2.0, .dn = 4.5e-9, .omega_dot = -8e-9};
    vec3 p, v;
    double ek;
    TIME("orbit (sat_position)", ({ sat_position(&e, 367200 + x, &p, 0, &ek); p.v[0]; }));
    TIME("orbit + velocity", ({ sat_position(&e, 367200 + x, &p, &v, &ek); p.v[0]; }));
    vec3 r = {{4797677.0, 166507.0, 4185458.0}};
    TIME("ecef_to_geodetic", ({ r.v[0] += x; ecef_to_geodetic(r).lat; }));
    return 0;
}
