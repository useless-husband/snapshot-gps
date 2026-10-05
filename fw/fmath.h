/* Double-precision library functions for the FPU-less core (fmath.c). */
#ifndef FMATH_H
#define FMATH_H

double f_fabs(double x);
double f_floor(double x);
double f_round(double x);              /* half away from zero */
double f_rem_euclid(double x, double y);
double f_sqrt(double x);
void f_sincos(double x, double *s, double *c);
double f_sin(double x);
double f_cos(double x);
double f_atan2(double y, double x);

#endif
