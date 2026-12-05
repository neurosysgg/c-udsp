#ifndef UDSP_ELEM_H
#define UDSP_ELEM_H

#include <math.h>

/* The offline kernels' elementary functions as their own series, not
 * libm's (whose last bits differ between libcs): sine and cosine, atan2,
 * a natural log and an exp. Only IEEE's exact operations underneath
 * (floor, sqrt, frexp, ldexp, fabs), so every build and libc gives the
 * same bits. stretch.c's and pv.c's. */

#define UDSP_ELEM_PI 3.14159265358979323846
#define UDSP_ELEM_TAU (2.0 * UDSP_ELEM_PI)
#define UDSP_ELEM_LN2 0.69314718055994530942

/* sin and cos of x, reduced to [-pi, pi], by their series (fifteen
 * terms: past 1e-16 there) */
static inline void udsp_elem_sin_cos(double x, double *s, double *c) {
  x -= UDSP_ELEM_TAU * floor(x / UDSP_ELEM_TAU + 0.5);
  const double x2 = x * x;
  double ts = x, tc = 1.0, sv = x, cv = 1.0;
  for (int i = 1; i <= 15; i++) {
    ts *= -x2 / (double)((2 * i) * (2 * i + 1));
    tc *= -x2 / (double)((2 * i - 1) * (2 * i));
    sv += ts;
    cv += tc;
  }
  *s = sv;
  *c = cv;
}

/* atan(u) for |u| <= tan(pi / 8), by its series */
static inline double udsp_elem_atan_small(double u) {
  const double u2 = u * u;
  double t = u, a = u;
  for (int k = 1; k <= 24; k++) {
    t *= -u2;
    a += t / (double)(2 * k + 1);
  }
  return a;
}

static inline double udsp_elem_atan2(double y, double x) {
  const double ax = fabs(x), ay = fabs(y);
  if (ax == 0.0 && ay == 0.0) {
    return 0.0;
  }
  const double t = ay > ax ? ax / ay : ay / ax;
  double a =
      t > 0.41421356237309503
          ? UDSP_ELEM_PI / 4 + udsp_elem_atan_small((t - 1.0) / (t + 1.0))
          : udsp_elem_atan_small(t);
  if (ay > ax) {
    a = UDSP_ELEM_PI / 2 - a;
  }
  if (x < 0.0) {
    a = UDSP_ELEM_PI - a;
  }
  return y < 0.0 ? -a : a;
}

/* ln x for x > 0: x = m 2^e, m in [sqrt(1/2), sqrt(2)), ln m by the
 * series of 2 atanh((m - 1) / (m + 1)) (|t| < 0.172: fourteen terms) */
static inline double udsp_elem_ln(double x) {
  int e;
  double m = frexp(x, &e);
  if (m < 0.70710678118654752440) {
    m *= 2.0;
    e--;
  }
  const double t = (m - 1.0) / (m + 1.0), t2 = t * t;
  double p = t, s = t;
  for (int k = 1; k <= 14; k++) {
    p *= t2;
    s += p / (double)(2 * k + 1);
  }
  return 2.0 * s + (double)e * UDSP_ELEM_LN2;
}

/* e^x: 2^k e^r, |r| <= ln2 / 2, e^r by its series (twenty terms); held
 * to [-700, 700] */
static inline double udsp_elem_exp(double x) {
  x = x < -700.0 ? -700.0 : (x > 700.0 ? 700.0 : x);
  const double k = floor(x / UDSP_ELEM_LN2 + 0.5);
  const double r = x - k * UDSP_ELEM_LN2;
  double t = 1.0, s = 1.0;
  for (int i = 1; i <= 20; i++) {
    t *= r / (double)i;
    s += t;
  }
  return ldexp(s, (int)k);
}

#endif
