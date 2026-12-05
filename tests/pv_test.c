#include "udsp_test.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "base/fft.h"
#include "offline/elem.h"
#include "offline/pv.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define RATE 48000

/* y (ylen frames, ch channels) from x read at speed `rate` -- frame j at
 * its centre over the rate (a stretch by 1 / rate) */
static float *run(const UDSP_PV *pv, const float *x, size_t n, double rate,
                  size_t ylen) {
  const size_t frames = udsp_pv_frames(pv, ylen);
  double *pos = malloc(frames * sizeof(double));
  for (size_t j = 0; j < frames; j++) {
    pos[j] = udsp_pv_centre(pv, j) * rate;
  }
  float *y = malloc(ylen * pv->channels * sizeof(float));
  float *s = malloc(udsp_pv_scratch(pv, ylen) * sizeof(float));
  udsp_pv_run(pv, x, n, pos, y, ylen, s);
  free(s);
  free(pos);
  return y;
}

static double rms(const float *x, size_t stride, size_t from, size_t to) {
  double s = 0.0;
  for (size_t i = from; i < to; i++) {
    s += (double)x[i * stride] * x[i * stride];
  }
  return sqrt(s / (double)(to - from));
}

static double freq(const float *x, size_t from, size_t to) {
  size_t first = 0, last = 0, count = 0;
  for (size_t i = from + 1; i < to; i++) {
    if (x[i - 1] < 0.0f && x[i] >= 0.0f) {
      first = count ? first : i;
      last = i;
      count++;
    }
  }
  return count > 1 ? (double)(count - 1) * RATE / (double)(last - first) : 0;
}

/* elem.h's log and exp against known values */
static void test_elem(void) {
  const double l2 = udsp_elem_ln(2.0), l10 = udsp_elem_ln(10.0);
  const double e1 = udsp_elem_exp(1.0), em = udsp_elem_exp(-3.5);
  UDSP_TEST_ASSERT(fabs(l2 - 0.69314718055994531) < 1e-15 &&
                       fabs(l10 - 2.30258509299404568) < 1e-14 &&
                       fabs(e1 - 2.71828182845904524) < 1e-15 &&
                       fabs(em - 0.03019738342231850) < 1e-16 &&
                       fabs(udsp_elem_exp(udsp_elem_ln(1234.5)) - 1234.5) <
                           1e-10,
                   "ln 2, ln 10, e, e^-3.5, exp(ln x): to 1e-14");
}

/* read at its own speed it gives the input back */
static void test_identity(void) {
  enum { N = RATE / 2 };
  float *x = malloc(N * sizeof(float));
  for (int i = 0; i < N; i++) {
    x[i] = 0.5f * (float)sin(2.0 * M_PI * 440.0 * i / RATE) +
           0.2f * (float)sin(2.0 * M_PI * 3100.0 * i / RATE);
  }
  const UDSP_PV pv = {.win = 1024, .channels = 1};
  float *y = run(&pv, x, N, 1.0, N);
  double err = 0.0;
  for (int i = 0; i < N; i++) {
    err = fmax(err, fabs((double)y[i] - x[i]));
  }
  UDSP_TEST_ASSERT(err < 1e-4, "read at speed 1: the input back (%.2g)", err);
  free(y);
  free(x);
}

/* a sine read at other speeds: its pitch and level kept */
static void test_speeds(void) {
  enum { N = RATE };
  float *x = malloc(N * sizeof(float));
  for (int i = 0; i < N; i++) {
    x[i] = 0.5f * (float)sin(2.0 * M_PI * 440.0 * i / RATE);
  }
  static const double S[] = {0.5, 0.75, 1.3, 2.0};
  const UDSP_PV pv = {.win = 1024, .channels = 1};
  for (size_t t = 0; t < sizeof S / sizeof *S; t++) {
    const size_t m = (size_t)(N / S[t]);
    float *y = run(&pv, x, N, S[t], m);
    const double hz = freq(y, m / 4, 3 * m / 4);
    const double lv = rms(y, 1, m / 4, 3 * m / 4) / (0.5 / sqrt(2.0));
    UDSP_TEST_ASSERT(fabs(hz / 440.0 - 1.0) < 0.002 &&
                         fabs(20.0 * log10(lv)) < 0.5,
                     "speed %.2f: 440 Hz kept (%.2f), its level (%.2f dB)",
                     S[t], hz, 20.0 * log10(lv));
    free(y);
  }
  free(x);
}

/* a chord on two channels, the right a little late: stretched, it's
 * still the left that late (the channels' phases locked) */
static void test_stereo(void) {
  enum { N = RATE, LAG = 7 };
  float *x = malloc(2 * N * sizeof(float));
  for (int i = 0; i < N; i++) {
    const double a = 0.3 * sin(2.0 * M_PI * 330.0 * i / RATE) +
                     0.2 * sin(2.0 * M_PI * 1250.0 * i / RATE) +
                     0.1 * sin(2.0 * M_PI * 4100.0 * i / RATE);
    const int k = i - LAG;
    const double b = k < 0 ? 0.0
                           : 0.3 * sin(2.0 * M_PI * 330.0 * k / RATE) +
                                 0.2 * sin(2.0 * M_PI * 1250.0 * k / RATE) +
                                 0.1 * sin(2.0 * M_PI * 4100.0 * k / RATE);
    x[2 * i] = (float)a;
    x[2 * i + 1] = (float)b;
  }
  const UDSP_PV pv = {.win = 1024, .channels = 2};
  const size_t m = (size_t)(N * 1.6);
  float *y = run(&pv, x, N, 1.0 / 1.6, m);
  double lr = 0.0, ll = 0.0, rr = 0.0;
  for (size_t i = m / 4; i < 3 * m / 4; i++) {
    const double l = y[2 * i], r = y[2 * (i + LAG) + 1];
    lr += l * r;
    ll += l * l;
    rr += r * r;
  }
  const double corr = lr / sqrt(ll * rr);
  UDSP_TEST_ASSERT(corr > 0.999,
                   "stereo x1.6: the right still the left %d frames late "
                   "(correlation %.5f)",
                   LAG, corr);
  free(y);
  free(x);
}

/* clicks over a tone, stretched by two: with transients each click
 * comes out once, as it went in -- its peak kept, as narrow -- instead of
 * smeared over copies a hop apart. Each click's peak (within a window
 * either side of where it belongs) and its frames over 0.1 there (twice
 * the tone under it) */
static void click_shape(const float *y, size_t m, size_t every, double *peak,
                        double *width) {
  *peak = 1.0;
  *width = 0.0;
  int count = 0;
  for (size_t c = every; c + every < m; c += every) {
    double p = 0.0;
    size_t wide = 0;
    for (size_t i = c - 1500; i < c + 1500; i++) {
      p = fmax(p, fabs((double)y[i]));
      wide += fabs((double)y[i]) > 0.1;
    }
    *peak = fmin(*peak, p);
    *width += (double)wide;
    count++;
  }
  *width /= count;
}

static void test_transients(void) {
  enum { N = RATE * 2, EVERY = RATE / 4 };
  float *x = calloc(N, sizeof(float));
  for (int i = 0; i < N; i++) {
    x[i] = 0.05f * (float)sin(2.0 * M_PI * 220.0 * i / RATE);
  }
  for (int c = EVERY; c < N; c += EVERY) {
    for (int i = 0; i < 64; i++) {
      x[c + i] += 0.8f * (float)exp(-i / 12.0) * (i & 1 ? -1.0f : 1.0f);
    }
  }
  UDSP_PV pv = {.win = 1024, .channels = 1};
  float *plain = run(&pv, x, N, 0.5, 2 * N);
  pv.transients = 1;
  float *kept = run(&pv, x, N, 0.5, 2 * N);
  double pa, wa, pb, wb;
  click_shape(plain, 2 * N, 2 * EVERY, &pa, &wa);
  click_shape(kept, 2 * N, 2 * EVERY, &pb, &wb);
  UDSP_TEST_ASSERT(pb > 0.75 && wb < 0.5 * wa,
                   "clicks x2 with transients: each once, its peak kept "
                   "(%.2f; without %.2f), %.0f frames wide (without %.0f)",
                   pb, pa, wb, wa);
  free(kept);
  free(plain);
  free(x);
}

/* the band energy of x around hz (+-10 %), from one long transform */
static double band(const float *x, size_t n, double lo, double hi) {
  const size_t len = 16384;
  float *table = malloc(UDSP_FFT_TABLE_FLOATS(len) * sizeof(float));
  float *re = malloc((len / 2 + 1) * sizeof(float));
  float *im = malloc((len / 2 + 1) * sizeof(float));
  udsp_fft_table(table, len);
  float *in = calloc(len, sizeof(float));
  memcpy(in, x + (n - len) / 2, len * sizeof(float));
  udsp_fft_real(in, re, im, len, table);
  double e = 0.0;
  for (size_t k = (size_t)(lo * len / RATE); k <= (size_t)(hi * len / RATE);
       k++) {
    e += (double)re[k] * re[k] + (double)im[k] * im[k];
  }
  free(in);
  free(im);
  free(re);
  free(table);
  return e;
}

/* a buzz through a resonance at 1 kHz, an octave up (stretched by two,
 * then every other frame): its resonance moves to 2 kHz unless its
 * formants are kept */
static void test_formants(void) {
  enum { N = RATE * 2 };
  float *x = malloc(N * sizeof(float));
  /* a 110 Hz saw through a two-pole resonator at 1 kHz */
  const double r = 0.995, th = 2.0 * M_PI * 1000.0 / RATE;
  double y1 = 0.0, y2 = 0.0;
  for (int i = 0; i < N; i++) {
    const double saw = fmod(i * 110.0 / RATE, 1.0) - 0.5;
    const double v = saw + 2.0 * r * cos(th) * y1 - r * r * y2;
    y2 = y1;
    y1 = v;
    x[i] = (float)(v * 0.01);
  }
  UDSP_PV pv = {.win = 2048, .channels = 1, .lifter = 72};
  float *y[2];
  double ratio[2];
  for (int k = 0; k < 2; k++) {
    pv.formant = k ? 2.0 : 1.0;
    float *s = run(&pv, x, N, 0.5, 2 * N);
    y[k] = malloc(N * sizeof(float));
    for (int i = 0; i < N; i++) {
      y[k][i] = s[2 * i];
    }
    free(s);
    ratio[k] = band(y[k], N, 900.0, 1100.0) / band(y[k], N, 1800.0, 2200.0);
  }
  UDSP_TEST_ASSERT(ratio[0] < 0.5 && ratio[1] > 2.0,
                   "an octave up: the resonance at 2 kHz as it is (1k / 2k "
                   "%.2f), at 1 kHz with its formants kept (%.2f)",
                   ratio[0], ratio[1]);
  free(y[0]);
  free(y[1]);
  free(x);
}

int main(void) {
  printf("pv_test\n");
  test_elem();
  test_identity();
  test_speeds();
  test_stereo();
  test_transients();
  test_formants();
  return udsp_test_summary();
}
