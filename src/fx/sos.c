#include "sos.h"

#include <string.h>

#include "base/simd.h"

void udsp_sos_init(UDSP_SOS *f, const UDSP_SOS_SECTION *sec, int n) {
  memcpy(f->sec, sec, (size_t)n * sizeof *sec);
  f->n = n;
  udsp_sos_reset(f);
}

void udsp_sos_reset(UDSP_SOS *f) { memset(f->s, 0, sizeof f->s); }

/* a section's pass over a channel: the reference, and the narrow targets' */
static void sos_passes(UDSP_SOS *f, float *io, size_t frames) {
  for (int k = 0; k < f->n; k++) {
    const UDSP_SOS_SECTION *q = &f->sec[k];
    for (int c = 0; c < 2; c++) {
      float s1 = f->s[k][c][0], s2 = f->s[k][c][1];
      for (size_t i = 0; i < frames; i++) {
        const float x = io[2 * i + c];
        const float y = q->b0 * x + s1;
        s1 = q->b1 * x - q->a1 * y + s2;
        s2 = q->b2 * x - q->a2 * y;
        io[2 * i + c] = y;
      }
      f->s[k][c][0] = s1;
      f->s[k][c][1] = s2;
    }
  }
}

#if UDSP_W > 1
/* Every section at once, a wavefront: section k's channel c in lane
 * 2k + c, a frame behind section k - 1, whose output a step earlier is
 * its input (the lanes moved up two). Each lane the pass's operations
 * in order, so the same bits; lanes past the cascade have no
 * coefficients (zeros on zeros). */
#define SOS_V ((2 * UDSP_SOS_MAX + UDSP_W - 1) / UDSP_W)

#if defined(__clang__) || __GNUC__ >= 12
#define SOS_SHUF(a, b, ...) __builtin_shufflevector(a, b, __VA_ARGS__)
#else
#define SOS_SHUF(a, b, ...) __builtin_shuffle(a, b, (UDSP_VI){__VA_ARGS__})
#endif

/* the lanes of b moved up two, a's top two below them */
static inline UDSP_VF up2(UDSP_VF a, UDSP_VF b) {
#if UDSP_W == 8
  return SOS_SHUF(a, b, 6, 7, 8, 9, 10, 11, 12, 13);
#else
  return SOS_SHUF(a, b, 2, 3, 4, 5);
#endif
}

static inline void sos_wave(UDSP_SOS *f, float *io, size_t frames,
                            const int nv) {
  UDSP_VF b0[SOS_V] = {0}, b1[SOS_V] = {0}, b2[SOS_V] = {0}, a1[SOS_V] = {0},
          a2[SOS_V] = {0}, s1[SOS_V] = {0}, s2[SOS_V] = {0}, y[SOS_V] = {0};
  UDSP_VI k[SOS_V] = {0};
  for (int g = 0; g < nv; g++) {
    for (int j = 0; j < UDSP_W; j++) {
      const int l = g * UDSP_W + j, sec = l / 2, c = l % 2;
      const int on = sec < f->n;
      const UDSP_SOS_SECTION *q = &f->sec[on ? sec : 0];
      b0[g][j] = on ? q->b0 : 0.0f;
      b1[g][j] = on ? q->b1 : 0.0f;
      b2[g][j] = on ? q->b2 : 0.0f;
      a1[g][j] = on ? q->a1 : 0.0f;
      a2[g][j] = on ? q->a2 : 0.0f;
      s1[g][j] = on ? f->s[sec][c][0] : 0.0f;
      s2[g][j] = on ? f->s[sec][c][1] : 0.0f;
      y[g][j] = 0.0f;
      k[g][j] = sec;
    }
  }
  const int n = (int)frames, last = f->n - 1;
  for (int t = 0; t < n + last; t++) {
    UDSP_VF in = udsp_vsplat(0.0f);
    if (t < n) {
      in[UDSP_W - 2] = io[2 * t];
      in[UDSP_W - 1] = io[2 * t + 1];
    }
    const int edge = t < last || t >= n;
    /* top down: each vector's input is the one below's last output */
    UDSP_UNROLL
    for (int g = nv - 1; g >= 0; g--) {
      const UDSP_VF x = up2(g ? y[g - 1] : in, y[g]);
      const UDSP_VF yy = b0[g] * x + s1[g];
      const UDSP_VF n1 = b1[g] * x - a1[g] * yy + s2[g];
      const UDSP_VF n2 = b2[g] * x - a2[g] * yy;
      if (edge) {
        const UDSP_VI tt = (UDSP_VI){0} + t;
        const UDSP_VI live = (tt >= k[g]) & (tt - k[g] < n);
        s1[g] = udsp_vsel(live, n1, s1[g]);
        s2[g] = udsp_vsel(live, n2, s2[g]);
      } else {
        s1[g] = n1;
        s2[g] = n2;
      }
      y[g] = yy;
    }
    if (t >= last) {
      const int l = 2 * last;
      io[2 * (t - last)] = y[l / UDSP_W][l % UDSP_W];
      io[2 * (t - last) + 1] = y[l / UDSP_W][l % UDSP_W + 1];
    }
  }
  for (int sec = 0; sec < f->n; sec++) {
    for (int c = 0; c < 2; c++) {
      const int l = 2 * sec + c;
      f->s[sec][c][0] = s1[l / UDSP_W][l % UDSP_W];
      f->s[sec][c][1] = s2[l / UDSP_W][l % UDSP_W];
    }
  }
}
#endif

void udsp_sos_stereo(UDSP_SOS *f, float *io, size_t frames) {
#if UDSP_W > 1
  const int nv = (2 * f->n + UDSP_W - 1) / UDSP_W;
  if (f->n >= 2 && frames) {
    if (nv == 1) {
      sos_wave(f, io, frames, 1);
    } else if (nv == 2) {
      sos_wave(f, io, frames, 2);
    }
#if SOS_V > 2
    else if (nv == 3) {
      sos_wave(f, io, frames, 3);
    } else {
      sos_wave(f, io, frames, 4);
    }
#endif
    return;
  }
#endif
  sos_passes(f, io, frames);
}
