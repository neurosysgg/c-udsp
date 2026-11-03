#include "os.h"

#include <string.h>

#include "base/simd.h"

/* hiir's PolyphaseIir2Designer: 8 coefficients at a transition of 0.0313
 * of the doubled rate, 4 at 0.14 */
static const float COEF[UDSP_OS_STAGES][UDSP_OS_COEFS] = {
    {0.0462761761f, 0.169424325f, 0.332916371f, 0.500246586f, 0.648729628f,
     0.771148382f, 0.871007787f, 0.957684798f},
    {0.0636761356f, 0.236978866f, 0.486229081f, 0.802361914f},
};
static const int N_COEF[UDSP_OS_STAGES] = {8, 4};

void udsp_os_reset(UDSP_OS *o) { memset(o, 0, sizeof *o); }

#if defined(UDSP_HAVE_V4)
/* Both paths of both channels at once: lane 2p + c is path p's channel c,
 * whose allpass m is x[2m + p][c] -- four floats in a row. Each lane the
 * arithmetic path() does (the same bits), the state in registers over the
 * frames. */
typedef struct {
  UDSP_V4 k[UDSP_OS_COEFS / 2], x[UDSP_OS_COEFS / 2], y[UDSP_OS_COEFS / 2];
  int n;
} LANES;

static void lanes_load(LANES *l, const UDSP_OS_CHAIN *ch, int stage) {
  const float *k = COEF[stage];
  l->n = N_COEF[stage] / 2;
  for (int m = 0; m < l->n; m++) {
    l->k[m] = (UDSP_V4){k[2 * m], k[2 * m], k[2 * m + 1], k[2 * m + 1]};
    l->x[m] = udsp_v4load(ch->x[2 * m]);
    l->y[m] = udsp_v4load(ch->y[2 * m]);
  }
}

static void lanes_store(const LANES *l, UDSP_OS_CHAIN *ch) {
  for (int m = 0; m < l->n; m++) {
    udsp_v4store(ch->x[2 * m], l->x[m]);
    udsp_v4store(ch->y[2 * m], l->y[m]);
  }
}

static inline UDSP_V4 lanes_run(LANES *l, int n, UDSP_V4 v) {
  for (int m = 0; m < n; m++) {
    const UDSP_V4 t = (v - l->y[m]) * l->k[m] + l->x[m];
    l->x[m] = v;
    l->y[m] = t;
    v = t;
  }
  return v;
}

void udsp_os_up(UDSP_OS *o, const float *in, float *out, size_t frames,
                unsigned factor) {
  LANES a, b;
  lanes_load(&a, &o->up[0], 0);
  lanes_load(&b, &o->up[1], 1);
  for (size_t i = 0; i < frames; i++) {
    const UDSP_V4 v = {in[2 * i], in[2 * i + 1], in[2 * i], in[2 * i + 1]};
    const UDSP_V4 two = lanes_run(&a, 4, v);
    if (factor == 2) {
      udsp_v4store(out + 4 * i, two);
    } else {
      udsp_v4store(out + 8 * i,
                   lanes_run(&b, 2, UDSP_SHUF4(two, two, 0, 1, 0, 1)));
      udsp_v4store(out + 8 * i + 4,
                   lanes_run(&b, 2, UDSP_SHUF4(two, two, 2, 3, 2, 3)));
    }
  }
  lanes_store(&a, &o->up[0]);
  lanes_store(&b, &o->up[1]);
}

/* two frames halved: path 0 the even one, path 1 the odd one before it,
 * each half their sum */
static inline UDSP_V4 half(LANES *l, int n, float *odd, const float *in) {
  const UDSP_V4 r = lanes_run(l, n, (UDSP_V4){in[0], in[1], odd[0], odd[1]});
  odd[0] = in[2];
  odd[1] = in[3];
  return 0.5f * (r + UDSP_SHUF4(r, r, 2, 3, 0, 1));
}

void udsp_os_down(UDSP_OS *o, const float *in, float *out, size_t frames,
                  unsigned factor) {
  LANES a, b;
  lanes_load(&a, &o->down[0], 0);
  lanes_load(&b, &o->down[1], 1);
  for (size_t i = 0; i < frames; i++) {
    UDSP_V4 h;
    if (factor == 2) {
      h = half(&a, 4, o->odd[0], in + 4 * i);
    } else {
      const UDSP_V4 p = half(&b, 2, o->odd[1], in + 8 * i);
      const UDSP_V4 q = half(&b, 2, o->odd[1], in + 8 * i + 4);
      float two[4] = {p[0], p[1], q[0], q[1]};
      h = half(&a, 4, o->odd[0], two);
    }
    out[2 * i] = h[0];
    out[2 * i + 1] = h[1];
  }
  lanes_store(&a, &o->down[0]);
  lanes_store(&b, &o->down[1]);
}
#else
/* the allpasses of one path (every second, from path) over v */
static float path(UDSP_OS_CHAIN *ch, int stage, int p, int c, float v) {
  const float *k = COEF[stage];
  for (int i = p; i < N_COEF[stage]; i += 2) {
    const float t = (v - ch->y[i][c]) * k[i] + ch->x[i][c];
    ch->x[i][c] = v;
    ch->y[i][c] = t;
    v = t;
  }
  return v;
}

/* one frame doubled at stage s into out[0..3] */
static void up1(UDSP_OS *o, int s, const float *in, float *out) {
  for (int c = 0; c < 2; c++) {
    out[c] = path(&o->up[s], s, 0, c, in[c]);
    out[2 + c] = path(&o->up[s], s, 1, c, in[c]);
  }
}

/* two frames (in[0..3]) halved at stage s */
static void down1(UDSP_OS *o, int s, const float *in, float *out) {
  for (int c = 0; c < 2; c++) {
    const float a = path(&o->down[s], s, 0, c, in[c]);
    const float b = path(&o->down[s], s, 1, c, o->odd[s][c]);
    o->odd[s][c] = in[2 + c];
    out[c] = 0.5f * (a + b);
  }
}

void udsp_os_up(UDSP_OS *o, const float *in, float *out, size_t frames,
                unsigned factor) {
  for (size_t i = 0; i < frames; i++) {
    if (factor == 2) {
      up1(o, 0, in + 2 * i, out + 4 * i);
    } else {
      float two[4];
      up1(o, 0, in + 2 * i, two);
      up1(o, 1, two, out + 8 * i);
      up1(o, 1, two + 2, out + 8 * i + 4);
    }
  }
}

void udsp_os_down(UDSP_OS *o, const float *in, float *out, size_t frames,
                  unsigned factor) {
  for (size_t i = 0; i < frames; i++) {
    if (factor == 2) {
      down1(o, 0, in + 4 * i, out + 2 * i);
    } else {
      float two[4];
      down1(o, 1, in + 8 * i, two);
      down1(o, 1, in + 8 * i + 4, two + 2);
      down1(o, 0, two, out + 2 * i);
    }
  }
}
#endif
