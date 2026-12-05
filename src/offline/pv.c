#include "offline/pv.h"

#include <math.h>
#include <string.h>

#include "base/fft.h"
#include "offline/elem.h"

#define CH_MAX 2

size_t udsp_pv_scratch(const UDSP_PV *pv, size_t ylen) {
  const size_t win = pv->win, bins = win / 2 + 1;
  return UDSP_FFT_TABLE_FLOATS(win) + 4 * win + (8 * CH_MAX + 12) * bins +
         udsp_pv_frames(pv, ylen);
}

size_t udsp_pv_frames(const UDSP_PV *pv, size_t ylen) {
  const size_t hop = pv->win / 4;
  /* centres j hop - win / 2 up to past ylen + win / 2: every output
   * under all four frames that overlap it */
  return (ylen + pv->win) / hop + 1;
}

double udsp_pv_centre(const UDSP_PV *pv, size_t j) {
  return (double)j * (double)pv->win * 0.25 - (double)pv->win * 0.5;
}

/* each bin's peak: the nearest (the lower one on a tie), into own as
 * its index; whether there was one (stretch.c's) */
static int owners(const float *mag, size_t bins, float *own) {
  long last = -1;
  for (size_t k = 0; k < bins; k++) {
    const float m = mag[k];
    const int peak = m > 0.0f && (k < 1 || m > mag[k - 1]) &&
                     (k < 2 || m > mag[k - 2]) &&
                     (k + 1 >= bins || m >= mag[k + 1]) &&
                     (k + 2 >= bins || m >= mag[k + 2]);
    if (peak) {
      last = (long)k;
    }
    own[k] = (float)last;
  }
  if (last < 0) {
    return 0;
  }
  long next = -1;
  for (size_t k = bins; k-- > 0;) {
    if (own[k] == (float)k) {
      next = (long)k;
    }
    const long prev = (long)own[k];
    if (prev < 0 || (next >= 0 && next - (long)k < (long)k - prev)) {
      own[k] = (float)next;
    }
  }
  return 1;
}

/* the frame's log envelope from its magnitudes: the real cepstrum's
 * first lifter coefficients (and their mirror) back through the
 * transform; cep is win floats, re / im bins each */
static void envelope(const float *mag, size_t win, size_t lifter,
                     const float *table, float *cep, float *re, float *im,
                     float *env) {
  const size_t bins = win / 2 + 1;
  for (size_t k = 0; k < bins; k++) {
    re[k] = (float)udsp_elem_ln((double)mag[k] + 1e-9);
    im[k] = 0.0f;
  }
  udsp_fft_real_inverse(re, im, cep, win, table);
  const float scale = 1.0f / (float)win;
  const size_t keep = lifter < win / 2 ? lifter : win / 2 - 1;
  for (size_t i = 0; i < win; i++) {
    const int kept = i <= keep || i >= win - keep;
    cep[i] = kept ? cep[i] * scale : 0.0f;
  }
  udsp_fft_real(cep, env, im, win, table);
}

/* where in [from, from + win) x's energy jumped most: its blocks of 64
 * frames' energies, the block whose rise over the one before is the
 * largest (the onset's frame) */
static int64_t jump_in(const float *x, size_t n, uint32_t ch, int64_t from,
                       size_t win) {
  double was = 0.0, best = -1.0;
  int64_t at = from + (int64_t)win / 2;
  for (int64_t b = from; b + 64 <= from + (int64_t)win; b += 64) {
    double e = 0.0;
    for (int64_t i = b; i < b + 64; i++) {
      for (uint32_t c = 0; i >= 0 && i < (int64_t)n && c < ch; c++) {
        const double v = x[(size_t)i * ch + c];
        e += v * v;
      }
    }
    const double rise = e - was;
    if (b > from && rise > best) {
      best = rise;
      at = b;
    }
    was = e;
  }
  return at;
}

/* pos bent around onset o (an input frame): the frames whose windows
 * would reach it read one to one about the first frame reaching o on the
 * map (marked in reset: its phases the input's), those before held short
 * of it, those after past it */
static void bend(const UDSP_PV *pv, double *pos, size_t frames, float *reset,
                 double o) {
  const double half = (double)pv->win * 0.5, hop = (double)pv->win * 0.25;
  size_t j0 = 0;
  while (j0 < frames && pos[j0] < o) {
    j0++;
  }
  if (j0 >= frames) {
    return;
  }
  const double t = udsp_pv_centre(pv, j0);
  int first = 1;
  for (size_t j = 0; j < frames; j++) {
    const double c = udsp_pv_centre(pv, j);
    if (c < t - half) {
      pos[j] = pos[j] < o - half - hop ? pos[j] : o - half - hop;
    } else if (c <= t + half) {
      pos[j] = o + (c - t);
      reset[j] = first ? 1.0f : reset[j];
      first = 0;
    } else {
      pos[j] = pos[j] > o + half + hop ? pos[j] : o + half + hop;
    }
  }
}

/* the onsets of x (a spectrum risen past UDSP_PV_ONSET of itself, at
 * the rise's peak, at least a window apart), each bending pos */
static void onsets(const UDSP_PV *pv, const float *x, size_t n, double *pos,
                   size_t frames, float *reset, const float *table,
                   const float *w, float *frame, float *re, float *im,
                   float *mag, float *prev) {
  const size_t win = pv->win, bins = win / 2 + 1, hd = win / 8;
  const uint32_t ch = pv->channels > CH_MAX ? CH_MAX : pv->channels;
  double r_prev = 0.0;
  int64_t last = INT64_MIN / 2;
  memset(prev, 0, bins * sizeof(float));
  for (int64_t a = -(int64_t)win; a < (int64_t)n; a += (int64_t)hd) {
    memset(mag, 0, bins * sizeof(float));
    for (uint32_t c = 0; c < ch; c++) {
      for (size_t i = 0; i < win; i++) {
        const int64_t at = a + (int64_t)i;
        frame[i] =
            at >= 0 && at < (int64_t)n ? x[(size_t)at * ch + c] * w[i] : 0.0f;
      }
      udsp_fft_real(frame, re, im, win, table);
      for (size_t k = 0; k < bins; k++) {
        mag[k] += sqrtf(re[k] * re[k] + im[k] * im[k]);
      }
    }
    double rise = 0.0, total = 0.0;
    for (size_t k = 0; k < bins; k++) {
      const double d = (double)mag[k] - (double)prev[k];
      rise += d > 0.0 ? d : 0.0;
      total += mag[k];
    }
    memcpy(prev, mag, bins * sizeof(float));
    const double r = total > 1e-6 ? rise / total : 0.0;
    /* the frame before was the rise's peak */
    if (r_prev > UDSP_PV_ONSET && r <= r_prev &&
        a - (int64_t)hd - last >= (int64_t)win) {
      const int64_t o = jump_in(x, n, ch, a - (int64_t)hd, win);
      bend(pv, pos, frames, reset, (double)o);
      last = a - (int64_t)hd;
    }
    r_prev = r;
  }
}

void udsp_pv_run(const UDSP_PV *pv, const float *x, size_t n, double *pos,
                 float *y, size_t ylen, float *scratch) {
  const size_t win = pv->win, hop = win / 4, half = win / 2, bins = half + 1;
  const uint32_t ch = pv->channels > CH_MAX ? CH_MAX : pv->channels;
  const size_t frames = udsp_pv_frames(pv, ylen);
  float *table = scratch, *w = table + UDSP_FFT_TABLE_FLOATS(win);
  float *frame = w + win, *out = frame + win, *cep = out + win;
  float *b = cep + win;
  float *xr[CH_MAX], *xi[CH_MAX], *pr[CH_MAX], *pi[CH_MAX];
  float *zr[CH_MAX], *zi[CH_MAX], *cm[CH_MAX];
  for (uint32_t c = 0; c < CH_MAX; c++) {
    xr[c] = b;
    xi[c] = b + bins;
    pr[c] = b + 2 * bins;
    pi[c] = b + 3 * bins;
    zr[c] = b + 4 * bins;
    zi[c] = b + 5 * bins;
    cm[c] = b + 6 * bins;
    b += 8 * bins;
  }
  float *mag = b, *prev = b + bins, *own = b + 2 * bins, *rr = b + 3 * bins;
  float *ri = b + 4 * bins, *env = b + 5 * bins, *er = b + 6 * bins;
  float *ei = b + 7 * bins, *gain = b + 8 * bins, *reset = b + 9 * bins;
  const int formants = pv->formant > 0.0 && pv->formant != 1.0;
  udsp_fft_table(table, win);
  for (size_t i = 0; i < win; i++) {
    double s, c;
    udsp_elem_sin_cos(UDSP_ELEM_TAU * (double)i / (double)win, &s, &c);
    w[i] = (float)(0.5 - 0.5 * c);
  }
  memset(y, 0, ylen * ch * sizeof(float));
  memset(reset, 0, frames * sizeof(float));
  if (pv->transients) {
    onsets(pv, x, n, pos, frames, reset, table, w, frame, er, ei, mag, prev);
  }
  const float scale = (float)(1.0 / (1.5 * (double)win));
  int64_t ta_prev = 0;
  for (size_t j = 0; j < frames; j++) {
    const int64_t ta = (int64_t)floor(pos[j] + 0.5);
    memset(mag, 0, bins * sizeof(float));
    for (uint32_t c = 0; c < ch; c++) {
      for (size_t i = 0; i < win; i++) {
        const int64_t at = ta - (int64_t)half + (int64_t)i;
        frame[i] =
            at >= 0 && at < (int64_t)n ? x[(size_t)at * ch + c] * w[i] : 0.0f;
      }
      udsp_fft_real(frame, xr[c], xi[c], win, table);
      for (size_t k = 0; k < bins; k++) {
        cm[c][k] = sqrtf(xr[c][k] * xr[c][k] + xi[c][k] * xi[c][k]);
        mag[k] += cm[c][k];
      }
    }
    const int onset = reset[j] != 0.0f;
    const int64_t ha = ta - ta_prev;
    ta_prev = ta;
    if (j == 0 || onset || !owners(mag, bins, own)) {
      /* the first frame, an onset (or no peak): as it is */
      for (uint32_t c = 0; c < ch; c++) {
        for (size_t k = 0; k < bins; k++) {
          const float m = cm[c][k];
          zr[c][k] = m > 0.0f ? xr[c][k] / m : 1.0f;
          zi[c][k] = m > 0.0f ? xi[c][k] / m : 0.0f;
          pr[c][k] = xr[c][k];
          pi[c][k] = xi[c][k];
        }
      }
    } else {
      for (size_t k = 0; k < bins; k++) {
        if (own[k] != (float)k) {
          continue;
        }
        /* the channel loudest at the peak: its advance since its last
         * frame, its deviation from the bin's own frequency's, the
         * synthesis hop's share */
        const uint32_t c = ch > 1 && cm[1][k] > cm[0][k] ? 1 : 0;
        const double om = UDSP_ELEM_TAU * (double)k / (double)win;
        double adv = om * (double)hop;
        const double pm =
            (double)pr[c][k] * pr[c][k] + (double)pi[c][k] * pi[c][k];
        if (pm <= 0.0) {
          /* nothing there last frame (a sound starting): its own phase */
          rr[k] = 1.0f;
          ri[k] = 0.0f;
          continue;
        }
        if (ha > 0) {
          const double qr =
              (double)xr[c][k] * pr[c][k] + (double)xi[c][k] * pi[c][k];
          const double qi =
              (double)xi[c][k] * pr[c][k] - (double)xr[c][k] * pi[c][k];
          double dev = udsp_elem_atan2(qi, qr) - om * (double)ha;
          dev -= UDSP_ELEM_TAU * floor(dev / UDSP_ELEM_TAU + 0.5);
          adv = (om * (double)ha + dev) * (double)hop / (double)ha;
        }
        double s, co;
        udsp_elem_sin_cos(adv, &s, &co);
        double nr = zr[c][k] * co - zi[c][k] * s;
        double ni = zr[c][k] * s + zi[c][k] * co;
        const double nm = sqrt(nr * nr + ni * ni);
        nr = nm > 0.0 ? nr / nm : 1.0;
        ni = nm > 0.0 ? ni / nm : 0.0;
        /* the rotation from the analysis phase to the synthesis one */
        const double m = cm[c][k];
        rr[k] = m > 0.0f ? (float)((nr * xr[c][k] + ni * xi[c][k]) / m) : 1.0f;
        ri[k] = m > 0.0f ? (float)((ni * xr[c][k] - nr * xi[c][k]) / m) : 0.0f;
      }
      for (uint32_t c = 0; c < ch; c++) {
        for (size_t k = 0; k < bins; k++) {
          pr[c][k] = xr[c][k];
          pi[c][k] = xi[c][k];
          const size_t p = (size_t)own[k];
          const float a = xr[c][k] * rr[p] - xi[c][k] * ri[p];
          const float bb = xr[c][k] * ri[p] + xi[c][k] * rr[p];
          xr[c][k] = a;
          xi[c][k] = bb;
          if (cm[c][k] > 0.0f) {
            zr[c][k] = a / cm[c][k];
            zi[c][k] = bb / cm[c][k];
          }
        }
      }
    }
    if (formants) {
      /* the envelope at k * ratio over the envelope at k: after the
       * faster read, bin k's envelope is where it was */
      envelope(mag, win, pv->lifter, table, cep, er, ei, env);
      for (size_t k = 0; k < bins; k++) {
        const double f = (double)k * pv->formant;
        double e;
        if (f >= (double)(bins - 1)) {
          e = env[bins - 1];
        } else {
          const size_t i = (size_t)f;
          const double t = f - (double)i;
          e = env[i] + t * (env[i + 1] - env[i]);
        }
        double g = udsp_elem_exp(e - env[k]);
        g = g > 16.0 ? 16.0 : g;
        gain[k] = (float)g;
      }
      for (uint32_t c = 0; c < ch; c++) {
        for (size_t k = 0; k < bins; k++) {
          xr[c][k] *= gain[k];
          xi[c][k] *= gain[k];
        }
      }
    }
    const int64_t centre = (int64_t)j * (int64_t)hop - (int64_t)half;
    for (uint32_t c = 0; c < ch; c++) {
      udsp_fft_real_inverse(xr[c], xi[c], out, win, table);
      for (size_t i = 0; i < win; i++) {
        const int64_t at = centre - (int64_t)half + (int64_t)i;
        if (at >= 0 && at < (int64_t)ylen) {
          y[(size_t)at * ch + c] += out[i] * w[i] * scale;
        }
      }
    }
  }
}
