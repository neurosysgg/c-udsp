#ifndef UDSP_PV_H
#define UDSP_PV_H

#include <stddef.h>
#include <stdint.h>

/* A phase vocoder resynthesis, offline, driven by where each frame is
 * read: the output's frames at a fixed hop (win / 4, Hann twice), frame j
 * read from the input around pos[j] -- so the caller's map from output to
 * input time can bend anywhere (a clip warped through a tempo map, its
 * markers: ctui-daw's Tonal mode). A time stretch is the map's slope; a
 * transpose is a stretch by the ratio read back that much faster
 * afterwards (the caller's resampler).
 *
 * Its phases: identity phase locking (Laroche and Dolson: each spectral
 * peak advanced by its own frequency over the hop actually read, the bins
 * around it rotated with it), and the channels locked together -- every
 * channel's bins rotated by the one rotation, each peak's phase from the
 * channel loudest there, so a stereo image keeps its phase differences.
 *
 * transients: the input's onsets found first (a spectrum risen past
 * UDSP_PV_ONSET of itself over the last, the rise's peak, then the 64
 * frames whose energy jumped most), and the frames around each read one
 * to one -- the first with its phases reset to the input's, the rest
 * following exactly -- so the attack comes out once, as it went in; the
 * frames before and after held off it (none of their windows reaches it).
 * The map bends by at most a window there, and pos is changed in place.
 * A drum's hit stays one hit instead of a smear of copies a hop apart
 * (Ableton's Complex's, Rubber Band's idea, simply).
 *
 * formant: the ratio the output will be read faster by (the transpose's);
 * each frame's spectral envelope (its cepstrum's first `lifter`
 * coefficients) moved the other way by it, so after the read a voice's
 * formants are where they were (no chipmunk). 1 (or 0): untouched.
 *
 * The angles, log and exp are elem.h's series: the same bits on every
 * libc. */

#define UDSP_PV_ONSET 0.4

typedef struct {
  size_t win;        /* a power of two, 64 .. 16384 (udsp_stretch_window) */
  uint32_t channels; /* 1 or 2, interleaved, in and out */
  int transients;
  double formant;
  size_t lifter; /* the envelope's quefrency cut: ~1.5 ms of samples */
} UDSP_PV;

/* the floats udsp_pv_run's scratch needs for ylen outputs */
size_t udsp_pv_scratch(const UDSP_PV *pv, size_t ylen);
/* the frames ylen outputs take, and frame j's centre in the output (frame
 * 0's half a window before it: every output under four frames) */
size_t udsp_pv_frames(const UDSP_PV *pv, size_t ylen);
double udsp_pv_centre(const UDSP_PV *pv, size_t j);
/* ylen frames of y from x's n frames, frame j read centred at pos[j]
 * (udsp_pv_frames(pv, ylen) of them; rounded to a frame; past x's ends
 * silence; bent around onsets with transients) */
void udsp_pv_run(const UDSP_PV *pv, const float *x, size_t n, double *pos,
                 float *y, size_t ylen, float *scratch);

#endif
