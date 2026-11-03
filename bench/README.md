# bench: what the kernels cost, and why they're written the way they are

```sh
make bench                            # bench/matrix.py: every build, one table
bench/matrix.py -k fft -b gcc-O2,gcc-O3-v3   # some kernels, some builds
bench/matrix.py --save LABEL          # keep a run (bench/results/LABEL.tsv)
bench/matrix.py --compare OLD [NEW]   # old/new per kernel and build
bench/matrix.py -p reduce             # the reduction study (reduce.c)
make test-variants                    # the tests (and ulp.c) under every build below
make ulp                              # bench/ulp.py: every kernel's error in ULPs, every build
bench/ulp.py -k fft -D -DUDSP_ACC=4   # some kernels, a candidate's flags on top
bench/sweep.py acc|unroll|chunk|contract [-b BUILD,...]   # one knob per kernel and build
```

`bench.c` times each kernel on synthetic audio (a bass tone, a wobbling
melody, some noise): the iteration count calibrated to ~10 ms per run,
then 21 runs, the median reported (ns per call). `matrix.py` builds it
once per compiler and flags and runs each build pinned to one core
(`taskset -c 5`). `reduce.c` is the study behind every reduction here.

The reference machine is an AMD Ryzen 7 5800X (Zen 3: AVX2 + FMA, no
AVX-512, 16 vector registers; ~4.7 GHz boost, `performance` governor),
gcc 16.2 and clang 22.1. `results/baseline.tsv` is the library before the
speed pass, `results/after.tsv` after it, `results/reduce-study.tsv` the
study.

## Builds

| build | flags |
|---|---|
| gcc-O2 | `-O2` (x86-64 baseline: SSE2) |
| gcc-O2-unroll | `-O2 -funroll-loops` |
| gcc-O3 | `-O3` |
| gcc-O2-v3, gcc-O3-v3 | `-march=x86-64-v3` (AVX2 + FMA) |
| gcc-O3-v3-fma | `... -ffp-contract=fast` (see "FMA") |
| gcc-O3-native | `-O3 -march=native` (znver3 tuning) |
| clang-O2, clang-O3-v3 | the same with clang |

## Results

| kernel | before, gcc -O2 | after, gcc -O2 | after, gcc -O3 -march=x86-64-v3 | after, clang -O3 -march=x86-64-v3 |
|---|---|---|---|---|
| Hann window, 2048 | 16.69 µs | 121 ns (137.8x) | 64 ns (259.9x) | 83 ns (200.8x) |
| FFT of 2048 real samples | 23.90 µs | 1.52 µs (15.7x) | 1.17 µs (20.4x) | 1.08 µs (22.1x) |
| window + FFT + power, 2048 (a spectrum's core) | 41.69 µs | 1.73 µs (24.1x) | 1.32 µs (31.6x) | 1.19 µs (35.1x) |
| spectrum bars, 28 of 2048 | 42.47 µs | 2.05 µs (20.7x) | 1.64 µs (25.9x) | 1.49 µs (28.6x) |
| spectrum bars, 128 of 2048 | 44.48 µs | 2.75 µs (16.2x) | 2.34 µs (19.0x) | 2.16 µs (20.6x) |
| spectrum bars, 128 of 8192 (ctui-mus's size; before = the old API now) | 183.01 µs | 10.10 µs (18.1x) | 8.88 µs (20.6x) | 8.31 µs (22.0x) |
| magnitude, 1024 bins | 1.10 µs | 277 ns (4.0x) | 140 ns (7.9x) | 140 ns (7.9x) |
| rms, 2048 | 1.31 µs | 85 ns (15.5x) | 52 ns (25.2x) | 49 ns (26.6x) |
| rms, 1M | 676.74 µs | 49.16 µs (13.8x) | 36.84 µs (18.4x) | 38.14 µs (17.7x) |
| peak, 2048 | 464 ns | 112 ns (4.2x) | 35 ns (13.1x) | 32 ns (14.3x) |
| peak, 1M | 238.76 µs | 55.30 µs (4.3x) | 35.99 µs (6.6x) | 37.95 µs (6.3x) |
| stereo downmix, 2048 frames | 2.04 µs | 233 ns (8.7x) | 236 ns (8.6x) | 347 ns (5.9x) |
| momentary LUFS, 19200 | 86.59 µs | 50.08 µs (1.7x) | 50.01 µs (1.7x) | 57.48 µs (1.5x) |
| period-locked scope, 2048 (before = its scalar version) | 164.93 µs | 25.18 µs (6.6x) | 13.85 µs (11.9x) | 13.07 µs (12.6x) |
| min+max, 2048 (new) | - | 129 ns | 67 ns | 60 ns |
| sum, 1024 (new) | - | 38 ns | 18 ns | 19 ns |

Sizes are 2048 where not said (the baseline's UDSP_FFT_N; 8192 since the
merge with ctui-mus's line, which only the old spectrum API uses now).
"before" of the FFT row is the old complex transform on the same input
(im = 0); of the bars rows `udsp_spectrum_bars()`, which stays as it was
(`udsp_spectrum_bars_planned()` is its fast path); of the spectrum-core
row the old hann + fft + magnitude (now the window fused into the real
FFT, then power). The old functions keep their
behaviour: `udsp_fft_forward()`, `udsp_window_hann()` and
`udsp_spectrum_bars()` cost what they did, `udsp_fft_magnitude()`, the
analysis kernels and the loudness got faster in place. One regression:
clang -O3 -march=x86-64-v3 had auto-vectorised the plain stereo downmix 8
wide (144 ns); the explicit 4-lane shuffle is 345 there (gcc: 233 in every
build).

`r128` (new with the R128 module, `udsp_r128_add()` over the long
stretch as ~11 s of 48 kHz stereo, then the result): 2.85 ms with gcc -O2,
2.79 with gcc -O3 -march=x86-64-v3, 4.84 with clang -O3 -march=x86-64-v3,
i.e. ~3900x real time. It's the two biquads per sample (a recursion, so
scalar), same as the meter's; a scanner's decoding costs more. Since
session 221 two channels run in one loop (each its own chain of
multiply-adds; they overlap): gcc -O2 2.76 -> 1.85 ms, gcc -O2 -v3 2.73 ->
1.67, clang -O2 5.39 -> 2.99, clang -O2 -v3 with `-ffp-contract=off` 3.72
-> 2.48; the same bits (ulp.c's `r128`: stereo and 5.1 with its LFE
skipped). Only clang -v3 contracting (its default) is no faster (3.28 ->
3.45): its fused chains are the latency either way.

## ULPs

`ulp.c` holds each kernel to a reference computed in double, over a
corpus of signals: the bench's music, silence, DC, an impulse, Nyquist, a
full-scale square, noise, quiet (-120 dB), loud (+60 dB, a bus over full
scale) and a chirp. Errors are in ULPs of a float, of a scale each kernel
names (ulp.c's head): the value itself for elementwise kernels, the input
sample for the windows, the largest output for transforms (an FFT's
rounding spreads over every bin), sum |x| for a sum; peak, min/max and
the stereo average must be exact. The synthesis half's recurrences (osc,
svf, delay, sampler, ramp, r128) and the scope have no reference, only a hash
of their output bits, which `ulp.py` compares with the plain-C build's.
Each kernel has a written-down tolerance; `make test-variants` fails a
build over one, `ulp.py` marks it `!`, and `sweep.py` won't time it.

Worst over the corpus, session 221 (gcc 16.2, clang 22.1); `*` = bits
differ from `gcc-O2-scalar`:

| kernel | scale | tolerance | gcc -O2 (SSE2), -O3, -v3, scalar | with FMA (gcc -ffp-contract=fast, clang -v3) |
|---|---|---:|---:|---:|
| hann, hann_table | input | 1 | 0.97 | 0.97* |
| fft (the old one: twiddle recurrence), 2048 | max | 64 | 39.8 | 39.8* |
| fft_table / fft_real, 16 | max | 2 | 0.65 / 0.51 | 0.65* / 0.62* |
| fft_table / fft_real, 2048 | max | 4 | 1.52 / 1.31 | 1.68* / 1.17* |
| fft_table / fft_real, 8192 | max | 4 | 1.70 / 2.69 | 1.76* / 2.71* |
| fft_real_windowed, 2048 | max | 4 | 1.54 | 1.66* |
| fft_real_inverse, 2048 (session 248: against the exact inverse of the same bins) | max | 8 | 5.33 | 4.72* |
| spectrum_power, 2048 / 8192 | max | 4 / 8 | 1.46 / 4.81 | 1.85* / 4.81* |
| power, magnitude | elem | 1.5 | 1.12, 1.05 | 1.00*, 0.99* |
| rms, 2048 / 1M | elem | 1 | 0.45-0.61* / 0.36 | 0.57* / 0.35 |
| sum | sum | 1 | 0.12-0.38* | 0.38* |
| peak, minmax, downmix2 | exact | 0 | 0 | 0 |
| lufs | elem | 1 | 0.46 | 0.46 |
| softclip | elem | 4 | 2.85 | 2.85* |
| mix_add, gain_stereo | elem | 1, 0.5 | 0.50 | 0.50* |
| osc, osc_pm, fmop (session 239: + its tables), openv, svf, zdf, eq (+ its ramp), dyn (comp, gate, limiter), bands (session 245: xover, disperse, udcomp), conv (session 248), fdn, waveshape (session 263: + shape_mix), adsr (+ lfo, note_inc), delay, sampler, resample, sinc (+ its table), vsinc (+ its table), ramp, r128, scope | bits | - | = | * |
| log2f, exp2f (session 225: dyn.c's own) | elem | 4 | 2.58, 2.80 | 2.58, 2.80 |
| yin (session 224: two tones vs YIN in double) | elem | 4 | 0.40 | 0.40 |

- The table-driven FFTs are within 1.3-2.7 ULPs of the largest bin up to
  8192 points; the old `udsp_fft_forward()` is 40 at 2048 (its twiddles
  by recurrence: the 1.9e-5 drift "The FFT" below measured).
- **clang contracts by default**: `-ffp-contract=on` even with
  `-std=c11`, so its AVX2 builds fuse within expressions and their bits
  differ from every other build's, the synthesis half's included. A
  consumer that needs the same bits everywhere passes
  `-ffp-contract=off` (ctui-daw does); within the tolerances either way.
- The vector reductions (rms, sum) differ in bits from the scalar build
  by their order of addition, as expected; all within 0.61.
- rms's error comes from the combine, not the lanes: the accumulators
  are added in float (`acc[0] += acc[a]`, then `udsp_vsum`), a serial
  chain of large partial sums. `UDSP_ACC=16` on SSE2 (a 16-long chain,
  64 lanes) reaches 1.19 ULP on noise, over the tolerance; at 8 it's
  0.61. Combining in double would take it under 0.5; not done (a
  rounding's worth, every pinned value in the tests would move).
- Subnormals aren't in the corpus: nothing here scales against
  underflow (|X| below ~1e-19 squares to 0), out of audio's range.

## Sweeps

`sweep.py KNOB` builds every value of one knob per build, checks each
with `ulp.c` (a candidate over a tolerance isn't timed), then times the
kernels the knob touches like `matrix.py` does. Session 221, Ryzen 7
5800X, ns per call (medians; run to run a kernel moves up to ~4 %):

| knob | gcc -O2 | gcc -O2 -v3 | clang -O2 -v3 | verdict |
|---|---|---|---|---|
| `UDSP_ACC` 1, 2, 4, **8**, 12, 16 | 8 best or within noise; 1 and 16 over rms's tolerance | 8 best; 4 equal on rms_big/minmax | 8 best; 4 close | 8 stays |
| `UDSP_UNROLL` **on** / off | off: 1.3-2.7x slower (rms 85 -> 188, scope 25 -> 43 us) | off: 1.4-2.7x slower | no change | stays |
| `RMS_CHUNK` 512, 1024, **4096**, 16384, 65536, 1M | 16384+: rms_big 49 -> 43 us | within noise | within noise | 4096 stays (1M: over tolerance) |
| `-ffp-contract` **off** / fast | no change | svf 8.8 -> 7.6 us, osc_sine 1015 -> 895, bars128_planned8k 9.3 -> 8.4 us, fft_real -5 %; lufs +13 %, mix_add 64 -> 90 ns | svf, osc -13-19 %, lufs -10 %, mix_add -20 % | off stays: the synthesis half's bits (µOS's renders) |

(**bold** = the library's value.) The sweeps found the hand-picked
values right; what moved is FMA (below). The largest win on offer,
RMS_CHUNK at 16384 on SSE2, is 6 us per million samples.

## What was learned

### Reductions: accumulators, not unrolling

A sum, a max or a min over samples written the plain way
(`for (i) s += x[i] * x[i]`) is one dependency chain: each add waits on
the one before it, 3 cycles on Zen 3. Without `-ffast-math` a compiler may
not reassociate float math, so it can't split the chain itself, and no
flag changes that: the study's plain sum of squares runs at the same ~0.62
ns/sample in every build, gcc or clang, -O2 or -O3, unrolled or not, SSE2
or AVX2. gcc -O3 even reports that loop "vectorized", but as an in-order
("fold-left") reduction: vector loads feeding the same scalar chain, no
faster.

What helps is independent accumulators, so several chains are in flight:
the machine takes two FP adds or FMAs per cycle at 3-4 cycles latency, so
~8 chains keep it busy. `reduce.c` over 2048 floats (L1) and 4 MB (L3):

| sum of squares, 2048 floats | gcc-O2 | gcc-O3 | gcc-O3-v3 |
|---|---|---|---|
| plain loop | 1300 ns | 1283 | 1262 |
| 8 plain-C lanes (`acc[8]`) | 163 | 164 | 155 |
| 16 plain-C lanes | 334 | 96 | 85 |
| 1 vector accumulator (vector extension) | 751 | 752 | 151 |
| 4 vector accumulators | 181 | 232 | **49** |

and the same for a max of |x|. So:

- **`-funroll-loops` doesn't split float accumulators** (gcc's variable
  expansion needs `-fassociative-math`); it only saves loop overhead,
  which on Zen 3's wide front end is noise (±10% either way across the
  kernels). Unrolling isn't the lever; independent chains are.
- **Plain-C lane arrays work but are fragile at -O2**: 8 lanes 163 ns, 16
  lanes 334, 32 lanes 195. gcc's -O2 cost model ("very cheap") takes or
  leaves them unpredictably; -O3 is steadier.
- **GCC vector extensions at the target's width are the reliable form.**
  Wider than the target they are a trap: a 32-byte max on an SSE2 build
  was lowered lane by lane, 2662 ns, 6x *slower* than the plain loop.
- **4 MB runs at the same per-sample speed as 2 KB**: nothing here is
  memory-bound on this machine (the L3 feeds 100+ GB/s).

Hence `src/simd.h`: one vector type at the target's width (16 bytes on
SSE2/NEON, 32 with AVX), `UDSP_ACC` = 8 accumulators in every reduction,
and a scalar build (`UDSP_SCALAR`) as the plain-C reference the tests hold
the vector build to.

### Where unrolling does matter: small loops over vector arrays

The accumulators live in an array (`UDSP_VF acc[UDSP_ACC]`) walked by a
`for (a < UDSP_ACC)` loop. gcc -O3 unrolls that loop completely, the array
becomes eight registers. **gcc -O2 doesn't**, the array stays on the
stack, and every step becomes a store and a reload: rms ran at 189 ns at
-O2 against 83 at -O3 (13 stack accesses in the loop instead of 3). A
`#pragma GCC unroll` on exactly those loops (`UDSP_UNROLL`; clang honours
it too) made -O2 equal to -O3 (85 ns). The same happened in the FFT's
fused first pass (1.95 µs at -O2 vs 1.55 at -O3, equal after the pragma).
Manual unrolling in the source isn't needed; telling gcc -O2 to fully
unroll the few constant-count loops over register arrays is.

### maxps: gcc doesn't fold the blend

A per-lane max in vector extensions is a compare and a blend (vector
`?:` is C++-only in gcc). clang turns it back into `maxps`; gcc emits
`cmpltps` + `pand` + `pandn` + `por`, in the integer domain (a bypass
delay each way on Zen 3): peak ran at 170 ns on SSE2 against 112 with
`_mm_max_ps`. `simd.h` uses the target's instruction where it has one
(SSE/AVX, NEON falls back to the blend); `maxps` is exactly `a > b ? a :
b`, so every build answers like the scalar one.

### The FFT: the scalar parts were the cost

The old transform recomputed its twiddles by a recurrence (serial, and
drifting: 1.9e-5 relative error at 4096 points, where exact twiddles give
1.4e-7) and windowed with a `cos()` per sample (16.7 µs of a 2048-point
spectrum's 42). With tables (caller-owned, filled once, contiguous per
stage so a butterfly loads plain vectors), radix-4 stages (half the loads
and stores of radix-2) and a real-input transform (n real points through
an n/2 complex one), `fft_real` measured, stage by stage, by removing one
part at a time (at -O2):

| part | before fusing | after |
|---|---|---|
| deinterleave copy, scalar | 0.45 µs | fused |
| bit-reversal scatter | 0.35 µs | fused |
| first radix-4 pass, scalar | 0.29 µs | fused: ~0.3 µs for all three |
| radix-4/2 stages, vector | 0.80 µs | 0.80 µs |
| split into the real spectrum, vector | 0.25 µs | 0.25 µs |

A third of the time went into scalar setup before any vector stage ran,
which is also why AVX2 gained almost nothing then. The fix fuses the
three: in bit-reversed order, the four inputs of first-pass group g come
from four contiguous stretches of the input (z[r], z[r + m/2], z[r + m/4],
z[r + 3m/4], r = g reversed), so lanes run over r with plain loads, the
butterfly runs across lanes, and a 4x4 transpose stores each group as
one 16-byte store: 2.33 -> 1.53 µs at -O2, 1.16 with AVX2.

Two effects checked and found small: register spills (the radix-4 body
needs ~20 live vectors; the hot AVX loop has none, the spills are in the
scalar edges) and 4K aliasing between `re` and `im` (5-6% at worst).

### FMA

`-std=c11` puts gcc in `-ffp-contract=off`: no fused multiply-adds unless
asked. Asked (`-ffp-contract=fast`), they help nothing measurably here
and cost the loudness filter 15%: its critical path is a multiply-add
per sample, and a 4-cycle FMA is slower on that chain than the pieces it
replaces when the multiply is off the chain. Not used.

Since the synthesis half and the planned spectrum (session 221's sweep,
"Sweeps" above), FMA does help with AVX2: the SVF 14 %, the sine 12 %,
the 8192-point bars 10 %. It still costs gcc's loudness filter 13 % and
the mix 40 % (64 -> 90 ns), and it changes the bits, which ctui-daw holds
to µOS's renders. Still not used; within the tolerances where a consumer
turns it on.

### -O2, -O3, AVX2

With the kernels written against `simd.h`, **-O3 gives nothing over -O2**
for them; it only still helps loops left to the auto-vectoriser (the
scope's early-exit search, ballistics). **AVX2** is worth 1.3x on the
FFT and 1.5-3x on the reductions, but in absolute terms a spectrum is
1.85 vs 1.35 µs, and analysing a 20-minute take ~60 vs ~45 ms: not worth
a run-time dispatch in the library. Build with `-march=x86-64-v3` (or
`native`) where the binary only runs on such machines.

### Loudness

The K-weighting cascade is two IIR stages, serial by nature. Fused into
one pass (stage 2 of a sample overlaps stage 1 of the next) in transposed
Direct Form II, with the mean square in the same loop: 86.6 -> 50 µs per
400 ms window (1.7x), same result to 1e-4 LUFS. Past that it would take
a block-parallel (look-ahead) IIR; a meter at 30 fps spends 1.5 ms/s on
it, not worth it.

### Cache, alignment, copies

The kernels are compute-bound hot: the same work over 4 MB runs at the
per-sample speed of 2 KB (the L3 streams at 100+ GB/s). But a real
caller runs a spectrum now and then, not in a loop, and finds its data
wherever the rest of the machine left it. ctui-wm's `tools/vizbench -c`
measures that (it evicts before each frame): its visualizer's frame
(spectrum, ballistics, paint) was 3.8 µs hot, 4.2 from L3 and 8.6 from
RAM -- with the compute gone, cache warmth decides the frame. What that
led to here:

- **Fewer bytes per spectrum.** `udsp_fft_real_windowed()` applies the
  window while the first pass loads its input: no windowed copy (8 KB)
  and one pass less, bit-exact with windowing first. The planned
  spectrum's scratch went from 16 to 8 KB (`UDSP_SPECTRUM_SCRATCH`).
  Hot: bars 2.25 -> 2.03 µs.
- **Cache lines, not alignment as such.** Unaligned loads cost nothing on
  Zen 3 unless one straddles two 64-byte lines. The scratch's imaginary
  half now starts on a line of its own, and `UDSP_SPECTRUM_PLAN` has its
  tables first: aligned where the caller aligns the plan (`aligned_alloc`,
  `_Alignas(64)`).
- The caller's side (in ctui-wm): the ring of recent samples mirrored
  (one memfd mapped twice) so the spectrum reads it in place, and frames
  whose bars didn't move neither painted nor compared. Together about
  10% hot and 6% cold; the rest of a cold frame is code and page tables,
  not data.

What can't be had: pinning data in a cache (no cache locking on x86;
AMD's L3 QoS is a server feature and needs root). What can: small
working sets, passes fused so data is touched once while hot (a 2048-
sample block is analysed whole while it sits in L1), buffers reused
rather than allocated per call, strides that aren't multiples of 4 KB
(4K aliasing cost the FFT 5-6% when `re` and `im` were 8 KB apart), and
for large output nobody reads back, non-temporal stores.

Copies: the transforms are in place after their first pass, which is
itself the input's copy (split, permuted, windowed). The data movement
left is the algorithm's: every radix-4 pass reads and writes the block
once (a self-sorting FFT would trade the permutation for ping-pong
buffers, no less movement).

### The synthesis half

The generators and effects (DESIGN.md "The synthesis half"), ns per call
of 2048 samples (mono) or 1024 stereo frames, Ryzen 7 5800X, pinned;
`gcc-O2-scalar` is the plain-C build (`-DUDSP_SCALAR`) the vector paths
are measured against:

| kernel | gcc-O2-scalar | gcc-O2 | gcc-O2-v3 | clang-O2-v3 |
|---|---:|---:|---:|---:|
| osc_sine | 3926 | 2591 | 1010 | 795 |
| osc_saw | 2088 | 1776 | 780 | 678 |
| osc_square | 3497 | 3385 | 1389 | 1243 |
| osc_triangle | 1430 | 669 | 279 | 249 |
| osc_noise | 2613 | 2621 | 2623 | 2615 |
| sampler | 1196 | 1199 | 1161 | 1207 |
| svf | 9614 | 9619 | 8793 | 7546 |
| delay | 1529 | 1533 | 1422 | 1389 |
| softclip | 501 | 398 | 230 | 234 |
| mix_add | 456 | 139 | 64 | 120 |
| gain_stereo | 609 | 178 | 123 | 114 |
| ramp_held | 175 | 176 | 123 | 137 |

- Oscillators: a vector of phases (`phase + k * inc`) gives 2.5-5.7x
  with AVX2. On SSE2 the PolyBLEP waves gain little: each lane computes
  both edge branches and two divisions (`t / dt`), and divps at 4 wide
  is what the time goes on. Multiplying by `1 / dt` instead would be
  faster and change the bits (and the match with µOS's renders); a
  band-limited set of its own can make that trade later.
- The serial recurrences (SVF, delay, noise, the sampler) don't
  vectorise within a voice. The SVF was the slowest at ~4.7 ns a sample:
  one channel's whole block, then the other's, each a chain of ~20
  cycles a sample (sub, mul, add, clamp, mul, add, clamp). Both channels
  in one loop (session 221; the same operations, the same bits) overlap
  the two chains: 9687 -> 5532 ns gcc -O2, 8797 -> 4828 gcc -O2 -v3, 7543
  -> 4166 clang -O2 -v3 (1.75-1.82x). A polyphonic synth (d2 in
  ctui-daw) takes the same idea further: its voices in the lanes.
- The synth's (session 223, `matrix.py -k`, the same machine, ns per
  2048 mono samples): `osc_pm` (a sine phase-modulated by a signal: FM)
  3974 gcc -O2, 1457 gcc -O2 -v3, 1035 clang -O3 -v3 -- 1.4x the plain
  sine, the wrap of the moved phase and the load; `zdf` (Simper's SVF,
  one channel) 6904 gcc, 5644 clang -v3: ~3.4 ns a sample, serial, about
  twice Chamberlin's per channel (its price: stable to 0.49 of the rate);
  `adsr` ~2100 everywhere (a stage switch a sample). ctui-daw's synth
  with 16 voices, FM and both oscillators runs at ~1 % of a core: voices
  in lanes can wait.
- Bands and dispersion (ctui-daw's d10b-c, ns per 1024 stereo frames,
  gcc -O2, the same machine): `xover3` (a 3-band Linkwitz-Riley split,
  6 SVF sections and an allpass) 34466 (~0.16 % of a core at 48 kHz);
  `udcomp` (an up / down compressor's gain, RMS) 20422, as the
  compressor's; `disperse64` (64 allpass stages) 442095 one channel at a
  time, 233921 with both in one loop (1.9x, the same bits): ~1.1 % of a
  core, 128 stages twice that. The crossover gained little from the
  same change (36125 -> 34466): its sections' state through arrays.
- Convolution (ctui-daw's d12, session 248, ns per block -- a push, the
  multiply-adds, the inverse -- of a 4 s response at 48 kHz, one input
  into one output): `conv512` (375 partitions of 512) 67048 gcc -O2,
  43078 gcc -O3 -v3, 48701 clang -O3 -v3 -- ~84 ns a frame at AVX2, 0.4 %
  of a core; true stereo's four ~1.6 %. `conv256` (750 of 256) costs
  twice that a frame (49372 a block of half the frames): the
  multiply-adds are partitions times bins, whatever the block, so the
  latency halved doubles them -- what a zero-latency head of small
  partitions ahead of large ones (non-uniform) avoids. That head
  (session 249, d12b): `conv_head64` (64 taps direct over 512 frames,
  the lanes across outputs) 4257 gcc -O2, 1879 gcc -O3 -v3 -- 8.3 / 3.7
  ns a frame, beside the 512 stage's 123 / 88; with the partitions of 64
  between them a convolver costs ~10 % more than with the 512 stage
  alone. The inverse FFT
  (`fft_real_inverse`, forward and back, 2048) 4989 / 4409: its
  untangling and copies are scalar yet.
- The sampler's (session 224): `resample` (the cubic, 1024 stereo frames
  at 7 semitones up from 44.1 kHz) 3549 gcc -O2, 3375 gcc -O2 -v3, 2606
  clang -O3 -v3 -- ~3.4 ns a frame, three times the linear voice for
  -87 dB instead of -52 off a sine; 64 voices at 48 kHz is ~1 % of a
  core. `yin4096` (4096 samples, down to 40 Hz) 245 us gcc -O2, 163 us
  -v3: per sample at load, not per block.
- The sinc (ctui-daw's d3d, ctui-wm session 229): `sinc` (2048 outputs
  of one channel at 44.1 -> 48 kHz, 256 taps a row) 89 us gcc -O2, 98
  us -v3 -- ~44 ns an output: four lanes in a fixed order whatever the
  width (the same bits everywhere), so AVX2 has nothing to add. A
  10-minute stereo file converts in ~2.5 s, once, at import. (Session
  255: sixteen lanes, 48 us; ~1.3 s.)
- The varispeed sinc (ctui-daw's d7, ctui-wm session 238): `vsinc`
  (1024 stereo frames at 1.0595, a semitone up: 2048 outputs, 64 taps
  each read from the table and interpolated) 309 us gcc -O2, 193 us
  gcc -O3 -v3, 242 us clang -O2 -- ~0.3 ms a 1024-frame block, ~1.4 %
  of a core per warped clip playing. The weights are computed per
  output (shared by its channels) in plain C; session 255 took 1.3-1.6x
  out of the loops around them (below).
- The elementwise ones gain 3-7x (mix_add, gain_stereo, softclip).
  ramp_held doesn't move: its scalar build's plain `p[i] *= e` loop is
  auto-vectorised by gcc at -O2 too; the explicit vectors make that not
  depend on the compiler's cost model.

### The second pass (session 255)

The library had doubled since the first pass (the effects, the FM
operator and its envelope, the bands, convolution, the sincs), most of
it written for its bits rather than its speed. A matrix over every
kernel (`results/s255-before.tsv`, `s255-after.tsv`), then ctui-daw
under callgrind (a project's offline render: the FM synth was 57 % of
the DSP, its operators and envelopes most of it) picked the kernels.
Every change but the fixed sinc's keeps the bits: ulp.c's hashes the
same as the commit before's, in gcc and clang, SSE2 and AVX2 and the scalar build;
ctui-daw's suites (µOS's goldens) pass against it, and its render of
that project is the same bytes. ns per call, the same machine:

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2-v3 | what |
|---|---|---|---|---|
| fmop_table | 28330 -> 5647 (5.0x) | 5.3x | 5.7x | no feedback, no chain: the samples overlap |
| comp | 20473 -> 6179 (3.3x) | 4.5x | 5.1x | dynamics in passes (below) |
| udcomp | 20324 -> 7580 (2.7x) | 3.3x | 3.1x | the same |
| gate (new in bench.c) | 27828 -> 14069 (2.0x) | 3.6x | 3.2x | the same, its state machine serial |
| openv | 5149 -> 2071 (2.5x) | 2.5x | 2.6x | a segment's frames in one loop over locals |
| eq, eq48 | 6865 -> 3788 (1.8x) | 1.8x | = | gcc's SLP off (below) |
| xover3 | 34956 -> 21849 (1.6x) | 1.6x | = | the same |
| disperse64 | 232598 -> 92242 (2.5x) | 6.5x | 8.9x | a wavefront of stages in lanes, four a frame for the rest |
| sinc (new bits) | 91154 -> 48480 (1.9x) | 1.7x | 2.3x | four accumulators, the branches out of the loop |
| vsinc | 300564 -> 187033 (1.6x) | 1.6x | 1.3x | a window inside the input read without its bounds tests |
| fmop_fb | 32314 -> 30965 (1.04x) | 1.04x | 1.04x | the sine inline |

- **gcc packs a stereo pair badly.** A loop running two channels' chains
  side by side (session 221's finding) is what gcc's SLP vectoriser
  likes: it packs L and R into a 2-lane vector -- and, since the upper
  two lanes are garbage, clears them with a `movq` after every
  operation, on the chain. The EQ's chain of ~15 cycles a frame became
  ~31; clang keeps scalars. `UDSP_NO_SLP` (simd.h: gcc's
  `optimize("no-tree-slp-vectorize")` on the function) on the EQ's and
  the crossover's loops; the attribute leaves `-ffp-contract` and the
  target alone (checked in the asm). The same flag over the whole
  library moved nothing else but r128, 5 % slower: so per function.
- **Dynamics in passes.** The compressor ran a frame at a time: the
  key's level (a log2), the curve, the smoother, the gain (an exp2 of
  eight Horner steps) -- ~94 cycles a frame, the smoother's short chain
  waiting on the rest. Now through the gain buffer: the level (the RMS
  mode's mean square serially), log2 in lanes (`vlog2f`, udsp_log2f's
  operations in its order), the curve in lanes (both sides of the knee,
  selected), the smoother alone, exp2 in lanes (`vexp2f`). Even the
  scalar build gains 1.3-1.4x (the passes overlap).
- **The FM operator's feedback** is one chain a sample through the
  phase, the wrap, the sine's polynomial and the level: ~70 cycles,
  latency. Inlining the sine (now `static inline` in osc.h) took 4 %;
  the rest needs other operators in the gaps -- a voice's two sides, or
  the same operator of several voices in lanes, which is an API
  (several `UDSP_FMOP` at once) and a change to how ctui-daw's FM walks
  its voices. Without feedback a table operator has no chain at all,
  which the code didn't use (5x).
- **Stages in lanes.** The disperser ran its 64 allpasses a block at a
  time each (two chains of ~15 cycles a frame). Four a frame (scalar)
  is eight chains in flight, ~1.35x: the arithmetic per stage-channel
  (7 multiplies, 7 adds) makes ~2.1x the scalar roof, and eight-wide
  groups spill. The stages now run as a **wavefront** in vector lanes
  (`wavefront()`, two vectors of them: 8 stages on SSE2, 16 on AVX):
  lane k is stage k at the frame k steps behind lane 0's, its input the
  output lane k - 1 made a step before (`udsp_vshift_in`). Each stage
  still sees its frames in order through the same operations, so the
  bits don't move; a block's first and last steps keep the lanes
  without a frame of their own still (a mask: the test cuts blocks of
  1 .. 250 frames, and ulp.c's hash covers short blocks). What's left
  over (n mod the wavefront) runs four a frame, then one.
- **The fixed sinc's sum** was one 4-lane accumulator over 256 taps
  (~3 cycles a block of latency) with the blend's and the bounds'
  branches inside (gcc -O2 doesn't unswitch). Now four accumulators
  take the 4-tap blocks in turn (block n into sum n & 3), in a fixed
  order whatever the build, the branches decided once a row. The one
  change here that **moves the bits** (still the same on every build;
  the user's call, session 255): an imported file converted again
  differs from its earlier conversion by roundings.
- **The envelope** re-tested its stage and went through the struct a
  frame (`out` may alias it); a segment's frames short of its landing
  now run in one of two loops (a line, a curve) over locals.
- Tried and left: the convolution's accumulator held in registers over
  the partitions (1.3x *slower*: each partition's slice read in 64-byte
  pieces defeats the prefetcher, and ~3 MB of spectra a block is L3
  bandwidth, not the accumulator); the FDN's state copied to locals (no
  change: not reloads). What would move those is algorithmic: a
  non-uniform tail (partitions of 4096 after the 512 stage: the
  multiply-adds a frame scale with 1 / partition) for the convolver.
- Left: the vsinc weights in double lanes; the FM feedback across
  operators (above). The convolver's non-uniform tail went into the
  consumer (ctui-daw's convolver, its stages 64 / 512 / 4096: a 4 s
  response 1.4 -> 0.46 % of a core, true stereo 2.7 -> 0.71 %).

Found on the way: `make test-variants`'s directories kept the `=` of
`-march=x86-64-v3`, so a `.d` file's rule read as a variable assignment
and the -march variants ignored header changes (a header-only change
linked stale objects). The names drop it now.

### A real-sized project's leads (session 257)

ctui-daw's made-up 48-track projects (its `make bench`; ctui-wm's
notes/self-improving.md "s7") put EQ Eight, the reverbs and the warped
clips first. The same bits throughout (ulp.c's hashes vs before in gcc
-O2, -v3, AVX and the scalar build; the ten variants' suites; ctui-daw's
render hashes). ns per call, the same machine:

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | what |
|---|---|---|---|---|
| eq_bands -> eq_chain | 26172 -> 8115 (3.2x) | 26150 -> 6660 (3.9x) | 24374 -> 8761 (2.8x) | `udsp_eq_chain`: a 48 dB cut and three bells, seven sections, one wavefront (section k in lane k, a frame behind) |
| fdn | 78906 -> 42260 (1.9x) | 74232 -> 35078 (2.1x) | 2.2x (-v3 2.5x) | the eight lines in lanes: Hermite reads (AVX2 gathers), damping, the Hadamard as lane swaps; the sums in line order |
| vsinc | 186451 -> 111369 (1.7x) | 167267 -> 110469 (1.5x) | 1.5x | the weights four taps a step in double lanes, a stereo input's dots in four-float lanes |

gcc needs the small loops inside a frame unrolled (`UDSP_UNROLL`) for
lanes indexed by a loop variable to stay in registers: the FDN with its
two-vector loop rolled was slower than the scalar code (90.6 us), the
eq chain with its channel loop rolled 11.0. `-fno-strict-aliasing`
(what ctui-daw's pipewire flags bring) changes none of the kernels.

`udsp_fdn_idle(f, frames)` came with it: a host that skips a reverb in
silence (ctui-daw's sleep) turns its modulation on exactly as that many
frames of udsp_fdn_stereo would, so the reverb wakes in step.

### Multiband, the chorus, the reverb's reads (session 258)

The next of ctui-daw's leads (Multiband's crossover, the chorus; the
synth's were its own control code). The same bits again (ulp.c's
hashes vs before in gcc -O2, -v3 and the scalar build; the variants'
suites; ctui-daw's render hashes in gcc, -v3 and clang). ns per call:

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | what |
|---|---|---|---|---|
| xover3 | 21110 -> 5535 (3.8x) | 21029 -> 5109 (4.1x) | 26039 -> 5993 (4.3x) | three bands as one wavefront: a channel's seven sections (both splits' three, band 0's allpass) in four 4-lane vectors, each a frame behind the one feeding it, one shuffle a step |
| fdn | 40670 -> 30997 (1.31x) | 33914 -> 31272 (1.08x) | 35918 -> 29951 (1.20x) | `udsp_vtaps`: a line's four Hermite taps lie side by side -- a load a lane and a transpose instead of four gathers (AVX2's hardware gathers were most of the way there already) |
| line_reads (new) | 2506 | 2159 | 2473 | `udsp_line_reads`: a modulated tap's reads a run ahead (the chorus's 64), through `udsp_vtaps`; a frame at a time ~4500 / 3500 |
| sines (new) | 2155 | 710 | 1328 | `udsp_osc_sines`: the polynomial sine over an array (osc.c's vsine) |

`udsp_vtaps` falls back to gathers for a vector where any lane's taps
wrap the ring (four frames in a ring's length); `udsp_vgather` and
`udsp_vhermite` moved from fdn.c into simd.h with it. Tried and dropped:
a synth's voices' ZDFs side by side in lanes (four at a time, transposed
in and out) -- no faster in ctui-daw's projects, where most synths have
one or two voices sounding: the transposes and idle lanes cost what the
overlap saves.

### A saturator's settled block (session 263)

ctui-daw's Saturator (5.6 % of dubstep) ran `udsp_shape1` a sample at a
time: a call and the curve's switch each, nothing in lanes.
`udsp_shape_mix` is its block with the knobs still: io = (x (1 - mix) +
shape(x drive) mix) out, every curve's branches computed and the lanes
picked (fold's turns, then `udsp_osc_sines`). The same bits as the
expression over `udsp_shape1` (shape_test: every curve, the edges, -0,
odd lengths; ulp.c's new `shape_mix` row = the scalar build's but where
clang contracts, as every row). One thing that mattered: the soft curve
written as one expression, as `udsp_shape1`'s -- with `x * x` a
statement of its own, clang -v3 fused the scalar's into an FMA and not
the vector's, and shape_test failed there. 2048 samples, soft: gcc-O2
997 ns, -v3 470, clang-O2 1018, -v3 428. In ctui-daw the Saturator 56.5
-> 22.4 ms.

### The disperser's remainder, a broadcast's -0 (session 263)

ctui-daw's Disperser (its s7 list's item 2). Its amount is a continuous
knob, but the stages past the last whole wavefront (16 at AVX, 8 at SSE)
ran a stage at a time: at -v3, 41 stages cost more than 64. Now a
remainder runs as a wavefront of its own, one vector wide when it fits
in one, its lanes past the last stage zero (coefficients and state:
they pass their input on, -0 too, and keep nothing). A single leftover
stage stays scalar under gcc, where its two chains beat a vector of pads
(17 stages at -v3 17.6 -> 13.0 us per 1024 frames), not under clang;
two or more always lose (`-DWAVE_SCALAR=N`, swept 0-3). The lanes are
set up as floats, then a load a vector (eq.c's, session 262; it also
ends gcc's `-Wmaybe-uninitialized` there).

On the way: `udsp_vsplat` was `(UDSP_VF){0} + x`, and +0 + -0 is +0, so
every vector path broadcasting a -0 lost its sign where the scalar build
kept it -- disperse_test's new reference (every amount 0.5-66, moving
between uneven blocks, against a stage at a time) failed on HEAD at 7.5
stages on SSE. Now a broadcast. ulp.c's whole table identical to
HEAD's in all eleven builds, raw hashes compared (its corpus has no
-0). ns per call (`results/s263-before.tsv`, `s263-after.tsv`):

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | clang-O2-v3 |
|---|---|---|---|---|
| disperse64 | 90760 -> 66320 (1.37x) | 36612 -> 35759 (1.02x) | 67543 -> 57732 (1.17x) | 35949 -> 29328 (1.23x) |

A scratch sweep (1024 frames in calls of 256 and 32, best of five
alternated), us old -> new, calls of 256:

| stages | gcc-O2 | gcc-O2-v3 | clang-O2 | clang-O2-v3 |
|---|---|---|---|---|
| 9 | 13.2 -> 12.1 | 24.2 -> 9.3 | 15.1 -> 12.4 | 26.6 -> 8.8 |
| 20 | 29.1 -> 23.6 | 19.9 -> 17.6 | 33.5 -> 19.8 | 21.3 -> 15.3 |
| 32 | 42.5 -> 34.0 | 18.9 -> 18.7 | 33.9 -> 29.5 | 21.3 -> 17.8 |
| 40.5 | 58.2 -> 46.1 | 43.4 -> 28.1 | 48.9 -> 41.9 | 48.2 -> 26.5 |
| 64 | 74.6 -> 68.0 | 37.8 -> 37.6 | 67.7 -> 59.0 | 42.6 -> 35.5 |

In calls of 32 the same or better but gcc -v3 without a remainder (32,
64 stages: 0.97x, the setup's stores); ctui-daw now calls the disperser
with whole blocks once its knobs settle.

### Recurrences side by side: ctui-daw's slower devices (session 314)

ctui-daw's Transient Shaper, Bitcrush and Reverb were slower than the plugins
they replace; perf put the time in serial recurrences run one chain at a time
and scalar log2 / exp2. The same bits throughout: ulp.c's new bits cases (`os`,
`sos`, `bands45`, `bank`, `fdn_whole`, `arrays`) equal the scalar build's in
every build without FMA, the 52 cases ulp.c had before give HEAD's raw hashes
(gcc -O2, -O2-v3, clang -v3), and ctui-daw's renders hash as before. ns per
call (`results/s314-before.tsv`, `s314-after.tsv`; `*_loop` the scalar calls,
unchanged, beside the array forms):

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | clang-O3-v3 | what |
|---|---|---|---|---|---|
| os4 | 3.91x | 3.88x | 1.87x | 2.92x | up and down at 4x: both paths of both channels in four lanes (their state already four floats in a row), in registers over the frames |
| sos6 | 6.33x | 6.07x | 5.23x | 6.14x | a cascade as a wavefront: section k's channels in lanes 2k, 2k + 1, a frame behind k - 1, its input the lanes moved up two |
| xover5 | 2.55x | 4.15x | 2.90x | 3.78x | 4 and 5 bands as xover3's wavefront, from a table: every section a unit of two lanes, a step's inputs gathered from the last step's outputs as 8-byte pairs (integers: no FP unit sees them) |
| bank100 | 1.86x | 1.92x | 2.36x | 2.10x | four vectors of bands side by side over the frames: one alone waited on its own recurrence every stage |
| follow100 | 2.22x | 2.03x | 1.96x | 1.78x | the same for the followers |
| fdn_whole | 1.84x | 1.62x | 1.76x | 1.70x | no swing and whole frames (the shelf): a read's Hermite at 0 is its y0, read as runs a line at a time; a frame with a zero still reads four taps (the cubic decides a zero's sign) |
| exp2f_n / exp2f_loop | 2.85x | 5.65x | 4.60x | 8.53x | `udsp_exp2f_n`, `udsp_log2f_n`: vexp2f / vlog2f over an array (log2: 1.99x, 3.00x, 3.86x, 7.72x) |
| mix_add_lerp | 3.58x | 4.87x | 0.91x | 0.84x | g0 src[i] + g1 src[i + 1] added: gcc -O2 doesn't vectorize the loop (runtime count, aliasing); -O3 and clang already did |

Untouched kernels within noise (comp's gcc-O2 0.87x and mix_add's 0.86x are run
to run). Two traps on the way: a test's setup written `a + b * k` is contracted
by clang's constant folder (fused), so its inputs differ from gcc's -- write it
as two statements; and the bank's lanes are padded to the width, so a bits case
hashes the bands, not the lanes.

### The varispeed sinc's rows: slowed clips (session 315)

ctui-daw's warped clips were 12 % of its corpus's time, ~70 % of their
audio slowed to the tempo (speed <= 1), and there the weights cost the
most: `vsinc_down` (0.9439) ran ~1.8x `vsinc` (1.0595). At speed <= 1 the
scale is a whole 512 points a frame, so every tap reads the table 1024
floats (4 KB) apart -- and every tap on a side reads one phase with one
mu. `udsp_vsinc_rows` lays the points out phase-major (optional, ~160 KB
at 32 zeros; NULL keeps the old path) and the weights become two rows read
straight: the same values through the same mu, the same `t0 + mu dt`
(written as two statements: clang's default contraction would fuse it),
the same four sums. sinc_test's `test_vs_rows` compares both paths' bytes
over 648 cases (every phase edge, channels 1-3, the window's edge); every
variant passes, ctui-daw's corpus hashes as before. ns per call:

| kernel | gcc-O2 | gcc-O2-v3 | gcc-O3-v3 | clang-O2 | clang-O3-v3 |
|---|---|---|---|---|---|
| vsinc_down (the points) | 141127 | 142349 | 146198 | 137654 | 141867 |
| vsinc_rows | 41330 | 43640 | 43299 | 42321 | 39145 |
| | 3.41x | 3.26x | 3.38x | 3.25x | 3.62x |

Two traps: the left side read backwards isn't vectorized at -O2 (made
forwards into a scratch row, then laid out), and the four sums as an
array were merged with the caller's and kept in memory (a store and
reload a step): returned as one float, summed as the run sums them.
Faster than 1 the scale isn't a power of two, so it stays a point a tap.

### The EQ's wavefront: two lanes a section, two steps a hand-off (session 262)

ctui-daw's EQ Eight (its s7 list: 17 % of dubstep's render, 52
instances; 91 % of their instructions in the wavefront). The same bits
(ulp.c's whole table, its new `eq_chain` case among it -- 1, 2, 3, 7,
8, 15, 19 and 26 sections in uneven calls -- identical to before's in
every build, raw hashes compared; eq_test's chain against band by
band; ctui-daw's render hashes in gcc, -v3 and clang). ns per call
(`results/s262-before.tsv`, `s262-after.tsv`; seven sections, 1024
frames in one call):

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | what |
|---|---|---|---|---|
| eq_chain | 8188 -> 6533 (1.25x) | 6657 -> 4047 (1.64x) | 8707 -> 7842 (1.11x) | lanes 2j, 2j + 1 a section's left and right (the hand-off one shuffle a vector, the frame in and out 8 bytes); a section two frames behind the one before it where the registers allow; the head, middle and tail as separate loops; the lanes set up as floats, then a load a vector |

Before, a step waited on the one before it: a section's output is six
operations after its input (~18 cycles) plus the shift to the next lane,
and each step's input was the last step's output. With section j at
frame n - 2j (L = 2), the hand-off has two steps, and what's left is a
section's own recurrence (~15 cycles). L = 2 keeps two steps' outputs
besides the state, 4 G vectors live against 3 G at L = 1 (G the
vectors: two sections each on SSE, four on AVX), so on SSE's 16
registers it spills past three; there L = 1, which is EQ Eight's usual
seven sections (G = 4) on SSE. AVX keeps L = 2 and at G = 4 puts the
outputs through memory on purpose (their address hidden from the
compiler with an empty asm: a store forwards to its load within the two
steps, and the state keeps the registers): 13-16 sections 8.2 -> 6.5 us
gcc, 9.9 -> 6.8 clang; on SSE the same measured no faster for gcc.

A scratch sweep (1-16 sections, calls of 1024, 256 and 32 frames; each
binary alone on the pinned core, best of two alternated): faster at
every count and length but 13-16 sections in calls of 32 (L = 2's head
and tail are twice as long: +2-6 % gcc SSE, +19-21 % gcc -v3, +2-6 %
clang -v3; a rare mix -- four 48 dB cuts while gliding). Seven
sections, us per 1024 frames old -> new:

| calls of | gcc-O2 | gcc-O2-v3 | clang-O2 | clang-O2-v3 |
|---|---|---|---|---|
| 1024 | 8.06 -> 6.44 | 6.58 -> 4.00 | 8.63 -> 7.74 | 7.13 -> 4.33 |
| 256 | 8.53 -> 6.89 | 6.84 -> 4.39 | 9.78 -> 8.14 | 7.49 -> 4.70 |
| 32 | 12.21 -> 10.74 | 9.19 -> 8.01 | 20.67 -> 12.26 | 10.86 -> 8.24 |

Two things clang needed: the outputs' buffer picked by n % L at run time
in the head's and tail's odd steps kept the buffers in memory (now each
step's index is a constant: L is 1 or 2); and lanes stored one at a time
into a vector in memory and then loaded whole don't forward -- clang
kept the setup's vectors there and stalled on each, ~0.3 us a call from
two vectors up (the old kernel too: 12.1 vs gcc's 6.0 us at one section
in calls of 32). Writing `2.0f * v` as a multiply by an opaque 2 (to
move two adds a section to the idle multiply pipes: gcc makes it `v +
v`) measured no different: the loop isn't port-bound.

### The varispeed sinc's weights (session 261)

ctui-daw's audio clips (its s7 list: 93 % of "op audio" in
`udsp_vsinc_run`, ~66 % of that the weights). The same bits (ulp.c's
whole table identical to before's in every build; the reference
`ref_vsinc` of sinc_test; ctui-daw's render hashes). ns per call
(`results/s261-before.tsv`, `s261-after.tsv`):

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | what |
|---|---|---|---|---|
| vsinc | 112486 -> 81778 (1.38x) | 109913 -> 76039 (1.45x) | 114977 -> 82941 (1.39x) | the table as pairs (a point, its step to the next: one 8-byte load a lane, the t1 - t0 made once at init), the taps' distances stepped by 4 (d0 - p + t is exact in double) |

The table is twice the floats (`udsp_vsinc_floats`: 128 KB at 32
zeros); ulp hashes only its points, so its hash is before's. AVX2's
gather of the pairs was slower than four 8-byte loads on Zen 3 (85 vs
75 us at -v3): left out, the old gather path with it. Computing the
stereo dot as the weights come (no store and reload of them): ~3 %,
not kept. What's left is the conversions per four taps (double to int,
back, to float), which the same bits need: above speed 1 the scale
isn't a power of two, so each tap's distance is its own rounding.

### The sampler's reads, the reverb's pushes, the head's sums (session 260)

ctui-daw's sampler, reverb and convolver (its s7 list). The same bits
(ulp.c's whole table identical to before's in every build; the
variants' suites; ctui-daw's render hashes in gcc, -v3 and clang). ns
per call (`results/s260-before.tsv`, `s260-after.tsv`):

| kernel | gcc-O2 | gcc-O2-v3 | clang-O2 | what |
|---|---|---|---|---|
| conv_head64 | 4198 -> 1755 (2.39x) | 1849 -> 830 (2.23x) | 4281 -> 1846 (2.32x) | `udsp_conv_direct`: four outputs' vectors side by side, each still one chain of adds over the taps in their order -- four in flight hide the add's latency |
| resample | 3799 -> 2959 (1.28x) | 3510 -> 2232 (1.57x) | 3733 -> 2466 (1.51x) | `udsp_resample_cubic`: UDSP_W outputs at a time, each lane's points read side by side (`udsp_vcols4`, two fours for a stereo pair) and `udsp_vhermite` |
| fdn | 32658 -> 26888 (1.21x) | 32650 -> 24457 (1.33x) | 31137 -> 26892 (1.16x) | the lines' pushes wait for the end of a 16-frame block (no read reaches nearer than the shortest line), then go in as runs; the outputs' sums across frames -- no lane picked apart a frame at a time |

`udsp_resample_cubic` copies at a step of exactly one frame from a whole
position (a sample at its root, at the output's rate: 95 % of ctui-daw's
drum voices), what the cubic gives at x = 0 up to a zero's sign.
`udsp_vcols4` (four floats from each lane's address, transposed) came
out of `udsp_vtaps`, which now uses it, and tests its wrap with a
movemask instead of a loop over the lanes.

`udsp_vload` / `udsp_vstore` are a dereference of an unaligned
`may_alias` vector type, no longer a memcpy: gcc 16 at -O2 splits a
memcpy into a vector that is then carried round a loop into two 8-byte
loads and keeps the vector on the stack -- conv_direct's four sums cost
a store and a load a tap and came out 1.24x *slower* than one sum
(5221 ns), 2.39x faster once loaded directly. Elsewhere only clang's
disperse64 moved, 1.10x faster (74 -> 67 us); the rest stayed within
noise (a full matrix run against before, the outliers re-run back to
back; the clang `sampler` row's -9 % is placement: its instructions
are identical).
