/* samebits/samebits.h: single-precision math functions that give the same bits on every platform,
 * and the library's version. The 16.16 fixed-point functions are in samebits/fx.h and the
 * double-precision ones in samebits/f64.h, and samebits/ops.h defines the plain operations; this
 * header includes none of them.
 *
 * Building. The results are the same on every platform only when the sources are compiled
 * without floating-point contraction, so that a * b + c is a multiply and an add, each rounded:
 *   GCC and Clang:  -ffp-contract=off
 *   clang-cl:       /clang:-ffp-contract=off
 *   MSVC:           /fp:precise, and not /fp:contract or /fp:fast
 * The CMake target sets this for the library's own sources and for everything that links it. If
 * you compile the .c files into your own project some other way, you have to add the flag
 * yourself. Without it GCC fuses by default, and so does Clang on ARM, and the Wii, arm64 and
 * x86-64 builds stop agreeing. Never build with -ffast-math or anything that implies it.
 *
 * Floating-point environment: round to nearest, and denormals kept (not flushed to zero).
 * libogc starts a Wii program's main thread with FPSCR[NI] set, which flushes denormals; clear
 * it (test/wii/wii_main.c shows how) before relying on bit-exact results there.
 *
 * The functions. The C library's sinf and friends differ between Apple's libm, MinGW's, newlib
 * on the Wii and Emscripten's musl, often by an ulp, so code that must replay identically can't
 * use them. These are built only from + - * /, integer arithmetic and sqrtf, which IEEE 754 and C
 * define exactly. Each one takes a float, works in double inside, and rounds to float once at the
 * end. README.md has the accuracy figures: over the sweeps in test/test_trig.c the largest error
 * against double-precision libm is 0.5 ulp to seven decimal places, and all but one result is the
 * correctly rounded float. Nothing allocates and there's no state. */
#ifndef SB_SAMEBITS_H
#define SB_SAMEBITS_H

#include <stdint.h>

/* The version, in semantic versioning terms (CHANGELOG.md): a new function raises the minor
 * number, and any change to what an existing function returns raises the major number.
 * SB_VERSION_NUMBER packs it as major << 16 | minor << 8 | patch for comparisons, and
 * sb_version() returns the number the library was compiled with, which differs from the header's
 * if the two are out of step. */
#define SB_VERSION_MAJOR 1
#define SB_VERSION_MINOR 1
#define SB_VERSION_PATCH 0
#define SB_VERSION "1.1.0"
/* No casts, so it works in #if as well as in C. */
#define SB_VERSION_NUMBER (SB_VERSION_MAJOR * 65536 + SB_VERSION_MINOR * 256 + SB_VERSION_PATCH)

/* Which results the functions in this header give. It goes up by one whenever any of them returns
 * something different for any input, fixes included, and stays put for changes that keep every
 * result and for new functions. Two programs with the same revision get the same results, so
 * networked peers can compare it and replays can record it. The one exception is the sign and
 * payload of a NaN, which the hardware picks. The other headers have their own,
 * SB_FX_REVISION, SB_F64_REVISION and SB_OPS_REVISION. A plain integer, usable in #if. */
#define SB_F32_REVISION 1

#ifdef __cplusplus
extern "C" {
#endif

uint32_t sb_version(void);

#define SB_PI 3.14159265358979323846f
#define SB_TAU 6.28318530717958647692f
#define SB_HALF_PI 1.57079632679489661923f

/* Trigonometry, in radians. Arguments are reduced exactly for any finite input, so sin(1e30f) is
 * as good as sin(1.0f).
 *
 * Special values follow C99 Annex F: NaN in gives NaN out, sin, cos and tan of infinity are
 * NaN, the inverse functions of an argument outside [-1, 1] are NaN, and sb_atan2f handles
 * signed zeros and infinities the way atan2 does. Which NaN comes out isn't specified. */
float sb_sinf(float x);
float sb_cosf(float x);
/* Both at once, with one argument reduction; the results equal sb_sinf's and sb_cosf's. */
void sb_sincosf(float x, float* out_sin, float* out_cos);
float sb_tanf(float x);
/* In [-pi/2, pi/2]. */
float sb_atanf(float x);
/* The angle of (x, y) from the +x axis, in [-pi, pi]. */
float sb_atan2f(float y, float x);
/* In [-pi/2, pi/2]. */
float sb_asinf(float x);
/* In [0, pi]. */
float sb_acosf(float x);

/* 2 to the power x, over the whole float range. It overflows to +infinity from x = 128 up, and
 * underflows through the denormals to +0 at x = -150 and below (2^-150 is halfway to the smallest
 * denormal and rounds to even). sb_exp2f(0) and sb_exp2f(-0) are exactly 1, and every integer x
 * gives the exact power of two. +infinity gives +infinity, -infinity gives +0, and NaN gives a
 * NaN. */
float sb_exp2f(float x);

#ifdef __cplusplus
}
#endif

#endif
