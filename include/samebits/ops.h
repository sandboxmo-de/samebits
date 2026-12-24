/* samebits/ops.h: what an interpreter's or compiler's arithmetic means, one inline function for each
 * operation, so that an interpreter, a code generator's fallbacks and constant folding share one
 * definition and get the same bits on every platform. The integer half is samebits/ops_int.h.
 *
 * A plain float + - * / or square root is one IEEE 754 operation, and the function is that operation:
 * it compiles to the processor's instruction. The others settle what C or the hardware leaves open.
 *
 *   to_i32, to_i64, to_u32    toward zero; NaN is 0, and past either end is the nearest end. A u32 is
 *                             its bits in an int32_t.
 *   fmod                      exact, with a's sign, as C's fmod. fmod(a, 0) is a NaN.
 *   mod                       a - floor(a / b) * b, in those steps
 *   floor, ceil, trunc        exact; a zero keeps its sign, and ceil(-0.5) is -0
 *   round                     halves away from zero
 *   min, max                  a, unless b is smaller (larger). So min(NaN, 1) is a NaN, min(1, NaN) is
 *                             1, and of two zeros a stays.
 *   clamp(x, lo, hi)          x < lo ? lo : x > hi ? hi : x
 *   sign                      -1, 0 or 1, and 0 for a NaN
 *   fract, mix, step, smoothstep   the formulas beside them
 *   bits                      the value's bits, with every NaN as SB_OPS_NAN64 or SB_OPS_NAN32
 *
 * Which NaN an operation gives is up to the processor, so a program that lets a NaN's bits be seen,
 * by storing, hashing or sending them, puts them through sb_f64_bits or sb_f32_bits there.
 *
 * What the code that includes this has to do (samebits/samebits.h has the details):
 *   - compile without floating-point contraction: mod, mix and smoothstep multiply and then add
 *   - run with round to nearest and denormals kept. On a Wii that means clearing FPSCR[NI] on each
 *     thread; sb_ops_environment_ok() says whether it's right.
 * A compiler that works in more than the type's precision, as x87 does, is refused. */
#ifndef SB_OPS_H
#define SB_OPS_H

#include <float.h>
#include <math.h>
#include <string.h>

#include "samebits/ops_int.h"

#if defined(FLT_EVAL_METHOD) && (FLT_EVAL_METHOD == 1 || FLT_EVAL_METHOD == 2)
#error "samebits/ops.h needs float and double arithmetic in their own precision (on 32-bit x86, SSE2)"
#endif
#if defined(__FAST_MATH__)
#error "samebits/ops.h doesn't work with -ffast-math"
#endif

/* The bits every NaN gets from sb_f64_bits and sb_f32_bits. */
#define SB_OPS_NAN64 0x7FF8000000000000ull
#define SB_OPS_NAN32 0x7FC00000u

/* ---- double */

static inline double sb_f64_from_bits(uint64_t u) {
  double x;
  memcpy(&x, &u, sizeof x);
  return x;
}
static inline uint64_t sb_f64_bits(double x) {
  uint64_t u;
  if (x != x) return SB_OPS_NAN64;
  memcpy(&u, &x, sizeof u);
  return u;
}

static inline double sb_f64_add(double a, double b) { return a + b; }
static inline double sb_f64_sub(double a, double b) { return a - b; }
static inline double sb_f64_mul(double a, double b) { return a * b; }
static inline double sb_f64_div(double a, double b) { return a / b; }
static inline double sb_f64_neg(double a) { return -a; }
static inline double sb_f64_sqrt(double a) { return sqrt(a); }

/* Adding 2^52 leaves no room for a fraction, so it rounds to a whole number. */
static inline double sb_f64_floor(double x) {
#if defined(__aarch64__) || defined(__wasm__) || defined(__SSE4_1__)
  return __builtin_floor(x); /* one instruction */
#else
  const double big = 4503599627370496.0;
  double t;
  if (!(x < big && x > -big)) return x; /* whole already, or a NaN */
  t = x >= 0.0 ? (x + big) - big : (x - big) + big;
  if (t > x) t -= 1.0;
  return t == x ? x : t; /* x itself, for -0 */
#endif
}
static inline double sb_f64_ceil(double x) { return -sb_f64_floor(-x); }
static inline double sb_f64_trunc(double x) { return x >= 0.0 ? sb_f64_floor(x) : sb_f64_ceil(x); }
static inline double sb_f64_round(double x) {
  double t = sb_f64_trunc(x), d = x - t; /* exact */
  return d >= 0.5 ? t + 1.0 : d <= -0.5 ? t - 1.0 : t;
}

/* Long division in binary, a bit at a time for the difference in exponents. */
static inline double sb_f64_fmod(double a, double b) {
  const uint64_t top = 0x8000000000000000ull, one = 0x0010000000000000ull;
  uint64_t ua, ub, sign;
  int ea, eb;
  memcpy(&ua, &a, sizeof ua);
  memcpy(&ub, &b, sizeof ub);
  sign = ua & top;
  ua &= ~top;
  ub &= ~top;
  if (ub == 0 || ua >= 0x7FF0000000000000ull || ub > 0x7FF0000000000000ull) return sb_f64_from_bits(SB_OPS_NAN64);
  if (ua < ub) return a;
  ea = (int)(ua >> 52);
  eb = (int)(ub >> 52);
  ua &= one - 1;
  ub &= one - 1;
  /* give both a leading 1; for a denormal that takes exponents below the lowest */
  if (ea) ua |= one;
  else for (ea = 1; ua < one; ea--) ua <<= 1;
  if (eb) ub |= one;
  else for (eb = 1; ub < one; eb--) ub <<= 1;
  for (;;) {
    if (ua >= ub) ua -= ub;
    if (ea == eb || ua == 0) break;
    ua <<= 1;
    ea--;
  }
  if (ua == 0) return sb_f64_from_bits(sign);
  for (; ua < one && eb > 1; eb--) ua <<= 1;
  if (eb < 1) ua >>= 1 - eb; /* a denormal again; the bits that go are 0 */
  else if (ua >= one) ua += (uint64_t)(eb - 1) << 52; /* the leading 1 adds the last one */
  return sb_f64_from_bits(ua | sign);
}
static inline double sb_f64_mod(double a, double b) { return a - sb_f64_floor(a / b) * b; }

static inline double sb_f64_min(double a, double b) { return b < a ? b : a; }
static inline double sb_f64_max(double a, double b) { return b > a ? b : a; }
static inline double sb_f64_clamp(double x, double lo, double hi) { return x < lo ? lo : x > hi ? hi : x; }
static inline double sb_f64_sign(double x) { return (double)((x > 0.0) - (x < 0.0)); }
static inline double sb_f64_abs(double x) { return fabs(x); }
static inline double sb_f64_fract(double x) { return x - sb_f64_floor(x); }
static inline double sb_f64_mix(double a, double b, double t) { return a + (b - a) * t; }
static inline double sb_f64_step(double edge, double x) { return x < edge ? 0.0 : 1.0; }
static inline double sb_f64_smoothstep(double e0, double e1, double x) {
  double t = (x - e0) / (e1 - e0);
  t = t > 0.0 ? (t < 1.0 ? t : 1.0) : 0.0; /* a NaN goes to 0 */
  return t * t * (3.0 - 2.0 * t);
}

static inline int32_t sb_f64_to_i32(double x) {
  if (x > -2147483649.0 && x < 2147483648.0) return (int32_t)x;
  return x > 0.0 ? INT32_MAX : x < 0.0 ? INT32_MIN : 0;
}
static inline int64_t sb_f64_to_i64(double x) {
  if (x >= -9223372036854775808.0 && x < 9223372036854775808.0) return (int64_t)x;
  return x > 0.0 ? INT64_MAX : x < 0.0 ? INT64_MIN : 0;
}
static inline int32_t sb_f64_to_u32(double x) {
  if (x > -1.0 && x < 4294967296.0) return (int32_t)(uint32_t)x;
  return x > 0.0 ? -1 : 0;
}
static inline double sb_u32_to_f64(int32_t a) { return (double)(uint32_t)a; }
static inline double sb_i32_to_f64(int32_t a) { return (double)a; }
static inline double sb_i64_to_f64(int64_t a) { return (double)a; }

/* ---- float */

static inline float sb_f32_from_bits(uint32_t u) {
  float x;
  memcpy(&x, &u, sizeof x);
  return x;
}
static inline uint32_t sb_f32_bits(float x) {
  uint32_t u;
  if (x != x) return SB_OPS_NAN32;
  memcpy(&u, &x, sizeof u);
  return u;
}

static inline float sb_f32_add(float a, float b) { return a + b; }
static inline float sb_f32_sub(float a, float b) { return a - b; }
static inline float sb_f32_mul(float a, float b) { return a * b; }
static inline float sb_f32_div(float a, float b) { return a / b; }
static inline float sb_f32_neg(float a) { return -a; }
static inline float sb_f32_min(float a, float b) { return b < a ? b : a; }
static inline float sb_f32_max(float a, float b) { return b > a ? b : a; }
static inline int32_t sb_f32_to_i32(float x) { return sb_f64_to_i32((double)x); }
static inline float sb_i32_to_f32(int32_t a) { return (float)a; }
static inline float sb_f64_to_f32(double a) { return (float)a; }
static inline double sb_f32_to_f64(float a) { return (double)a; }

/* Whether this thread's floating point rounds to nearest and keeps denormals, and the build doesn't
 * fuse a multiply and an add. The volatiles make it look at the processor and not at the compiler. */
static inline int sb_ops_environment_ok(void) {
  volatile double tiny = 2.2250738585072014e-308, half = 0.5, one = 1.0, bit = 1.1102230246251565e-16;
  volatile float tinyf = 1.17549435e-38f, halff = 0.5f;
  volatile double a = 1.0 + 1.0 / 134217728.0, c = -(1.0 + 1.0 / 67108864.0); /* a * a is -c + 2^-54 */
  volatile double d = tiny * half, up = one + bit, down = -one - bit, m = a * a + c;
  volatile float f = tinyf * halff;
  volatile double above = one + 3.0 * bit; /* halfway, and up is the even one */
  return d != 0.0 && f != 0.0f && up == 1.0 && down == -1.0 && above == 1.0 + 4.0 * 1.1102230246251565e-16 && m == 0.0;
}

#endif
