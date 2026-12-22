/* Deterministic trigonometry. See samebits/samebits.h.
 *
 * Everything is computed in double from the float argument and rounded to float once. Doubles
 * are IEEE binary64 on every target this library builds for, and with -ffp-contract=off each + - * /
 * rounds the same way everywhere, so the result is bit-identical. The only library call is
 * sqrtf, which IEEE 754 requires to be correctly rounded (root.h has another way to the same bits).
 *
 * Argument reduction for sin, cos and tan finds k and r with x = k * pi/2 + r and |r| <= pi/4.
 * Below 2^18 that's Cody and Waite's method, with pi/2 split into three doubles, the first two
 * short enough that k times them is exact. From 2^18 up it's Payne and Hanek's: the float's
 * 24-bit significand times a 96-bit window of the bits of 2/pi, in integer arithmetic, keeping
 * only the part of the product below 4 (the rest is whole turns).
 *
 * The polynomials are Taylor series, cut off where the next term is below 1e-14 relative to the
 * result; in double that leaves the final rounding to float as the only error that shows.
 *
 * Every constant here was printed by scripts/gen_trig_constants.py, which works pi out from
 * Machin's formula in integer arithmetic. */
#include "samebits/samebits.h"

#include "root.h"

#include <stdint.h>
#include <string.h>

#define PI_D 3.141592653589793
#define PIO2_D 1.5707963267948966
#define TWO_OVER_PI_D 0.6366197723675814

/* pi/2 = PIO2_1 + PIO2_2 + PIO2_3, the first two with 33 significant bits, so k * PIO2_1 and
 * k * PIO2_2 are exact for |k| < 2^20 */
#define PIO2_1 1.5707963267341256
#define PIO2_2 6.077100506303966e-11
#define PIO2_3 2.0222662487959506e-21

/* Below this, Cody-Waite; from here up, Payne-Hanek. 2^18. */
#define REDUCE_BIG 262144.0f

/* The bits of 2/pi after the binary point, 32 to a word, after one word of zeros so a window
 * may start a little before the first bit. */
static const uint32_t two_over_pi[13] = {
    0x00000000u, 0xA2F9836Eu, 0x4E441529u, 0xFC2757D1u, 0xF534DDC0u, 0xDB629599u, 0x3C439041u,
    0xFE5163ABu, 0xDEBBC561u, 0xB7246E3Au, 0x424DD2E0u, 0x06492EEAu, 0x09D1921Cu,
};

/* atan(i/8) for i = 0..8 */
static const double atan_eighths[9] = {
    0.0,
    0.12435499454676144,
    0.24497866312686414,
    0.35877067027057225,
    0.4636476090008061,
    0.5585993153435624,
    0.6435011087932844,
    0.7188299996216245,
    0.7853981633974483,
};

static uint32_t float_bits(float x) {
  uint32_t u;
  memcpy(&u, &x, sizeof u);
  return u;
}

/* 32 bits of the padded table starting at bit `pos`, counting from 0 at the top of word 0. */
static uint32_t pi_window(int pos) {
  int w = pos >> 5, s = pos & 31;
  if (s == 0) return two_over_pi[w];
  return (two_over_pi[w] << s) | (two_over_pi[w + 1] >> (32 - s));
}

/* For |x| >= REDUCE_BIG and finite: the quadrant (mod 4) and r in [-pi/4, pi/4]. */
static int reduce_large(float x, double* out_r) {
  uint32_t bits = float_bits(x) & 0x7FFFFFFFu;
  uint32_t m = (bits & 0x7FFFFFu) | 0x800000u;
  int e = (int)(bits >> 23) - 150; /* |x| = m * 2^e, and e >= -5 here */

  /* x * 2/pi = m * sum_j b_j 2^(e - j), with b_j the j-th bit of 2/pi after the point. Bits
   * with j <= e - 2 give multiples of 4, so the window starts at j = e - 1. In the padded table
   * bit j sits at position j + 31. */
  int pos = e - 1 + 31;
  uint64_t w0 = pi_window(pos), w1 = pi_window(pos + 32), w2 = pi_window(pos + 64);

  /* S = m * (w0:w1:w2), a 120-bit number. Bit j0 of 2/pi has weight 2^(e - j0) = 2 in the
   * product, and it's the top bit of a 96-bit window, so x * 2/pi = S * 2^-94 (mod 4). */
  uint64_t p0 = m * w0, p1 = m * w1, p2 = m * w2;
  uint64_t lo = p2, hi = 0;
  uint64_t add = p1 << 32;
  lo += add;
  hi += (p1 >> 32) + (lo < add ? 1u : 0u);
  hi += p0;

  /* bits 94 and 95 of S are the quadrant; bits 0 to 93 are the fraction */
  int q = (int)((hi >> 30) & 3u);
  uint64_t fhi = hi & 0x3FFFFFFFu, flo = lo;
  int negative = 0;
  if (fhi & 0x20000000u) {
    /* fraction >= 1/2: round up to the next quadrant and take 2^94 - fraction */
    q = (q + 1) & 3;
    negative = 1;
    flo = ~flo + 1u;
    fhi = (~fhi + (flo == 0 ? 1u : 0u)) & 0x3FFFFFFFu;
  }
  /* fhi:flo / 2^94, converted from 32-bit pieces so no 64-bit integer goes to double */
  double f = ((double)(uint32_t)fhi * 4294967296.0 + (double)(uint32_t)(flo >> 32)) * 4294967296.0 +
             (double)(uint32_t)flo;
  f *= 5.048709793414476e-29; /* 2^-94 */
  double r = f * PIO2_D;
  *out_r = negative ? -r : r;
  return q;
}

/* x = q * pi/2 + r, for finite x */
static int reduce(float x, double* out_r) {
  float ax = x < 0.0f ? -x : x;
  if (ax < REDUCE_BIG) {
    double xd = x;
    double t = xd * TWO_OVER_PI_D;
    int k = (int)(t >= 0.0 ? t + 0.5 : t - 0.5);
    double kd = (double)k;
    *out_r = ((xd - kd * PIO2_1) - kd * PIO2_2) - kd * PIO2_3;
    return k & 3;
  }
  int q = reduce_large(x, out_r);
  if (x < 0.0f) {
    *out_r = -*out_r;
    q = (4 - q) & 3;
  }
  return q;
}

static double sin_poly(double r) {
  double r2 = r * r;
  double p = 1.6059043836821613e-10;
  p = p * r2 + -2.505210838544172e-08;
  p = p * r2 + 2.7557319223985893e-06;
  p = p * r2 + -0.0001984126984126984;
  p = p * r2 + 0.008333333333333333;
  p = p * r2 + -0.16666666666666666;
  return r + r * r2 * p;
}

static double cos_poly(double r) {
  double r2 = r * r;
  double p = -1.1470745597729725e-11;
  p = p * r2 + 2.08767569878681e-09;
  p = p * r2 + -2.755731922398589e-07;
  p = p * r2 + 2.48015873015873e-05;
  p = p * r2 + -0.001388888888888889;
  p = p * r2 + 0.041666666666666664;
  return 1.0 - 0.5 * r2 + r2 * r2 * p;
}

static int finite_f(float x) { return x - x == 0.0f; }

void sb_sincosf(float x, float* out_sin, float* out_cos) {
  if (!finite_f(x)) {
    float nan = x - x;
    if (out_sin) *out_sin = nan;
    if (out_cos) *out_cos = nan;
    return;
  }
  if (x == 0.0f) {
    /* sin keeps the sign of a zero, which the polynomial would lose */
    if (out_sin) *out_sin = x;
    if (out_cos) *out_cos = 1.0f;
    return;
  }
  double r;
  int q = reduce(x, &r);
  double s = sin_poly(r), c = cos_poly(r);
  double rs, rc;
  switch (q) {
    case 0: rs = s, rc = c; break;
    case 1: rs = c, rc = -s; break;
    case 2: rs = -s, rc = -c; break;
    default: rs = -c, rc = s; break;
  }
  if (out_sin) *out_sin = (float)rs;
  if (out_cos) *out_cos = (float)rc;
}

float sb_sinf(float x) {
  if (!finite_f(x)) return x - x;
  if (x == 0.0f) return x;
  double r;
  int q = reduce(x, &r);
  double v = q & 1 ? cos_poly(r) : sin_poly(r);
  return (float)(q & 2 ? -v : v);
}

float sb_cosf(float x) {
  if (!finite_f(x)) return x - x;
  if (x == 0.0f) return 1.0f;
  double r;
  int q = reduce(x, &r) + 1;
  double v = q & 1 ? cos_poly(r) : sin_poly(r);
  return (float)(q & 2 ? -v : v);
}

float sb_tanf(float x) {
  if (!finite_f(x)) return x - x;
  if (x == 0.0f) return x;
  double r;
  int q = reduce(x, &r);
  double s = sin_poly(r), c = cos_poly(r);
  return (float)((q & 1) ? -c / s : s / c);
}

/* atan(t) for 0 <= t <= 1: atan(t) = atan(i/8) + atan(u) with u = (t - i/8) / (1 + t * i/8)
 * and i the nearest eighth, which leaves |u| <= 1/16 for the series. */
static double atan_core(double t) {
  int i = (int)(t * 8.0 + 0.5);
  double c = (double)i * 0.125;
  double u = (t - c) / (1.0 + t * c);
  double u2 = u * u;
  double p = -0.09090909090909091;
  p = p * u2 + 0.1111111111111111;
  p = p * u2 + -0.14285714285714285;
  p = p * u2 + 0.2;
  p = p * u2 + -0.3333333333333333;
  return atan_eighths[i] + (u + u * u2 * p);
}

/* atan(num / den) for num, den >= 0, not both zero, either of them possibly infinite. */
static double atan_ratio(double num, double den) {
  if (num <= den) return atan_core(num / den);
  return PIO2_D - atan_core(den / num);
}

static int sign_bit(float x) { return (int)(float_bits(x) >> 31); }

float sb_atanf(float x) {
  if (x != x) return x + x;
  double ax = x < 0.0f ? -(double)x : (double)x;
  double a = ax <= 1.0 ? atan_core(ax) : PIO2_D - atan_core(1.0 / ax);
  return (float)(sign_bit(x) ? -a : a);
}

float sb_atan2f(float y, float x) {
  if (x != x || y != y) return x + y;
  int ny = sign_bit(y), nx = sign_bit(x);
  double a;
  if (y == 0.0f) {
    a = nx ? PI_D : 0.0;
  } else {
    double ay = ny ? -(double)y : (double)y, ax = nx ? -(double)x : (double)x;
    if (ay == ax) {
      /* covers both infinite, where the ratio would be NaN */
      a = 0.7853981633974483;
    } else {
      a = atan_ratio(ay, ax);
    }
    if (nx) a = PI_D - a;
  }
  return (float)(ny ? -a : a);
}

/* sqrt(1 - x^2) for |x| <= 1, in double: (1 - x)(1 + x) is exact for a float x, and one Newton
 * step from sqrtf's answer takes it to about 48 good bits. */
static double cos_from_sin(double ax) {
  double w = (1.0 - ax) * (1.0 + ax);
  double s = (double)sb__root((float)w);
  if (s > 0.0) s = 0.5 * (s + w / s);
  return s;
}

float sb_asinf(float x) {
  if (!(x >= -1.0f && x <= 1.0f)) return (x - x) / (x - x);
  double ax = x < 0.0f ? -(double)x : (double)x;
  double a = atan_ratio(ax, cos_from_sin(ax));
  return (float)(sign_bit(x) ? -a : a);
}

float sb_acosf(float x) {
  if (!(x >= -1.0f && x <= 1.0f)) return (x - x) / (x - x);
  double ax = x < 0.0f ? -(double)x : (double)x;
  double a = atan_ratio(cos_from_sin(ax), ax);
  return (float)(x < 0.0f ? PI_D - a : a);
}
