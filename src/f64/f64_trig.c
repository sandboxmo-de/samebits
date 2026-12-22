/* Double-precision sin, cos and tan. See samebits/f64.h, and docs/f64.md for the error analysis.
 *
 * The argument is reduced to x = q pi/2 + r with |r| <= pi/4, r as a double-double:
 *   |x| <= pi/4       r = x.
 *   |x| < 2^20        Cody and Waite's method (Software Manual for the Elementary Functions,
 *                     1980), with pi/2 in parts short enough that q times each is exact. When r
 *                     comes out small, more of pi/2 is subtracted.
 *   larger            Payne and Hanek's ("Radian reduction for trigonometric arguments", 1983):
 *                     the significand times a 192-bit window of the bits of 2/pi, in integers.
 *
 * Then with a = i/64 the nearest table point to |r| and d = |r| - a,
 *   sin r = sin a + (cos a sin d + sin a (cos d - 1))
 *   cos r = cos a + (cos a (cos d - 1) - sin a sin d)
 * where |d| <= 1/128, so everything in parentheses is a small correction to the table's value and
 * its rounding errors hardly count. Close to 0, where sin a would be no larger than the
 * correction, sin is a polynomial in r instead. tan is the quotient of the two as double-doubles. */
#include "f64_internal.h"
#include "f64_trig_tables.h"

/* 64 bits of two_over_pi from bit `pos`, counting from 0 at the top of the first word */
static uint64_t pi_window(int pos) {
  const uint32_t* w = two_over_pi + (pos >> 5);
  int s = pos & 31;
  return ((((uint64_t)w[0] << 32) | w[1]) << s) | ((uint64_t)w[2] >> (32 - s));
}

/* For finite ax >= 2^20: the quadrant mod 4, and r. */
static int reduce_large(double ax, F64dd* r) {
  uint64_t bits = f64_bits(ax);
  uint64_t m = (bits & 0xFFFFFFFFFFFFFull) | 0x10000000000000ull;
  int e = (int)(bits >> 52) - 1075; /* ax = m 2^e, and e >= -32 */

  /* ax * 2/pi = m * sum of b_j 2^(e - j), with b_j the j-th bit of 2/pi after the point. The bits
   * with j < e - 1 only add multiples of 4, so the window starts at j = e - 1, and its 192 bits
   * reach down to where what's left out is below 2^-137. Bit j is at position j + 63. */
  int pos = e + 62;
  uint64_t w0 = pi_window(pos), w1 = pi_window(pos + 64), w2 = pi_window(pos + 128);

  /* s2:s1:s0 = m * (w0:w1:w2) mod 2^192, which is (ax * 2/pi mod 4) * 2^190 */
  uint64_t s0 = m * w2;
  uint64_t lo = m * w1, c = f64_mul_high(m, w2);
  uint64_t s1 = lo + c;
  uint64_t s2 = m * w0 + f64_mul_high(m, w1) + (s1 < lo ? 1u : 0u);

  int q = (int)(s2 >> 62);
  s2 &= 0x3FFFFFFFFFFFFFFFull;
  int negative = 0;
  if (s2 >> 61) {
    /* the fraction is at least 1/2: go to the next quadrant and take 1 - fraction */
    q = (q + 1) & 3;
    negative = 1;
    s0 = ~s0 + 1u;
    s1 = ~s1 + (s0 == 0 ? 1u : 0u);
    s2 = (~s2 + (s0 == 0 && s1 == 0 ? 1u : 0u)) & 0x3FFFFFFFFFFFFFFFull;
  }

  /* Shift the leading one up to bit 63 of s2. No double comes closer to a multiple of pi/2 than
   * about 2^-61, so it's in s2 or near the top of s1, and 96 good bits follow. */
  int shift = 0;
  if (s2 == 0) {
    s2 = s1;
    s1 = s0;
    shift = 64;
  }
  int n = 0;
  uint64_t t = s2;
  for (int step = 32; step; step >>= 1) {
    if (!(t >> (64 - step))) {
      t <<= step;
      n += step;
    }
  }
  if (n) s2 = (s2 << n) | (s1 >> (64 - n));
  s1 <<= n;
  shift += n;

  /* s2 + s1 2^-64 from 32-bit pieces, so no 64-bit integer is converted to double, times pi/2 */
  F64dd f = f64_sum_ordered((double)(uint32_t)(s2 >> 32) * 4294967296.0, (double)(uint32_t)s2);
  f.l += (double)(uint32_t)(s1 >> 32) * 2.3283064365386963e-10; /* 2^-32 */
  F64dd p = f64_mul(f.h, PIO2_HI);
  p.l += f.h * PIO2_LO + f.l * PIO2_HI;
  double scale = f64_pow2(-62 - shift);
  if (negative) scale = -scale;
  r->h = p.h * scale;
  r->l = p.l * scale;
  return q;
}

/* ax = q pi/2 + r for finite ax >= 0; returns q mod 4 */
static inline int reduce(double ax, F64dd* r) {
  if (ax <= PIO4) {
    r->h = ax;
    r->l = 0.0;
    return 0;
  }
  if (!(ax < 1048576.0)) return reduce_large(ax, r);
  double k = f64_nearest(ax * TWO_OVER_PI);
  int q = (int)k & 3;
  double t = ax - k * PIO2_A; /* exact */
  double w = k * PIO2_B;      /* exact */
  double h = t - w;
  if (h > 0.000244140625 || h < -0.000244140625) { /* 2^-12; |w| < 2^-14, so |t| > |w| */
    *r = f64_sum_ordered(h, ((t - h) - w) - k * PIO2_CD);
    return q;
  }
  F64dd a = f64_sum(t, -w);
  F64dd b = f64_sum(a.h, -(k * PIO2_C));
  *r = f64_sum(b.h, (a.l + b.l) - k * PIO2_D);
  return q;
}

/* sin(r.h + r.l) for 0 <= r.h, up to a little over pi/4 */
static inline F64dd sin_kernel(F64dd r) {
  F64dd out;
  double n = f64_nearest(r.h * 64.0);
  int i = (int)n;
  if (i < 8) {
    double z = r.h * r.h;
    out.h = r.h;
    out.l = r.l + r.h * z * ((SR_0 + z * SR_1) + z * z * ((SR_2 + z * SR_3) + z * z * SR_4));
    return out;
  }
  double d = (r.h - n * 0.015625) + r.l;
  double z = d * d;
  double sd = d + d * z * (SD_0 + z * SD_1);
  double cd = z * (z * (CD_0 + z * CD_1) - 0.5);
  out.h = sc_hi[i][0];
  out.l = sc_lo[i][0] + (sc_hi[i][1] * sd + sc_hi[i][0] * cd);
  return out;
}

/* cos(r.h + r.l), the same way */
static inline F64dd cos_kernel(F64dd r) {
  F64dd out;
  double n = f64_nearest(r.h * 64.0);
  int i = (int)n;
  double d = (r.h - n * 0.015625) + r.l;
  double z = d * d;
  double sd = d + d * z * (SD_0 + z * SD_1);
  double cd = z * (z * (CD_0 + z * CD_1) - 0.5);
  out.h = sc_hi[i][1];
  out.l = sc_lo[i][1] + (sc_hi[i][1] * cd - sc_hi[i][0] * sd);
  return out;
}

/* Makes r.h >= 0 and returns 1 if that took a change of sign. */
static inline int fold_sign(F64dd* r) {
  int neg = f64_sign(r->h);
  r->h = f64_neg_if(r->h, neg);
  r->l = f64_neg_if(r->l, neg);
  return neg;
}

/* finite, by the exponent */
static inline int is_finite(double ax) { return f64_bits(ax) < 0x7FF0000000000000ull; }

double sb_f64_sin(double x) {
  double ax = f64_abs(x);
  /* x - x^3/6 rounds to x */
  if (ax < 7.450580596923828e-09) return x; /* 2^-27 */
  if (!is_finite(ax)) return f64_nan();
  F64dd r;
  int q = reduce(ax, &r);
  int neg = fold_sign(&r);
  F64dd v = (q & 1) ? cos_kernel(r) : sin_kernel(r);
  if (q & 1) neg = 0;
  return f64_neg_if(f64_round(v.h, v.l), neg ^ (q >> 1) ^ f64_sign(x));
}

double sb_f64_cos(double x) {
  double ax = f64_abs(x);
  if (!is_finite(ax)) return f64_nan();
  F64dd r;
  int q = reduce(ax, &r);
  int neg = fold_sign(&r);
  F64dd v = (q & 1) ? sin_kernel(r) : cos_kernel(r);
  if (!(q & 1)) neg = 0;
  /* cos(r + q pi/2) is cos r, -sin r, -cos r, sin r */
  return f64_neg_if(f64_round(v.h, v.l), neg ^ ((q >> 1) ^ (q & 1)));
}

void sb_f64_sincos(double x, double* s, double* c) {
  double ax = f64_abs(x), rs, rc;
  if (ax < 7.450580596923828e-09) {
    rs = x;
    rc = 1.0;
  } else if (!is_finite(ax)) {
    rs = rc = f64_nan();
  } else {
    F64dd r;
    int q = reduce(ax, &r);
    int neg = fold_sign(&r);
    F64dd vs = sin_kernel(r), vc = cos_kernel(r);
    double sr = f64_neg_if(f64_round(vs.h, vs.l), neg), cr = f64_round(vc.h, vc.l);
    rs = f64_neg_if((q & 1) ? cr : sr, (q >> 1) ^ f64_sign(x));
    rc = f64_neg_if((q & 1) ? sr : cr, (q >> 1) ^ (q & 1));
  }
  if (s) *s = rs;
  if (c) *c = rc;
}

double sb_f64_tan(double x) {
  double ax = f64_abs(x);
  if (ax < 7.450580596923828e-09) return x;
  if (!is_finite(ax)) return f64_nan();
  F64dd r;
  int q = reduce(ax, &r);
  int neg = fold_sign(&r);
  F64dd s = sin_kernel(r), c = cos_kernel(r);
  s = f64_sum_ordered(s.h, s.l);
  c = f64_sum_ordered(c.h, c.l);
  if (q & 1) {
    /* tan(r + pi/2) = -cos r / sin r */
    F64dd t = s;
    s = c;
    c = t;
    neg ^= 1;
  }
  /* s / c: a first quotient, and what it misses from the remainder, which is exact to first order */
  double inv = 1.0 / c.h;
  double t = s.h * inv;
  F64dd p = f64_mul(t, c.h);
  double rest = ((s.h - p.h) - p.l) + (s.l - t * c.l);
  return f64_neg_if(f64_round(t, rest * inv), neg ^ f64_sign(x));
}
