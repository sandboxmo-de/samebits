/* Double-precision exp, exp2, log, log2 and pow. See samebits/f64.h, and docs/f64.md for the error
 * analysis.
 *
 * Table methods after Tang ("Table-driven implementation of the exponential function in IEEE
 * floating-point arithmetic", 1989, and the paper on the logarithm, 1990).
 *
 * exp: x = (64 k + j) ln2/64 + r with |r| < 0.0055, and e^x = 2^k 2^(j/64) e^r.
 *
 * exp2: the same with x = (64 k + j)/64 + t and r = t ln 2, and correctly rounded: when the result
 * is too close to halfway between two doubles for that to decide, exp2_second works it out again
 * in 128-bit integers.
 *
 * log: x = 2^k m, with m in about [0.7, 1.41), and a table gives c near 1/m, short enough that
 * r = m c - 1 is exact, so ln x = k ln 2 - ln c + ln(1 + r) with |r| < 1/128. In the two
 * intervals next to 1, c is 1, so r = x - 1 and nothing cancels.
 *
 * pow: e^(y ln |x|), with ln |x| and the product as double-doubles. */
#include "f64_internal.h"
#include "f64_exp_tables.h"

/* 2^k (h + l), rounded once, for h + l between 0.99 and 2.01 and -1077 <= k <= 1024 */
static inline double scale_round(double h, double l, int k) {
  if (k >= -1021 && k <= 1023) return f64_round(h, l) * f64_pow2(k);
  if (k > 0) return f64_round(h, l) * f64_pow2(1023) * 2.0;
  /* The result may be subnormal, a multiple of 2^-1074. With v = 2^(k + 1022) (h + l) below 1,
   * 1 + v is rounded to a multiple of 2^-52, which times 2^-1022 is where the result's last bit
   * is, and taking the 1 away again is exact. */
  double up = f64_pow2(k + 1022);
  F64dd s = f64_sum_ordered(h, l);
  s.h *= up;
  s.l *= up;
  if (s.h >= 1.0) return f64_round(s.h, s.l) * f64_pow2(-1022);
  F64dd w = f64_sum_ordered(1.0, s.h);
  return (f64_round(w.h, w.l + s.l) - 1.0) * f64_pow2(-1022);
}

/* 2^(j/64) e^r, for |r| < 0.0055, as a table value and what to add to it */
static inline F64dd exp_parts(int j, double r) {
  F64dd s;
  double z = r * r;
  double p = r + z * ((EX_0 + r * EX_1) + z * ((EX_2 + r * EX_3) + z * EX_4));
  s.h = exp_hi[j];
  s.l = exp_lo[j] + exp_hi[j] * p;
  return s;
}

/* 2^(n/64) e^r */
static inline double exp_finish(double n, double r) {
  int kj = (int)n;
  int j = kj & 63, k = (kj - j) / 64;
  F64dd s = exp_parts(j, r);
  return scale_round(s.h, s.l, k);
}

/* e^(h + l), for |h| < 800 and l below about an ulp of h */
static inline double exp_core(double h, double l) {
  double n = f64_nearest(h * INV_LN2_64);
  return exp_finish(n, ((h - n * LN2_64_A) - n * LN2_64_B) + l); /* the first difference is exact */
}

double sb_f64_exp(double x) {
  if (x != x) return f64_nan();
  if (x > 710.0) return f64_inf();
  if (x < -746.0) return 0.0;
  return exp_core(x, 0.0);
}

/* A 128-bit integer, for the fixed-point numbers of exp2_second. "Q126" and so on in the comments
 * give the number of fraction bits. */
typedef struct U128 {
  uint64_t h, l;
} U128;

/* a * b / 2^128, too small by less than 3 */
static inline U128 u128_mul_high(U128 a, U128 b) {
  U128 r;
  uint64_t m1 = f64_mul_high(a.h, b.l), m2 = f64_mul_high(a.l, b.h);
  r.l = a.h * b.h;
  r.h = f64_mul_high(a.h, b.h);
  r.l += m1;
  r.h += r.l < m1;
  r.l += m2;
  r.h += r.l < m2;
  return r;
}

/* 2^x correctly rounded, for -1075 < x < 1024 that isn't an integer, with |x| > 2^-55. Integer
 * arithmetic only.
 *
 * With x = k + f and 0 < f < 1, 2^f is 2^(i/8) 2^(m/64) e^y, where i and m are the first six bits of
 * f and y is the rest of it times ln 2, below 2^-6.5. That gives 2^f to 2^-121, which
 * scripts/gen_f64_tables.py checks, and Lefevre and Muller found that 2^-113 is enough to round it
 * the right way for every double. The same goes for subnormal results; see docs/f64.md. */
static F64_NOINLINE double exp2_second(double x) {
  double ax = f64_abs(x);
  int k = (int)ax;
  double frac = ax - (double)k; /* exact */
  uint64_t u = f64_bits(frac);
  /* frac = m 2^(e - 1075), at least 2^-55 with its last bit no lower than 2^-107, so in Q128 it's
   * m shifted left by 21 to 75 bits */
  uint64_t m = (u & 0xFFFFFFFFFFFFFull) | 0x10000000000000ull;
  int s = (int)(u >> 52) - 947;
  U128 f;
  if (s >= 64) {
    f.h = m << (s - 64);
    f.l = 0;
  } else {
    f.h = m >> (64 - s);
    f.l = m << s;
  }
  if (x < 0.0) {
    k = -k - 1;
    f.l = ~f.l + 1u;
    f.h = ~f.h + (f.l == 0 ? 1u : 0u);
  }
  U128 a, b, y;
  int i = (int)(f.h >> 61);
  a.h = exp2_eighth[i][0], a.l = exp2_eighth[i][1];
  i = (int)(f.h >> 58) & 7;
  b.h = exp2_64th[i][0], b.l = exp2_64th[i][1];
  /* the rest of f, in Q134, times ln 2 in Q128 */
  y.h = (f.h << 6) | (f.l >> 58);
  y.l = f.l << 6;
  b = u128_mul_high(a, b); /* Q126 */
  a.h = LN2_Q128_H, a.l = LN2_Q128_L;
  y = u128_mul_high(y, a); /* Q134 */
  /* (e^y - 1) / y by its Taylor series: the high terms in 64 bits, Q78, then in Q126 */
  uint64_t t = exp2_high[0];
  for (i = 1; i < 7; i++) t = exp2_high[i] + (f64_mul_high(t, y.h) >> 6);
  a.h = t >> 16;
  a.l = t << 48;
  for (i = 0; i < 7; i++) {
    a = u128_mul_high(a, y);
    a.l = (a.l >> 6) | (a.h << 58);
    a.h >>= 6;
    a.l += exp2_low[i][1];
    a.h += exp2_low[i][0] + (a.l < exp2_low[i][1]);
  }
  /* e^y in Q126, then 2^f in Q124 */
  a = u128_mul_high(a, y);
  a.l = (a.l >> 6) | (a.h << 58);
  a.h = (a.h >> 6) + 0x4000000000000000ull;
  a = u128_mul_high(a, b);
#ifdef SB_F64_PROBE
  sb_f64_second_steps++;
#endif
  /* The result has 52 bits after the leading one, or for a subnormal as many as reach down to
   * 2^-1074, 0 included. Adding half a unit and dropping the rest rounds it. A carry out of the
   * top goes into the exponent field, where it belongs. */
  int drop = k >= -1022 ? 8 : 8 - 1022 - k;
  uint64_t r = (a.h + ((uint64_t)1 << (drop - 1))) >> drop;
  if (k >= -1022) r += (uint64_t)(k + 1022) << 52;
  return f64_from_bits(r);
}

/* 2^k (s.h + s.l) for k <= -1022, where the result may be subnormal: the method of scale_round
 * with exp2's rounding test */
static F64_NOINLINE double exp2_small(double x, F64dd s, int k) {
  double up = f64_pow2(k + 1022);
  double err = EXP2_ERR * up;
  s.h *= up;
  s.l *= up;
  if (s.h < 1.0) {
    F64dd w = f64_sum_ordered(1.0, s.h);
    s.h = w.h;
    s.l += w.l;                      /* rounded, by less than 2^-105 */
    err += 4.930380657631324e-32;    /* 2^-104 */
    double low = s.h + (s.l - err), high = s.h + (s.l + err);
    return low == high ? (low - 1.0) * f64_pow2(-1022) : exp2_second(x);
  }
  if (s.h + (s.l - err) != s.h + (s.l + err)) return exp2_second(x);
  return s.h * f64_pow2(-1022);
}

double sb_f64_exp2(double x) {
  if (x != x) return f64_nan();
  if (x >= 1024.0) return f64_inf();
  if (x <= -1075.0) return 0.0; /* 2^-1075 is halfway to the smallest subnormal */
  double n = f64_nearest(x * 64.0);
  int kj = (int)n;
  int j = kj & 63, k = (kj - j) / 64;
  F64dd s = exp_parts(j, (x - n * 0.015625) * LN2); /* the difference is exact */
  f64_probe(s.h, s.l);
  s = f64_sum_ordered(s.h, s.l);
  if (k < -1021) return exp2_small(x, s, k);
  /* The exact value is within EXP2_ERR of s.h + s.l. When both ends of that interval round to the
   * same double, so does everything between them, and it's s.h. */
  if (s.h + (s.l - EXP2_ERR) != s.h + (s.l + EXP2_ERR)) return exp2_second(x);
  if (k > 1023) return s.h * f64_pow2(1023) * 2.0;
  return s.h * f64_pow2(k);
}

/* x = 2^k m and the table's interval for m */
typedef struct LogParts {
  double k, r;
  int j;
} LogParts;

/* For finite x > 0 */
static inline LogParts log_split(double x) {
  LogParts p;
  uint64_t u = f64_bits(x);
  int k = -1023;
  if (u < 0x10000000000000ull) {
    u = f64_bits(x * 4503599627370496.0); /* 2^52 */
    k -= 52;
  }
  k += (int)(u >> 52);
  p.j = (int)(u >> 45) & 127;
  int up = p.j >= LOG_HALVE;
  p.k = (double)(k + up);
  u = (u & 0xFFFFFFFFFFFFFull) | ((uint64_t)(1023 - up) << 52);
  double m = f64_from_bits(u), mh = f64_from_bits(u & 0xFFFFFFFFF8000000ull);
  double c = log_c[p.j];
  /* c has at most 9 bits, so both products are exact, and m c - 1 fits a double */
  p.r = (c * mh - 1.0) + c * (m - mh);
  return p;
}

/* ln(1 + r) - r, for |r| < 1/128 */
static inline double log1p_tail(double r) {
  double z = r * r;
  return z * r * ((LG_0 + r * LG_1) + z * ((LG_2 + r * LG_3) + z * (LG_4 + r * LG_5))) - 0.5 * z;
}

/* Handles what isn't a finite positive number: returns 1 with the result in *out. */
static inline int log_special(double x, double* out) {
  uint64_t u = f64_bits(x);
  if (u - 1u < 0x7FEFFFFFFFFFFFFFull) return 0;
  if (x == 0.0)
    *out = -f64_inf();
  else if (u == 0x7FF0000000000000ull)
    *out = x;
  else
    *out = f64_nan();
  return 1;
}

double sb_f64_log(double x) {
  double v;
  if (log_special(x, &v)) return v;
  LogParts p = log_split(x);
  /* the first sum is exact, and either 0 or larger than r */
  F64dd s = f64_sum_ordered(p.k * LN2_A + log_t[p.j][0], p.r);
  return f64_round(s.h, s.l + ((p.k * LN2_B + log_t[p.j][1]) + log1p_tail(p.r)));
}

double sb_f64_log2(double x) {
  double v;
  if (log_special(x, &v)) return v;
  LogParts p = log_split(x);
  /* ln m, times 1 / ln 2, plus k; for a power of two ln m is 0 and only k is left */
  F64dd s = f64_sum_ordered(log_t[p.j][0], p.r);
  s = f64_sum_ordered(s.h, s.l + (log_t[p.j][1] + log1p_tail(p.r)));
  F64dd t = f64_mul(s.h, INV_LN2_HI);
  t.l += s.h * INV_LN2_LO + s.l * INV_LN2_HI;
  s = f64_sum_ordered(p.k, t.h);
  return f64_round(s.h, s.l + t.l);
}

/* ln x for finite x > 0, off by less than 2^-67 of its value */
static inline F64dd log_wide(double x) {
  LogParts p = log_split(x);
  double r = p.r;
  F64dd s = f64_sum_ordered(p.k * LN2_A + log_t[p.j][0], r);
  F64dd z = f64_mul(r, r);
  F64dd t = f64_sum_ordered(s.h, -0.5 * z.h);
  double cube = z.h * r *
                ((LP_0 + r * LP_1) + z.h * ((LP_2 + r * LP_3) + z.h * ((LP_4 + r * LP_5) + z.h * LP_6)));
  double tail = ((s.l + t.l) + ((p.k * LN2_B + log_t[p.j][1]) - 0.5 * z.l)) + cube;
  return f64_sum_ordered(t.h, tail);
}

/* 0 when the finite nonzero y isn't an integer, 1 when it's odd, 2 when it's even */
static inline int integer_kind(double y) {
  uint64_t u = f64_bits(y);
  int e = (int)((u >> 52) & 0x7FFu) - 1023;
  if (e < 0) return 0;
  if (e > 52) return 2;
  uint64_t unit = (uint64_t)1 << (52 - e);
  if (u & (unit - 1u)) return 0;
  if (e == 0) return 1; /* 1 itself, whose leading bit isn't stored */
  return (u & unit) ? 1 : 2;
}

double sb_f64_pow(double x, double y) {
  if (y == 0.0 || x == 1.0) return 1.0;
  if (x != x || y != y) return f64_nan();
  const double inf = f64_inf();
  double ax = f64_abs(x), ay = f64_abs(y);
  int neg = f64_sign(x) && ay != inf && integer_kind(y) == 1;
  if (ax == 0.0 || ax == inf) return f64_neg_if((ax == 0.0) == (y > 0.0) ? 0.0 : inf, neg);
  if (ay == inf) return ax == 1.0 ? 1.0 : (ax > 1.0) == (y > 0.0) ? inf : 0.0;
  if (x < 0.0 && integer_kind(y) == 0) return f64_nan();
  if (ax == 1.0) return neg ? -1.0 : 1.0;
  /* |ln ax| is between 2^-53 and 745, so past these y ln ax is out of range or next to nothing */
  if (ay > 36893488147419103232.0) return f64_neg_if((ax > 1.0) == (y > 0.0) ? inf : 0.0, neg); /* 2^65 */
  if (ay < 8.470329472543003e-22) return neg ? -1.0 : 1.0;                                    /* 2^-70 */
  F64dd l = log_wide(ax);
  F64dd p = f64_mul(y, l.h);
  p.l += y * l.l;
  if (p.h > 710.0) return f64_neg_if(inf, neg);
  if (p.h < -746.0) return f64_neg_if(0.0, neg);
  return f64_neg_if(exp_core(p.h, p.l), neg);
}
