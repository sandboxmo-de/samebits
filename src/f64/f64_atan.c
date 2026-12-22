/* Double-precision atan, atan2, asin and acos. See samebits/f64.h, and docs/f64.md for the error
 * analysis.
 *
 * atan2 and atan bring the angle to atan(n / d) with 0 <= n <= d, by the symmetries of the
 * octants. With c = i/64 the nearest table point to n / d,
 *   atan(n / d) = atan c + atan u,  u = (n - c d) / (d + c n),  |u| <= 1/128,
 * the subtraction formula of the tangent, where n - c d is exact and a short series does for
 * atan u. Below 15/128 a longer series in n / d is used without the table.
 *
 * asin and acos use a polynomial for |x| <= 1/2, and beyond it the half-angle identity
 * acos x = 2 asin(sqrt((1 - x) / 2)), as in Cody and Waite (1980), with the square root as a
 * double-double. */
#include "f64_internal.h"
#include "f64_atan_tables.h"

#include <math.h>

/* atan t - t, for 0 <= t < 0.118 */
static inline double atan_small(double t) {
  double z = t * t, z2 = z * z;
  return t * z * (((AT_0 + z * AT_1) + z2 * (AT_2 + z * AT_3)) + z2 * z2 * ((AT_4 + z * AT_5) + z2 * (AT_6 + z * AT_7)));
}

/* atan c_i + atan u */
static inline F64dd atan_table(int i, double u) {
  double z = u * u;
  F64dd a;
  a.h = atan_hi[i];
  a.l = atan_lo[i] + (u + u * z * (AU_0 + z * (AU_1 + z * AU_2)));
  return a;
}

/* n - c d, exactly, for c = i/64 the nearest table point to n / d: c has at most 7 bits, so its
 * products with the two halves of d are exact, and the difference fits a double */
static inline double table_rest(double n, double c, double d) {
  double dh = f64_from_bits(f64_bits(d) & 0xFFFFFFFFFFFF0000ull);
  return (n - c * dh) - c * (d - dh);
}

double sb_f64_atan(double x) {
  double ax = f64_abs(x);
  if (x != x) return f64_nan();
  /* x - x^3/3 rounds to x */
  if (ax < 7.450580596923828e-09) return x; /* 2^-27 */
  int neg = f64_sign(x);
  if (ax <= 1.0) {
    double point = f64_nearest(ax * 64.0);
    int i = (int)point;
    if (i < 8) return f64_neg_if(f64_round(ax, atan_small(ax)), neg);
    double c = point * 0.015625;
    F64dd a = atan_table(i, (ax - c) / (1.0 + c * ax));
    return f64_neg_if(f64_round(a.h, a.l), neg);
  }
  if (ax >= 1152921504606846976.0) return f64_neg_if(PIO2_HI, neg); /* 2^60 */
  /* pi/2 - atan(1 / ax) */
  double t = 1.0 / ax;
  double point = f64_nearest(t * 64.0);
  int i = (int)point;
  F64dd a;
  if (i < 8) {
    a.h = t;
    a.l = atan_small(t);
  } else {
    double c = point * 0.015625;
    a = atan_table(i, table_rest(1.0, c, ax) / (ax + c));
  }
  F64dd s = f64_sum_ordered(PIO2_HI, -a.h);
  return f64_neg_if(f64_round(s.h, s.l + (PIO2_LO - a.l)), neg);
}

double sb_f64_atan2(double y, double x) {
  if (x != x || y != y) return f64_nan();
  double ax = f64_abs(x), ay = f64_abs(y);
  int xneg = f64_sign(x), yneg = f64_sign(y);
  if (ay == 0.0) return f64_neg_if(xneg ? PI_HI : 0.0, yneg);
  if (ax == 0.0) return f64_neg_if(PIO2_HI, yneg);
  const double inf = f64_inf();
  if (ax == inf || ay == inf) {
    if (ax != inf) return f64_neg_if(PIO2_HI, yneg);
    if (ay != inf) return f64_neg_if(xneg ? PI_HI : 0.0, yneg);
    /* pi/4 or 3 pi/4 */
    F64dd q = f64_sum_ordered(PIO2_HI, 0.5 * PIO2_HI);
    return f64_neg_if(xneg ? f64_round(q.h, q.l + 1.5 * PIO2_LO) : 0.5 * PIO2_HI, yneg);
  }
  int swap = ay > ax;
  double n = swap ? ax : ay, d = swap ? ay : ax;
  double t = n / d;
  int plain = !swap && !xneg; /* the result is atan(t) itself, however small */
  /* atan t rounds as t does; one division, so a subnormal result is rounded once */
  if (plain && t < 7.450580596923828e-09) return f64_neg_if(t, yneg);
  /* keep the products below away from overflow and underflow */
  if (d > 9.7453140114e+288) { /* 2^960 */
    n *= 7.888609052210118e-31;      /* 2^-100 */
    d *= 7.888609052210118e-31;
  } else if (d < 1.1830521861667747e-271) { /* 2^-900 */
    n *= 1.6069380442589903e+60;            /* 2^200 */
    d *= 1.6069380442589903e+60;
  }
  double point = f64_nearest(t * 64.0);
  int i = (int)point;
  F64dd a;
  if (i < 8) {
    a.h = t;
    a.l = atan_small(t);
    if (plain) {
      /* the rounding error of the division counts here; next to pi/2 it doesn't */
      F64dd p = f64_mul(t, d);
      a.l += ((n - p.h) - p.l) / d;
    }
  } else {
    double c = point * 0.015625;
    a = atan_table(i, table_rest(n, c, d) / (d + c * n));
  }
  if (!plain) {
    /* pi/2 - a or pi/2 + a past the diagonals, pi - a next to the negative x axis */
    double sum_h = swap && xneg ? a.h : -a.h, sum_l = swap && xneg ? a.l : -a.l;
    F64dd s = f64_sum_ordered(swap ? PIO2_HI : PI_HI, sum_h);
    a.h = s.h;
    a.l = s.l + ((swap ? PIO2_LO : PI_LO) + sum_l);
  }
  return f64_neg_if(f64_round(a.h, a.l), yneg);
}

/* z times the polynomial with asin s = s + s * asin_poly(s^2), for z <= 1/4 */
static inline double asin_poly(double z) {
  double z2 = z * z, z4 = z2 * z2;
  double a = (AS_0 + z * AS_1) + z2 * (AS_2 + z * AS_3);
  double b = (AS_4 + z * AS_5) + z2 * (AS_6 + z * AS_7);
  double c = (AS_8 + z * AS_9) + z2 * ((AS_10 + z * AS_11) + z2 * (AS_12 + z * AS_13));
  return z * (a + z4 * (b + z4 * c));
}

/* asin(sqrt z) for 2^-54 <= z <= 1/4, as a double-double. sqrtf gives 24 bits of the root, which
 * square exactly in double, one Newton step makes that 47, and a second finds the rest from the
 * exact remainder. */
static inline F64dd asin_sqrt(double z) {
  double y = (double)sqrtf((float)z);
  double half_inv = 0.5 / y;
  F64dd s;
  s.h = y + (z - y * y) * half_inv;
  F64dd p = f64_mul(s.h, s.h);
  double low = ((z - p.h) - p.l) * half_inv;
  s.l = low + (s.h + low) * asin_poly(z);
  return s;
}

double sb_f64_asin(double x) {
  double ax = f64_abs(x);
  if (!(ax <= 1.0)) return f64_nan();
  if (ax <= 0.5) {
    /* x + x^3/6 rounds to x */
    if (ax < 7.450580596923828e-09) return x; /* 2^-27 */
    return f64_round(x, x * asin_poly(x * x));
  }
  int neg = f64_sign(x);
  if (ax == 1.0) return f64_neg_if(PIO2_HI, neg);
  /* pi/2 - 2 asin(sqrt((1 - ax) / 2)) */
  F64dd a = asin_sqrt((1.0 - ax) * 0.5);
  F64dd s = f64_sum_ordered(PIO2_HI, -2.0 * a.h);
  return f64_neg_if(f64_round(s.h, s.l + (PIO2_LO - 2.0 * a.l)), neg);
}

double sb_f64_acos(double x) {
  double ax = f64_abs(x);
  if (!(ax <= 1.0)) return f64_nan();
  if (ax <= 0.5) {
    F64dd s = f64_sum_ordered(PIO2_HI, -x);
    return f64_round(s.h, s.l + (PIO2_LO - x * asin_poly(x * x)));
  }
  if (ax == 1.0) return x < 0.0 ? PI_HI : 0.0;
  F64dd a = asin_sqrt((1.0 - ax) * 0.5);
  if (x > 0.0) return f64_round(2.0 * a.h, 2.0 * a.l);
  F64dd s = f64_sum_ordered(PI_HI, -2.0 * a.h);
  return f64_round(s.h, s.l + (PI_LO - 2.0 * a.l));
}
