/* The base-2 exponential. See samebits/samebits.h.
 *
 * x = k + r with k the nearest integer and |r| <= 1/2, both exact in double since x is a float
 * well inside double's range. Then 2^x = 2^r * 2^k: 2^r = 1 + r * q(r) with q a polynomial,
 * and 2^k is put together from its exponent bits. For every x that gets this far 2^k is a
 * normal double, so the multiply only shifts the exponent and the conversion to float is the
 * one rounding, including when the result is a float denormal.
 *
 * q is a degree-10 near-minimax fit to (2^r - 1) / r on [-1/2, 1/2], printed by
 * scripts/gen_exp_constants.py 10. Its error is about 2e-17 of 2^r, under the rounding of the
 * double arithmetic. With r = 0 the result is exactly 2^k, so integer x is exact. */
#include "samebits/samebits.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

/* 2^k for -1022 <= k <= 1023 */
static double pow2_int(int k) {
  uint64_t bits = (uint64_t)(k + 1023) << 52;
  double d;
  memcpy(&d, &bits, sizeof d);
  return d;
}

float sb_exp2f(float x) {
  if (x != x) return x + x;
  if (x >= 128.0f) return HUGE_VALF;
  /* below -151, 2^x is under a quarter of the smallest denormal */
  if (x < -151.0f) return 0.0f;
  double xd = x;
  int k = (int)(xd >= 0.0 ? xd + 0.5 : xd - 0.5);
  double r = xd - (double)k;
  double q = 4.4558180309131894e-10;
  q = q * r + 7.0725862145606216e-09;
  q = q * r + 1.0178057086967843e-07;
  q = q * r + 1.3215442586429446e-06;
  q = q * r + 1.5252733841558449e-05;
  q = q * r + 0.00015403530441738847;
  q = q * r + 0.0013333558146406469;
  q = q * r + 0.009618129107606887;
  q = q * r + 0.055504108664821625;
  q = q * r + 0.24022650695910097;
  q = q * r + 0.6931471805599453;
  return (float)((1.0 + r * q) * pow2_int(k));
}
