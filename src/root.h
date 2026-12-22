/* The square root of a float, correctly rounded, as sqrtf's is.
 *
 * The Wii's processor has no square root instruction, and the C library's sqrtf works it out a bit at a time. With
 * SB_WII_ROOT on, the Wii build starts from the processor's reciprocal square root estimate instead and refines it
 * in double. Two of Newton's steps and a correction leave an error of a few units in a double's last place. The root of
 * a float in [1, 4) is never closer than 2^-50 to the middle between two floats, so rounding once gives the nearest
 * one, whatever the estimate was. test/root_check.h compares every float in [1, 4), which stand for all exponents. */
#ifndef SB_ROOT_H
#define SB_ROOT_H

#include <math.h>

#if defined(SB_WII_ROOT) && defined(__PPC__) && (defined(GEKKO) || defined(__wii__))
static inline float sb__root(float x) {
  if (!(x > 0.0f && x <= 3.4028234664e38f)) return sqrtf(x);
  double d = x, y;
  __asm__("frsqrte %0,%1" : "=f"(y) : "f"(d));
  double h = 0.5 * d;
  y = y * (1.5 - h * y * y);
  y = y * (1.5 - h * y * y);
  double s = d * y;
  s = s + 0.5 * y * (d - s * s);
  return (float)s;
}
#else
static inline float sb__root(float x) { return sqrtf(x); }
#endif

#endif
