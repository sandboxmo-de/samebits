/* Compares src/root.h with sqrtf: every float in [1, 4), then 300,000 of any bits. Returns how many differ. */
#ifndef SB_ROOT_CHECK_H
#define SB_ROOT_CHECK_H

#include <stdint.h>
#include <string.h>

#include "../src/root.h"

static uint32_t root_check_bits(float x) {
  uint32_t u;
  memcpy(&u, &x, sizeof u);
  return u;
}

static unsigned long root_check(void) {
  unsigned long bad = 0;
  uint32_t seed = 12345u;
  for (uint32_t u = 0x3f800000u; u < 0x40800000u + 300000u; u++) {
    uint32_t v = u;
    if (u >= 0x40800000u) v = seed = seed * 1664525u + 1013904223u;
    float x;
    memcpy(&x, &v, sizeof x);
    float a = sb__root(x), b = sqrtf(x);
    if (root_check_bits(a) != root_check_bits(b) && !(a != a && b != b)) bad++;
  }
  return bad;
}

#endif
