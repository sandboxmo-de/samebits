/* sb_exp2f against the C library's double-precision exp2 as the reference.
 *
 * Errors are in ulps of the float result, as in test_trig.c. By default the sweep takes every
 * 61st float in [-150, 128] of both signs (about 37 million); `sb_test_exp -v` takes every float
 * there (about 2.25 billion) and prints the table README.md quotes, for the whole range and for
 * [-10, 10] on its own. */
#include "check.h"

#include <stdint.h>
#include <stdlib.h>

#define MAX_ULP 0.52

static float from_bits(uint32_t u) {
  float f;
  memcpy(&f, &u, sizeof f);
  return f;
}

static uint32_t to_bits(float f) {
  uint32_t u;
  memcpy(&u, &f, sizeof u);
  return u;
}

static double ulp_of(double ref) {
  int e;
  frexp(ref, &e);
  if (e - 24 < -149) e = -149 + 24;
  return ldexp(1.0, e - 24);
}

typedef struct Stat {
  const char* name;
  double max_ulp;
  float worst_x;
  long long count, off;
} Stat;

static void note(Stat* s, float x) {
  float got = sb_exp2f(x);
  double ref = exp2((double)x);
  s->count++;
  if ((float)ref != got) s->off++;
  if ((float)ref > 3.4028235e38f) {
    /* rounds to infinity; sb_exp2f has to as well */
    if (!(got > 3.4028235e38f)) {
      printf("exp2(%.9g): expected infinity, got %.9g\n", x, got);
      check_failures++;
    }
    return;
  }
  double err = fabs((double)got - ref) / ulp_of(ref);
  if (err > s->max_ulp) s->max_ulp = err, s->worst_x = x;
}

/* every `stride`-th float from +0 up to `top` and from -0 down to `bottom` */
static void sweep(Stat* s, float bottom, float top, uint32_t stride) {
  for (uint64_t u = 0; u <= to_bits(top); u += stride) note(s, from_bits((uint32_t)u));
  for (uint64_t u = 0x80000000u; u <= to_bits(bottom); u += stride) note(s, from_bits((uint32_t)u));
}

static void report(const Stat* s, int verbose) {
  if (verbose) {
    printf("%-14s max %.7f ulp, %lld of %lld not the rounded reference (worst at x = %.9g)\n", s->name,
           s->max_ulp, s->off, s->count, s->worst_x);
  }
  if (!(s->max_ulp < MAX_ULP)) {
    printf("%s: %.4f ulp is over the limit of %.2f\n", s->name, s->max_ulp, MAX_ULP);
    check_failures++;
  }
}

static void special_values(void) {
  CHECK(sb_exp2f(0.0f) == 1.0f && sb_exp2f(-0.0f) == 1.0f);
  CHECK(isnan(sb_exp2f(NAN)));
  CHECK(sb_exp2f(INFINITY) == INFINITY);
  CHECK(sb_exp2f(-INFINITY) == 0.0f && !signbit(sb_exp2f(-INFINITY)));
  CHECK(sb_exp2f(128.0f) == INFINITY && sb_exp2f(1e30f) == INFINITY);
  CHECK(sb_exp2f(-1e30f) == 0.0f);
  /* integers are exact, through the denormals; 2^-150 is a tie that rounds to even, 0 */
  for (int k = -149; k <= 127; k++) {
    if (sb_exp2f((float)k) != (float)ldexp(1.0, k)) {
      printf("exp2(%d) isn't exact\n", k);
      check_failures++;
    }
  }
  CHECK(sb_exp2f(-150.0f) == 0.0f && sb_exp2f(-151.0f) == 0.0f);
  CHECK(sb_exp2f(-149.99f) == from_bits(1u));
  /* the largest float below 128 is still finite, and correctly rounded */
  float below = from_bits(to_bits(128.0f) - 1u);
  CHECK(sb_exp2f(below) == (float)exp2((double)below));
  CHECK(sb_exp2f(0.5f) == (float)1.4142135623730951);
  CHECK(sb_exp2f(-1.0f) == 0.5f);
}

int main(int argc, char** argv) {
  int verbose = argc > 1 && strcmp(argv[1], "-v") == 0;
  special_values();
  uint32_t stride = verbose ? 1u : 61u;
  Stat all = {"[-150, 128]", 0, 0, 0, 0}, near = {"[-10, 10]", 0, 0, 0, 0};
  sweep(&all, -150.0f, 128.0f, stride);
  sweep(&near, -10.0f, 10.0f, stride);
  report(&all, verbose);
  report(&near, verbose);
  return check_done("test_exp");
}
