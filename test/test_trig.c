/* The float trigonometry against the C library's double-precision functions, as the reference.
 *
 * Errors are in ulps of the float result: |result - reference| over the spacing of floats at the
 * reference value. Every function is swept over evenly spaced arguments in its main range and
 * over a stride through all float bit patterns; the largest error has to stay below
 * MAX_ULP. `sb_test_trig -v` prints the table that README.md quotes. */
#include "check.h"

#include <stdint.h>
#include <stdlib.h>

#define MAX_ULP 0.52
#define PI_D 3.14159265358979323846

static float from_bits(uint32_t u) {
  float f;
  memcpy(&f, &u, sizeof f);
  return f;
}

static double ulp_of(double ref) {
  int e;
  frexp(ref, &e); /* ref = m * 2^e with 0.5 <= |m| < 1, so a float's spacing there is 2^(e - 24) */
  if (e - 24 < -149) e = -149 + 24;
  return ldexp(1.0, e - 24);
}

typedef struct Stat {
  const char* name;
  double max_ulp;
  float worst_x, worst_y;
  long count;
  long off; /* results that aren't the reference rounded to float */
} Stat;

static void note(Stat* s, double got, double ref, float x, float y) {
  s->count++;
  if (isnan(ref)) {
    if (!isnan(got)) {
      printf("%s(%.9g, %.9g): expected NaN, got %.9g\n", s->name, x, y, got);
      check_failures++;
    }
    return;
  }
  /* a float result can't hold more than FLT_MAX; tan never gets there */
  double err = fabs(got - ref) / ulp_of(ref);
  if ((float)got != (float)ref) s->off++;
  if (err > s->max_ulp) s->max_ulp = err, s->worst_x = x, s->worst_y = y;
}

typedef float (*F1)(float);
typedef double (*D1)(double);

static void sweep1(Stat* s, F1 f, D1 d, float lo, float hi, long n, uint32_t bit_stride) {
  for (long i = 0; i <= n; i++) {
    float x = lo + (hi - lo) * (float)((double)i / (double)n);
    note(s, f(x), d(x), x, 0);
  }
  if (bit_stride) {
    for (uint64_t u = 0; u < 0x100000000ull; u += bit_stride) {
      float x = from_bits((uint32_t)u);
      if (isnan(x)) continue;
      note(s, f(x), d(x), x, 0);
    }
  }
}

static void report(const Stat* s, int verbose) {
  if (verbose) {
    printf("%-8s max %.7f ulp, %ld of %ld not the rounded reference (worst at x = %.9g", s->name, s->max_ulp,
           s->off, s->count, s->worst_x);
    if (s->worst_y != 0) printf(", y = %.9g", s->worst_y);
    printf(")\n");
  }
  if (!(s->max_ulp < MAX_ULP)) {
    printf("%s: %.4f ulp is over the limit of %.2f\n", s->name, s->max_ulp, MAX_ULP);
    check_failures++;
  }
}

static void special_values(void) {
  /* signed zeros */
  CHECK(signbit(sb_sinf(-0.0f)) && sb_sinf(-0.0f) == 0);
  CHECK(sb_cosf(-0.0f) == 1.0f);
  CHECK(signbit(sb_tanf(-0.0f)));
  CHECK(signbit(sb_atanf(-0.0f)));
  CHECK(signbit(sb_asinf(-0.0f)));
  CHECK(sb_acosf(1.0f) == 0.0f && !signbit(sb_acosf(1.0f)));
  CHECK(sb_acosf(-1.0f) == SB_PI);
  CHECK(sb_asinf(1.0f) == SB_HALF_PI);
  /* NaN and out of range */
  CHECK(isnan(sb_sinf(INFINITY)) && isnan(sb_cosf(-INFINITY)) && isnan(sb_tanf(INFINITY)));
  CHECK(isnan(sb_sinf(NAN)) && isnan(sb_atanf(NAN)) && isnan(sb_atan2f(NAN, 1)));
  CHECK(isnan(sb_asinf(1.0000001f)) && isnan(sb_acosf(-2.0f)) && isnan(sb_asinf(INFINITY)));
  CHECK(sb_atanf(INFINITY) == SB_HALF_PI && sb_atanf(-INFINITY) == -SB_HALF_PI);
  /* atan2's corners, as C99 Annex F lists them */
  CHECK(sb_atan2f(0.0f, 1.0f) == 0.0f && !signbit(sb_atan2f(0.0f, 1.0f)));
  CHECK(signbit(sb_atan2f(-0.0f, 1.0f)));
  CHECK(sb_atan2f(0.0f, -0.0f) == SB_PI);
  CHECK(sb_atan2f(-0.0f, -0.0f) == -SB_PI);
  CHECK(sb_atan2f(0.0f, 0.0f) == 0.0f);
  CHECK(sb_atan2f(-0.0f, -1.0f) == -SB_PI);
  CHECK(sb_atan2f(1.0f, 0.0f) == SB_HALF_PI);
  CHECK(sb_atan2f(-1.0f, -0.0f) == -SB_HALF_PI);
  CHECK(sb_atan2f(INFINITY, INFINITY) == (float)(PI_D / 4));
  CHECK(sb_atan2f(-INFINITY, -INFINITY) == (float)(-3 * PI_D / 4));
  CHECK(sb_atan2f(1.0f, -INFINITY) == SB_PI);
  CHECK(sb_atan2f(-1.0f, INFINITY) == 0.0f && signbit(sb_atan2f(-1.0f, INFINITY)));
  CHECK(sb_atan2f(INFINITY, 5.0f) == SB_HALF_PI);
  /* denormals pass through sin, tan, atan and asin unchanged */
  float den = from_bits(0x00000123u);
  CHECK(sb_sinf(den) == den && sb_tanf(den) == den && sb_atanf(den) == den && sb_asinf(den) == den);
  /* sincos agrees with sin and cos */
  for (uint32_t u = 0; u < 0x7F800000u; u += 0x10001u) {
    float x = from_bits(u), s, c;
    sb_sincosf(x, &s, &c);
    if (memcmp(&s, &(float){sb_sinf(x)}, 4) || memcmp(&c, &(float){sb_cosf(x)}, 4)) {
      printf("sincos(%.9g) differs\n", x);
      check_failures++;
      break;
    }
  }
}

int main(int argc, char** argv) {
  int verbose = argc > 1 && strcmp(argv[1], "-v") == 0;
  special_values();
  /* a sine or a cosine alone is the one the pair gives */
  for (uint32_t u = 0; u < 0xffffff00u; u += 251u) {
    float x, s, c, one;
    memcpy(&x, &u, 4);
    sb_sincosf(x, &s, &c);
    one = sb_sinf(x);
    CHECK(!memcmp(&one, &s, 4) || (one != one && s != s));
    one = sb_cosf(x);
    CHECK(!memcmp(&one, &c, 4) || (one != one && c != c));
  }

  /* every 251st float bit pattern: about 17 million arguments, both signs, all exponents */
  const uint32_t stride = 251;
  Stat s_sin = {"sin", 0, 0, 0, 0, 0}, s_cos = {"cos", 0, 0, 0, 0, 0}, s_tan = {"tan", 0, 0, 0, 0, 0};
  Stat s_atan = {"atan", 0, 0, 0, 0, 0}, s_asin = {"asin", 0, 0, 0, 0, 0}, s_acos = {"acos", 0, 0, 0, 0, 0};
  Stat s_atan2 = {"atan2", 0, 0, 0, 0, 0};
  sweep1(&s_sin, sb_sinf, sin, -20.0f, 20.0f, 4000000, stride);
  sweep1(&s_cos, sb_cosf, cos, -20.0f, 20.0f, 4000000, stride);
  sweep1(&s_tan, sb_tanf, tan, -20.0f, 20.0f, 4000000, stride);
  sweep1(&s_atan, sb_atanf, atan, -20.0f, 20.0f, 4000000, stride);
  sweep1(&s_asin, sb_asinf, asin, -1.0f, 1.0f, 4000000, stride);
  sweep1(&s_acos, sb_acosf, acos, -1.0f, 1.0f, 4000000, stride);
  /* the big-argument reduction, densely, around where it takes over and far out */
  sweep1(&s_sin, sb_sinf, sin, 262000.0f, 263000.0f, 200000, 0);
  sweep1(&s_cos, sb_cosf, cos, 1e9f, 1.0001e9f, 200000, 0);
  sweep1(&s_tan, sb_tanf, tan, 1e30f, 1.0001e30f, 200000, 0);
  /* arguments very close to multiples of pi/2, where reduction loses the most bits */
  {
    static const float hard[] = {1.5707964f, 3.1415927f, 4.712389f, 6.2831855f, 355.0f, 103993.0f,
                                 16367173.0f * 4722366482869645213696.0f /* 16367173 * 2^72 */, 8.5e37f};
    for (size_t i = 0; i < sizeof hard / sizeof hard[0]; i++) {
      uint32_t u;
      memcpy(&u, &hard[i], 4);
      for (int k = -64; k <= 64; k++) {
        float x = from_bits(u + (uint32_t)k);
        note(&s_sin, sb_sinf(x), sin(x), x, 0);
        note(&s_cos, sb_cosf(x), cos(x), x, 0);
        note(&s_tan, sb_tanf(x), tan(x), x, 0);
      }
    }
  }
  /* atan2 on a grid of angles and magnitudes, and on pairs of bit patterns */
  for (int i = 0; i <= 2000; i++) {
    for (int j = 0; j <= 2000; j++) {
      float y = -10.0f + 0.01f * (float)i, x = -10.0f + 0.01f * (float)j;
      note(&s_atan2, sb_atan2f(y, x), atan2(y, x), x, y);
    }
  }
  for (uint64_t u = 0; u < 0x100000000ull; u += 65521u * 3u) {
    for (uint64_t w = 7; w < 0x100000000ull; w += 65519u * 5u) {
      float y = from_bits((uint32_t)u), x = from_bits((uint32_t)w);
      if (isnan(x) || isnan(y)) continue;
      note(&s_atan2, sb_atan2f(y, x), atan2(y, x), x, y);
    }
  }

  report(&s_sin, verbose);
  report(&s_cos, verbose);
  report(&s_tan, verbose);
  report(&s_atan, verbose);
  report(&s_atan2, verbose);
  report(&s_asin, verbose);
  report(&s_acos, verbose);
  return check_done("test_trig");
}
