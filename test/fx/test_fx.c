/* The fx module: every sine and cosine of one turn and every exp2 input from -18.0 to 16.0
 * against digests of the correctly rounded results (test/fx/fx_expected.h, from
 * scripts/gen_fx_tables.py), the properties samebits/fx.h promises, and, as a second opinion, the
 * host C library's double sin and exp2 rounded to Q16. `sb_test_fx -v` prints the error table. */
#include "../check.h"

#include <stdint.h>
#include <stdlib.h>

#include "samebits/fx.h"
#include "fx_expected.h"

static uint64_t fnv_start(void) { return 0xCBF29CE484222325ull; }

static uint64_t fnv_u32(uint64_t h, uint32_t u) {
  for (int i = 0; i < 4; i++) {
    h ^= (u >> (8 * i)) & 0xFFu;
    h *= 0x100000001B3ull;
  }
  return h;
}

/* Digests of each block of inputs against the generator's; returns the number that differ. */
static int check_digests(void) {
  int bad = 0;
  for (int b = 0; b < 65536 / FX_SIN_BLOCK; b++) {
    uint64_t hs = fnv_start(), hc = fnv_start();
    for (int32_t u = b * FX_SIN_BLOCK; u < (b + 1) * FX_SIN_BLOCK; u++) {
      hs = fnv_u32(hs, (uint32_t)sb_fx_sin(u));
      hc = fnv_u32(hc, (uint32_t)sb_fx_cos(u));
    }
    if (hs != fx_sin_digest[b]) printf("sin: turns %d..%d differ from the correctly rounded ones\n", b * FX_SIN_BLOCK, (b + 1) * FX_SIN_BLOCK - 1);
    if (hc != fx_cos_digest[b]) printf("cos: turns %d..%d differ from the correctly rounded ones\n", b * FX_SIN_BLOCK, (b + 1) * FX_SIN_BLOCK - 1);
    bad += (hs != fx_sin_digest[b]) + (hc != fx_cos_digest[b]);
  }
  for (int32_t b = 0; b < (FX_EXP2_END - FX_EXP2_FIRST) / 65536; b++) {
    int32_t first = FX_EXP2_FIRST + b * 65536;
    uint64_t h = fnv_start();
    for (int32_t x = first; x < first + 65536; x++) h = fnv_u32(h, (uint32_t)sb_fx_exp2(x));
    if (h != fx_exp2_digest[b]) {
      printf("exp2: x in [%d, %d) / 65536 differs from the correctly rounded results\n", first / 65536, first / 65536 + 1);
      bad++;
    }
  }
  return bad;
}

/* Q16 of v rounded to nearest, from a double. */
static int64_t q16_round(double v) { return (int64_t)floor(v * 65536.0 + 0.5); }

typedef struct Stat {
  const char* name;
  long long count, off;
  int64_t max_err;
  int32_t worst;
} Stat;

static void note(Stat* s, int32_t x, int64_t got, int64_t want) {
  int64_t e = got > want ? got - want : want - got;
  s->count++;
  if (e) s->off++;
  if (e > s->max_err) {
    s->max_err = e;
    s->worst = x;
  }
}

static void report(const Stat* s, int verbose) {
  if (verbose || s->max_err > 1) {
    printf("%-5s %10lld inputs, max error %lld Q16 units against libm, %lld off", s->name, s->count,
           (long long)s->max_err, s->off);
    if (s->off) printf(" (worst at %d)", s->worst);
    printf("\n");
  }
}

static void against_libm(int verbose) {
  const double two_pi = 6.283185307179586476925286766559;
  Stat ss = {"sin", 0, 0, 0, 0}, sc = {"cos", 0, 0, 0, 0}, se = {"exp2", 0, 0, 0, 0};
  for (int32_t u = 0; u < 65536; u++) {
    double t = two_pi * u / 65536.0;
    note(&ss, u, sb_fx_sin(u), q16_round(sin(t)));
    note(&sc, u, sb_fx_cos(u), q16_round(cos(t)));
  }
  for (int32_t x = SB_FX_EXP2_MIN; x <= SB_FX_EXP2_MAX; x++) {
    note(&se, x, sb_fx_exp2(x), q16_round(exp2(x / 65536.0)));
  }
  report(&ss, verbose);
  report(&sc, verbose);
  report(&se, verbose);
  /* the libm references can be a unit off themselves where a result sits very near a half */
  CHECK(ss.max_err <= 1 && sc.max_err <= 1 && se.max_err <= 1);
}

static void check_properties(void) {
  CHECK(sb_fx_sin(0) == 0);
  CHECK(sb_fx_sin(SB_FX_QUARTER) == 65536);
  CHECK(sb_fx_sin(2 * SB_FX_QUARTER) == 0);
  CHECK(sb_fx_sin(3 * SB_FX_QUARTER) == -65536);
  CHECK(sb_fx_sin(-SB_FX_QUARTER) == -65536);
  CHECK(sb_fx_cos(0) == 65536);
  CHECK(sb_fx_cos(SB_FX_QUARTER) == 0);
  CHECK(sb_fx_cos(2 * SB_FX_QUARTER) == -65536);
  CHECK(sb_fx_sin(8192) == 46341 && sb_fx_cos(8192) == 46341); /* 65536 / sqrt 2 = 46340.95 */
  CHECK(sb_fx_sin(INT32_MIN) == 0 && sb_fx_cos(INT32_MIN) == 65536);
  CHECK(sb_fx_sin(INT32_MAX) == sb_fx_sin(65535));

  int odd = 0, period = 0, shift = 0, both = 0, range = 0;
  static const int32_t turns[] = {1, -1, 2, -2, 7, 1000, -1000, 32767, -32768, 32768, -32769};
  for (int32_t u = 0; u < 65536; u++) {
    int32_t s = sb_fx_sin(u), c = sb_fx_cos(u);
    odd += sb_fx_sin(-u) != -s || sb_fx_cos(-u) != c;
    shift += c != sb_fx_sin(u + SB_FX_QUARTER);
    range += s < -65536 || s > 65536;
    for (size_t k = 0; k < sizeof turns / sizeof turns[0]; k++) {
      int32_t w = (int32_t)((uint32_t)u + (uint32_t)turns[k] * 65536u);
      period += sb_fx_sin(w) != s || sb_fx_cos(w) != c;
    }
    int32_t s2 = 0, c2 = 0;
    sb_fx_sincos(u, &s2, &c2);
    both += s2 != s || c2 != c;
  }
  CHECK(odd == 0);
  CHECK(period == 0);
  CHECK(shift == 0);
  CHECK(both == 0);
  CHECK(range == 0);
  int32_t only = 0;
  sb_fx_sincos(SB_FX_QUARTER, &only, NULL);
  CHECK(only == 65536);
  sb_fx_sincos(0, NULL, &only);
  CHECK(only == 65536);

  CHECK(sb_fx_exp2(0) == 65536);
  for (int k = -16; k <= 14; k++) CHECK(sb_fx_exp2(k * 65536) == (int32_t)(((uint64_t)1 << (k + 16 + 16)) >> 16));
  CHECK(sb_fx_exp2(-17 * 65536) == 0); /* exactly 0.5, rounded to even */
  CHECK(sb_fx_exp2(SB_FX_EXP2_MIN) == 1);
  CHECK(sb_fx_exp2(SB_FX_EXP2_MIN - 1) == 0);
  CHECK(sb_fx_exp2(SB_FX_EXP2_MAX) == 2147460935);
  CHECK(sb_fx_exp2(SB_FX_EXP2_MAX + 1) == INT32_MAX);
  CHECK(sb_fx_exp2(INT32_MIN) == 0);
  CHECK(sb_fx_exp2(INT32_MAX) == INT32_MAX);
  CHECK(sb_fx_exp2(-65536) == 32768);
  CHECK(sb_fx_exp2(32768) == 92682); /* sqrt 2 = 1.41421356 */
  int down = 0;
  for (int32_t x = FX_EXP2_FIRST + 1; x < FX_EXP2_END; x++) down += sb_fx_exp2(x) < sb_fx_exp2(x - 1);
  CHECK(down == 0);
}

int main(int argc, char** argv) {
  int verbose = argc > 1 && strcmp(argv[1], "-v") == 0;
  int bad = check_digests();
  CHECK(bad == 0);
  if (verbose && bad == 0) {
    printf("every sine and cosine of a turn (65,536 each) and every exp2 input in [-18, 16)\n"
           "(2,228,224) is the correctly rounded Q16 result\n");
  }
  check_properties();
  against_libm(verbose);
  return check_done("test_fx");
}
