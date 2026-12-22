/* The f64 module: the generator's cases to the bit (test/f64/f64_expected.h, from
 * scripts/gen_f64_vectors.py), C99 Annex F's special values, the exact results and symmetries
 * samebits/f64.h promises, and a loose comparison with the host's C library over a spread of
 * arguments. `sb_test_f64 -v` prints how each function did. */
#include "../check.h"

#include <stdint.h>
#include <stdlib.h>

#include "samebits/f64.h"
#include "f64_expected.h"

static uint64_t bits(double x) {
  uint64_t u;
  memcpy(&u, &x, sizeof u);
  return u;
}

static double from_bits(uint64_t u) {
  double x;
  memcpy(&x, &u, sizeof x);
  return x;
}

/* doubles as integers in order, so a difference counts ulps */
static int64_t order(double x) {
  uint64_t u = bits(x);
  return (u >> 63) ? -(int64_t)(u & 0x7FFFFFFFFFFFFFFFull) : (int64_t)u;
}

typedef double (*F1)(double);
typedef double (*F2)(double, double);

static int verbose;

/* one function's cases, from the array for one argument (c1) or the one for two (c2) */
static void run_cases(const char* name, F1 f1, F2 f2, const F64Case1* c1, const F64Case2* c2, int n) {
  int bad = 0, rounded_off = 0;
  for (int i = 0; i < n; i++) {
    double x = from_bits(c1 ? c1[i].x : c2[i].x), y = c1 ? 0.0 : from_bits(c2[i].y);
    double got = c1 ? f1(x) : f2(x, y);
    double want = from_bits(c1 ? c1[i].want : c2[i].want);
    int off = c1 ? c1[i].off : c2[i].off;
    rounded_off += off != 0;
    int same = off ? order(got) == order(want) + off : bits(got) == bits(want);
    if (same) continue;
    if (bad++ < 5) printf("%s(%.17g, %.17g) = %.17g, expected %.17g%+d ulp\n", name, x, y, got, want, off);
  }
  if (verbose || bad) printf("%-5s %d cases, %d of them not correctly rounded, %d wrong\n", name, n, rounded_off, bad);
  check_failures += bad;
}
#define COUNT_OF(a) (int)(sizeof(a) / sizeof(a)[0])
#define CASES1(name) run_cases(#name, sb_f64_##name, NULL, f64_cases_##name, NULL, COUNT_OF(f64_cases_##name))
#define CASES2(name) run_cases(#name, NULL, sb_f64_##name, NULL, f64_cases_##name, COUNT_OF(f64_cases_##name))

/* The same bits, so a zero's sign counts and a NaN has to be the documented one. */
static void same(int line, const char* what, double got, double want) {
  if (bits(got) == bits(want)) return;
  printf("%s:%d: %s = %.17g (%016llx), expected %.17g\n", __FILE__, line, what, got, (unsigned long long)bits(got), want);
  check_failures++;
}
#define SAME(expr, want) same(__LINE__, #expr, expr, want)

static void special_values(void) {
  const double inf = from_bits(0x7FF0000000000000ull), tiny = from_bits(1), big = from_bits(0x7FEFFFFFFFFFFFFFull);
  const double nan = from_bits(SB_F64_NAN_BITS);
  const double pi = 3.141592653589793, pi_2 = 1.5707963267948966, pi_4 = 0.7853981633974483;
  static const F1 all[10] = {sb_f64_sin, sb_f64_cos, sb_f64_tan, sb_f64_asin, sb_f64_acos,
                             sb_f64_atan, sb_f64_exp, sb_f64_exp2, sb_f64_log, sb_f64_log2};
  /* any NaN in, quiet or signaling, either sign, any payload: the one NaN out */
  static const uint64_t nans[5] = {0x7FF8000000000000ull, 0xFFF8000000000000ull, 0x7FF0000000000001ull,
                                   0xFFFFFFFFFFFFFFFFull, 0x7FFC00000000BEEFull};
  for (int i = 0; i < 5; i++) {
    double q = from_bits(nans[i]), s, c;
    for (int f = 0; f < 10; f++) same(__LINE__, "f(NaN)", all[f](q), nan);
    sb_f64_sincos(q, &s, &c);
    SAME(s, nan);
    SAME(c, nan);
    SAME(sb_f64_atan2(q, 1.0), nan);
    SAME(sb_f64_atan2(1.0, q), nan);
    SAME(sb_f64_atan2(q, inf), nan);
    SAME(sb_f64_atan2(q, q), nan);
    SAME(sb_f64_pow(q, 2.0), nan);
    SAME(sb_f64_pow(2.0, q), nan);
    SAME(sb_f64_pow(-1.0, q), nan);
    SAME(sb_f64_pow(q, inf), nan);
    SAME(sb_f64_pow(q, 0.0), 1.0);
    SAME(sb_f64_pow(q, -0.0), 1.0);
    SAME(sb_f64_pow(1.0, q), 1.0);
  }
  for (int neg = 0; neg < 2; neg++) {
    double v = neg ? -inf : inf, s, c;
    SAME(sb_f64_sin(v), nan);
    SAME(sb_f64_cos(v), nan);
    SAME(sb_f64_tan(v), nan);
    SAME(sb_f64_asin(v), nan);
    SAME(sb_f64_acos(v), nan);
    sb_f64_sincos(v, &s, &c);
    SAME(s, nan);
    SAME(c, nan);
  }
  sb_f64_sincos(1.0, NULL, NULL);

  /* the odd functions keep a zero's sign, and give the smallest numbers back */
  static const F1 odd[4] = {sb_f64_sin, sb_f64_tan, sb_f64_asin, sb_f64_atan};
  for (int f = 0; f < 4; f++) {
    same(__LINE__, "f(0)", odd[f](0.0), 0.0);
    same(__LINE__, "f(-0)", odd[f](-0.0), -0.0);
    same(__LINE__, "f(2^-1074)", odd[f](tiny), tiny);
    same(__LINE__, "f(-2^-1074)", odd[f](-tiny), -tiny);
  }
  SAME(sb_f64_cos(0.0), 1.0);
  SAME(sb_f64_cos(-0.0), 1.0);

  SAME(sb_f64_asin(1.0), pi_2);
  SAME(sb_f64_asin(-1.0), -pi_2);
  SAME(sb_f64_asin(from_bits(0x3FF0000000000001ull)), nan);
  SAME(sb_f64_acos(1.0), 0.0);
  SAME(sb_f64_acos(-1.0), pi);
  SAME(sb_f64_acos(0.0), pi_2);
  SAME(sb_f64_acos(from_bits(0xBFF0000000000001ull)), nan);
  SAME(sb_f64_atan(inf), pi_2);
  SAME(sb_f64_atan(-inf), -pi_2);
  SAME(sb_f64_atan(big), pi_2);
  SAME(sb_f64_atan(1.0), pi_4);

  for (int neg = 0; neg < 2; neg++) {
    double s = neg ? -1.0 : 1.0, z = neg ? -0.0 : 0.0;
    SAME(sb_f64_atan2(z, -0.0), s * pi);
    SAME(sb_f64_atan2(z, 0.0), z);
    SAME(sb_f64_atan2(z, -2.0), s * pi);
    SAME(sb_f64_atan2(z, 2.0), z);
    SAME(sb_f64_atan2(z, -inf), s * pi);
    SAME(sb_f64_atan2(z, inf), z);
    SAME(sb_f64_atan2(s, 0.0), s * pi_2);
    SAME(sb_f64_atan2(s, -0.0), s * pi_2);
    SAME(sb_f64_atan2(s, -inf), s * pi);
    SAME(sb_f64_atan2(s, inf), z);
    SAME(sb_f64_atan2(s * inf, 3.0), s * pi_2);
    SAME(sb_f64_atan2(s * inf, -3.0), s * pi_2);
    SAME(sb_f64_atan2(s * inf, inf), s * pi_4);
    SAME(sb_f64_atan2(s * inf, -inf), s * 2.356194490192345);
    SAME(sb_f64_atan2(s * tiny, big), z);
    SAME(sb_f64_atan2(s * tiny, 1.0), s * tiny);
    SAME(sb_f64_atan2(s * tiny, -big), s * pi);
    SAME(sb_f64_atan2(s * big, tiny), s * pi_2);
    SAME(sb_f64_atan2(s * big, big), s * pi_4);
    SAME(sb_f64_atan2(s * tiny, tiny), s * pi_4);
  }

  SAME(sb_f64_exp(0.0), 1.0);
  SAME(sb_f64_exp(-0.0), 1.0);
  SAME(sb_f64_exp(tiny), 1.0);
  SAME(sb_f64_exp(inf), inf);
  SAME(sb_f64_exp(-inf), 0.0);
  SAME(sb_f64_exp(big), inf);
  SAME(sb_f64_exp(-big), 0.0);
  SAME(sb_f64_exp(709.7827128933841), inf);
  SAME(sb_f64_exp(-745.1332191019411), tiny);
  SAME(sb_f64_exp(-745.1332191019412), 0.0);
  SAME(sb_f64_exp2(inf), inf);
  SAME(sb_f64_exp2(-inf), 0.0);
  SAME(sb_f64_exp2(1024.0), inf);
  SAME(sb_f64_exp2(-1075.0), 0.0);
  SAME(sb_f64_exp2(from_bits(bits(-1075.0) - 1)), tiny);

  static const F1 logs[2] = {sb_f64_log, sb_f64_log2};
  for (int f = 0; f < 2; f++) {
    same(__LINE__, "log(1)", logs[f](1.0), 0.0);
    same(__LINE__, "log(0)", logs[f](0.0), -inf);
    same(__LINE__, "log(-0)", logs[f](-0.0), -inf);
    same(__LINE__, "log(inf)", logs[f](inf), inf);
    same(__LINE__, "log(-inf)", logs[f](-inf), nan);
    same(__LINE__, "log(-1)", logs[f](-1.0), nan);
    same(__LINE__, "log(-2^-1074)", logs[f](-tiny), nan);
  }

  /* pow, in Annex F's order (F.9.4.4) */
  SAME(sb_f64_pow(0.0, -3.0), inf);
  SAME(sb_f64_pow(-0.0, -3.0), -inf);
  SAME(sb_f64_pow(0.0, -2.0), inf);
  SAME(sb_f64_pow(-0.0, -2.0), inf);
  SAME(sb_f64_pow(-0.0, -2.5), inf);
  SAME(sb_f64_pow(-0.0, -inf), inf);
  SAME(sb_f64_pow(0.0, 3.0), 0.0);
  SAME(sb_f64_pow(-0.0, 3.0), -0.0);
  SAME(sb_f64_pow(-0.0, 2.0), 0.0);
  SAME(sb_f64_pow(-0.0, 0.5), 0.0);
  SAME(sb_f64_pow(-0.0, inf), 0.0);
  SAME(sb_f64_pow(-1.0, inf), 1.0);
  SAME(sb_f64_pow(-1.0, -inf), 1.0);
  SAME(sb_f64_pow(1.0, inf), 1.0);
  SAME(sb_f64_pow(1.0, -inf), 1.0);
  SAME(sb_f64_pow(-8.0, 1.0 / 3.0), nan);
  SAME(sb_f64_pow(-tiny, 0.5), nan);
  SAME(sb_f64_pow(0.5, -inf), inf);
  SAME(sb_f64_pow(-0.5, -inf), inf);
  SAME(sb_f64_pow(1.5, -inf), 0.0);
  SAME(sb_f64_pow(-1.5, -inf), 0.0);
  SAME(sb_f64_pow(0.5, inf), 0.0);
  SAME(sb_f64_pow(1.5, inf), inf);
  SAME(sb_f64_pow(-1.5, inf), inf);
  SAME(sb_f64_pow(-inf, -3.0), -0.0);
  SAME(sb_f64_pow(-inf, -2.0), 0.0);
  SAME(sb_f64_pow(-inf, -0.5), 0.0);
  SAME(sb_f64_pow(-inf, 3.0), -inf);
  SAME(sb_f64_pow(-inf, 2.0), inf);
  SAME(sb_f64_pow(-inf, 0.5), inf);
  SAME(sb_f64_pow(inf, -0.5), 0.0);
  SAME(sb_f64_pow(inf, 0.5), inf);
  /* the largest odd integers, and past them every double is even */
  SAME(sb_f64_pow(-1.0, 9007199254740991.0), -1.0);
  SAME(sb_f64_pow(-1.0, 9007199254740992.0), 1.0);
  SAME(sb_f64_pow(-1.0, big), 1.0);
  SAME(sb_f64_pow(-1.0, 0.5), nan);
  /* out of range, by a little and by a lot */
  SAME(sb_f64_pow(big, big), inf);
  SAME(sb_f64_pow(big, -big), 0.0);
  SAME(sb_f64_pow(tiny, big), 0.0);
  SAME(sb_f64_pow(tiny, -big), inf);
  SAME(sb_f64_pow(-2.0, 1025.0), -inf);
  SAME(sb_f64_pow(-2.0, -1077.0), -0.0);
  SAME(sb_f64_pow(big, tiny), 1.0);
  SAME(sb_f64_pow(from_bits(0x3FF0000000000001ull), big), inf);
  SAME(sb_f64_pow(from_bits(0x3FEFFFFFFFFFFFFFull), big), 0.0);
}

static void exact_results(void) {
  for (int n = -1074; n <= 1023; n++) {
    double p = ldexp(1.0, n);
    CHECK(sb_f64_exp2((double)n) == p);
    CHECK(sb_f64_log2(p) == (double)n);
    CHECK(sb_f64_pow(2.0, (double)n) == p);
    CHECK(sb_f64_pow(p, 1.0) == p);
    if (n >= -1022) CHECK(sb_f64_pow(p, -1.0) == ldexp(1.0, -n));
    if (n % 2 == 0) CHECK(sb_f64_pow(p, 0.5) == ldexp(1.0, n / 2));
  }
  /* every power of a small integer that fits in 53 bits, times a few powers of two */
  for (int b = 2; b <= 1000; b++) {
    double p = 1.0;
    for (int n = 1; p * b <= 9007199254740992.0; n++) {
      p *= b;
      CHECK(sb_f64_pow((double)b, (double)n) == p);
      CHECK(sb_f64_pow(-(double)b, (double)n) == ((n & 1) ? -p : p));
      if (n <= 20) CHECK(sb_f64_pow(b * 0.03125, (double)n) == ldexp(p, -5 * n));
    }
  }
  /* roots of squares */
  uint32_t u = 12345;
  for (int i = 0; i < 100000; i++) {
    u = u * 1664525u + 1013904223u;
    double r = (double)(u >> 6); /* 26 bits */
    CHECK(sb_f64_pow(r * r, 0.5) == r);
    CHECK(sb_f64_pow(r, 2.0) == r * r);
    CHECK(sb_f64_pow(ldexp(r, -40), 1.0) == ldexp(r, -40));
  }
}

static void symmetries(void) {
  uint64_t a = 0x452821E638D01377ull;
  for (int i = 0; i < 200000; i++) {
    a = a * 6364136223846793005ull + 1442695040888963407ull;
    uint64_t u = a ^ (a >> 32);
    /* any double, then one between 2^-12 and 2^20 */
    if (i & 1) u = (u & 0x800FFFFFFFFFFFFFull) | ((uint64_t)(1011u + (uint32_t)((u >> 52) & 31u)) << 52);
    double x = from_bits(u), s, c;
    if (x != x) continue;
    sb_f64_sincos(x, &s, &c);
    CHECK(bits(s) == bits(sb_f64_sin(x)));
    CHECK(bits(c) == bits(sb_f64_cos(x)));
    double sx = sb_f64_sin(x);
    if (sx == sx) {
      CHECK(bits(sb_f64_sin(-x)) == bits(-sx));
      CHECK(bits(sb_f64_tan(-x)) == bits(-sb_f64_tan(x)));
      CHECK(bits(sb_f64_cos(-x)) == bits(c));
      CHECK(fabs(s) <= 1.0 && fabs(c) <= 1.0);
    }
    CHECK(bits(sb_f64_atan(-x)) == bits(-sb_f64_atan(x)));
    if (fabs(x) <= 1.0) CHECK(bits(sb_f64_asin(-x)) == bits(-sb_f64_asin(x)));
  }
}

/* The host's libm is good to a few ulps, so this only catches something badly wrong, over
 * arguments the case file doesn't have. */
static void near_libm(const char* name, F1 f, F1 host, double lo, double hi) {
  int64_t worst = 0;
  double at = 0;
  for (int i = 0; i <= 200000; i++) {
    double x = lo + (hi - lo) * i / 200000.0;
    int64_t d = order(f(x)) - order(host(x));
    if (d < 0) d = -d;
    if (d > worst) worst = d, at = x;
  }
  if (verbose) printf("%-5s [%g, %g]: at most %lld ulp from the C library's\n", name, lo, hi, (long long)worst);
  if (worst > 8) {
    printf("%s(%.17g) is %lld ulp from the C library's\n", name, at, (long long)worst);
    check_failures++;
  }
}

int main(int argc, char** argv) {
  verbose = argc > 1 && !strcmp(argv[1], "-v");
  CASES1(sin);
  CASES1(cos);
  CASES1(tan);
  CASES1(asin);
  CASES1(acos);
  CASES1(atan);
  CASES2(atan2);
  CASES1(exp);
  CASES1(exp2);
  CASES1(log);
  CASES1(log2);
  CASES2(pow);
  special_values();
  exact_results();
  symmetries();
  near_libm("sin", sb_f64_sin, sin, -40.0, 40.0);
  near_libm("cos", sb_f64_cos, cos, -40.0, 40.0);
  near_libm("tan", sb_f64_tan, tan, -40.0, 40.0);
  near_libm("asin", sb_f64_asin, asin, -1.0, 1.0);
  near_libm("acos", sb_f64_acos, acos, -1.0, 1.0);
  near_libm("atan", sb_f64_atan, atan, -30.0, 30.0);
  near_libm("exp", sb_f64_exp, exp, -745.0, 709.0);
  near_libm("exp2", sb_f64_exp2, exp2, -1074.0, 1023.0);
  near_libm("log", sb_f64_log, log, 0.001, 30.0);
  near_libm("log2", sb_f64_log2, log2, 0.001, 30.0);
  return check_done("test_f64");
}
