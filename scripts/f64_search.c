/* Looks for the largest errors of the f64 module, against GNU MPFR. A development tool, not part
 * of the build or of ctest; scripts/gen_f64_vectors.py checks what it finds against mpmath.
 *
 *   cc -O2 -ffp-contract=off -DSB_F64_PROBE -Iinclude -Isrc/f64 scripts/f64_search.c \
 *      $(pkg-config --cflags --libs mpfr gmp) -lm -o local/f64/f64_search
 *   local/f64/f64_search FUNCTION COUNT SEED [KEEP]
 *
 * It includes the sources, built with SB_F64_PROBE, so besides each result's error in ulps it
 * sees the error of the two-part sum before it's rounded, which is what the method contributes.
 * That one doesn't depend on hitting a near-tie by luck: with a largest value of e, no result can
 * be off by more than 0.5 + e. The inputs are drawn from the function's hard regions as well as
 * from its whole domain (see the pick_ functions), and then half of the run samples more densely
 * around the places where the first half found the largest pre-rounding errors.
 *
 * exp2 is correctly rounded, so "not correctly rounded" has to be 0 for it. FUNCTION exp2half tests
 * it on arguments picked so the result is close to halfway between two doubles. Either way exp2's
 * second step is also called by itself on every input, not only where the first step needs it.
 *
 * It prints the largest of both errors and the KEEP inputs with the largest result errors, as
 * lines "v FUNCTION X Y" in hexadecimal bits. */
#include <mpfr.h>
#include <stdio.h>
#include <stdlib.h>

#include "f64_trig.c"
#undef PIO2_HI
#undef PIO2_LO
#include "f64_atan.c"
#include "f64_exp.c"

F64dd sb_f64_probe;
int sb_f64_second_steps;

static uint64_t state;
static uint64_t rnd(void) {
  state += 0x9E3779B97F4A7C15ull;
  uint64_t z = state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}
static double unit(void) { return (double)(rnd() >> 11) * 0x1p-53; }
static double between(double a, double b) { return a + (b - a) * unit(); }
static double sgn(double v) { return rnd() & 1 ? v : -v; }
/* a random significand with an exponent in [lo, hi] */
static double expo(int lo, int hi) {
  int e = lo + (int)(rnd() % (uint64_t)(hi - lo + 1));
  return ldexp(1.0 + unit(), e);
}
static double any_bits(void) { return f64_from_bits(rnd()); }
/* a few units in the last place either side of v */
static double near_ulps(double v, int spread) {
  return f64_from_bits(f64_bits(v) + rnd() % (uint64_t)(2 * spread + 1) - (uint64_t)spread);
}

static mpfr_t MX, MY, MR, MT, MPI2;

enum { SIN, COS, TAN, ASIN, ACOS, ATAN, ATAN2, EXP, EXP2, LOG, LOG2, POW, HALF, COUNT };
static const char* const names[COUNT] = {"sin", "cos", "tan", "asin", "acos", "atan", "atan2", "exp", "exp2", "log", "log2", "pow", "exp2half"};

static double eval(int f, double x, double y) {
  switch (f) {
    case SIN: return sb_f64_sin(x);
    case COS: return sb_f64_cos(x);
    case TAN: return sb_f64_tan(x);
    case ASIN: return sb_f64_asin(x);
    case ACOS: return sb_f64_acos(x);
    case ATAN: return sb_f64_atan(x);
    case ATAN2: return sb_f64_atan2(x, y); /* x is the first argument */
    case EXP: return sb_f64_exp(x);
    case EXP2: case HALF: return sb_f64_exp2(x);
    case LOG: return sb_f64_log(x);
    case LOG2: return sb_f64_log2(x);
    default: return sb_f64_pow(x, y);
  }
}

static void exact(int f, double x, double y) {
  mpfr_set_d(MX, x, MPFR_RNDN);
  switch (f) {
    case SIN: mpfr_sin(MR, MX, MPFR_RNDN); break;
    case COS: mpfr_cos(MR, MX, MPFR_RNDN); break;
    case TAN: mpfr_tan(MR, MX, MPFR_RNDN); break;
    case ASIN: mpfr_asin(MR, MX, MPFR_RNDN); break;
    case ACOS: mpfr_acos(MR, MX, MPFR_RNDN); break;
    case ATAN: mpfr_atan(MR, MX, MPFR_RNDN); break;
    case ATAN2: mpfr_set_d(MY, y, MPFR_RNDN); mpfr_atan2(MR, MX, MY, MPFR_RNDN); break;
    case EXP: mpfr_exp(MR, MX, MPFR_RNDN); break;
    case EXP2: case HALF: mpfr_exp2(MR, MX, MPFR_RNDN); break;
    case LOG: mpfr_log(MR, MX, MPFR_RNDN); break;
    case LOG2: mpfr_log2(MR, MX, MPFR_RNDN); break;
    default: mpfr_set_d(MY, y, MPFR_RNDN); mpfr_pow(MR, MX, MY, MPFR_RNDN); break;
  }
}

/* a double near a multiple of pi/2, of any size */
static double near_quadrant(void) {
  mpfr_set_d(MT, floor(expo(0, rnd() & 1 ? 21 : 1022)), MPFR_RNDN);
  mpfr_mul(MT, MT, MPI2, MPFR_RNDN);
  double v = mpfr_get_d(MT, MPFR_RNDN);
  return v < DBL_MAX ? near_ulps(v, 2) : 1.0;
}

static double pick_trig(void) {
  switch (rnd() % 12) {
    case 0: return any_bits();
    case 1: return expo(20, 1023);
    case 2: case 3: return near_quadrant();
    case 4: return expo(-30, 0);
    case 5: return between(0.0, 0.1);
    case 6: case 7: case 8: return between(0.0, 0.7853981633974484);
    case 9: return between(0.0, 100.0);
    case 10: return between(0.0, 1048576.0);
    default: return between(1048570.0, 1048580.0);
  }
}

static double pick_unit(void) {
  switch (rnd() % 8) {
    case 0: return any_bits();
    case 1: return expo(-30, -1);
    case 2: return 1.0 - expo(-53, -2);
    case 3: return 0.5 + sgn(expo(-54, -4));
    case 4: case 5: return between(0.35, 0.65);
    default: return between(0.0, 1.0);
  }
}

static double pick_atan(void) {
  switch (rnd() % 8) {
    case 0: return any_bits();
    case 1: return expo(-30, 62);
    case 2: return between(0.0, 0.08);
    case 3: return ((double)(rnd() % 64) + 0.5) / 64.0 + sgn(expo(-50, -9));
    case 4: return between(1.0, 20.0);
    default: return between(0.05, 1.0);
  }
}

static double pick_log(void) {
  switch (rnd() % 8) {
    case 0: return any_bits();
    case 1: return 1.0 + sgn(expo(-52, -5));
    case 2: case 3: return between(0.98, 1.02);
    case 4: return f64_from_bits(rnd() >> (12 + rnd() % 50)); /* subnormal */
    case 5: return expo(-3, 3);
    default: return between(0.5, 2.0);
  }
}

/* An argument of exp2 whose result is as close to halfway between two doubles as a random one of
 * its size gets: log2 of a halfway point, rounded to a double. Near 0 arguments are dense enough
 * to come very close. */
static double near_halfway(void) {
  long k = 0;
  if (rnd() % 4 == 0) {
    /* a subnormal result, of 0 to 52 bits and a half */
    mpfr_set_d(MT, ldexp((double)(rnd() >> (11 + rnd() % 53)), -1), MPFR_RNDN);
    mpfr_mul_2ui(MT, MT, 1, MPFR_RNDN);
    mpfr_rint(MT, MT, MPFR_RNDZ);
    mpfr_add_d(MT, MT, 0.5, MPFR_RNDN);
    k = -1074;
  } else {
    /* 1 + (i + 1/2) 2^-52, or 1 - (i + 1/2) 2^-53, with i of any size up to 51 bits, and sometimes
     * in another binade */
    double i = (double)(rnd() >> (13 + rnd() % 51));
    int below = (int)(rnd() & 1);
    mpfr_set_d(MT, i, MPFR_RNDN);
    mpfr_add_d(MT, MT, 0.5, MPFR_RNDN);
    mpfr_div_2ui(MT, MT, below ? 53 : 52, MPFR_RNDN);
    if (below) mpfr_neg(MT, MT, MPFR_RNDN);
    mpfr_add_d(MT, MT, 1.0, MPFR_RNDN);
    if (rnd() % 4 == 0) k = (long)(rnd() % 2045) - 1021;
  }
  mpfr_set_prec(MX, 200);
  mpfr_log2(MX, MT, MPFR_RNDN);
  mpfr_add_si(MX, MX, k, MPFR_RNDN);
  double x = mpfr_get_d(MX, MPFR_RNDN);
  mpfr_set_prec(MX, 53);
  return x != 0.0 && rnd() % 4 == 0 ? near_ulps(x, 1) : x;
}

static void pick(int f, double* x, double* y) {
  *y = 0;
  switch (f) {
    case HALF: *x = near_halfway(); return;
    case SIN: case COS: case TAN: *x = pick_trig(); break;
    case ASIN: case ACOS: *x = pick_unit(); break;
    case ATAN: *x = pick_atan(); break;
    case ATAN2: {
      double t = fabs(pick_atan()), d;
      switch (rnd() % 6) {
        case 0: d = any_bits(); break;
        case 1: d = expo(-1074, -890); break;
        case 2: d = expo(980, 1023); break;
        default: d = expo(-20, 20); break;
      }
      *y = d;
      *x = rnd() % 16 ? t * d : any_bits();
      break;
    }
    case EXP: case EXP2: {
      double top = f == EXP ? 709.79 : 1024.0, low = f == EXP ? -745.14 : -1075.0;
      switch (rnd() % 8) {
        case 0: *x = any_bits(); break;
        case 1: *x = expo(-60, 9); break;
        case 2: *x = between(low, low * 0.948); break; /* subnormal results */
        case 3: *x = between(top * 0.99, top); break;
        case 4: *x = (floor(between(-60000, 60000)) + 0.5) * (f == EXP ? 0.010830424696249145 : 0.015625) + sgn(expo(-40, -12)); break;
        case 5: *x = between(-1.0, 1.0); break;
        default: *x = between(low, top); break;
      }
      break;
    }
    case LOG: case LOG2: *x = fabs(pick_log()); break;
    default: {
      double a = fabs(pick_log());
      if (a == 0.0 || !(a < INFINITY) || a == 1.0) a = 1.5;
      double l = log(a), target;
      switch (rnd() % 8) {
        case 0: *x = any_bits(); *y = any_bits(); return;
        case 1: *x = between(0.0, 20.0); *y = between(-10.0, 10.0); return;
        case 2: *x = floor(between(1.0, 2000.0)); *y = floor(between(-20.0, 40.0)) * 0.5; return;
        case 3: target = between(-745.2, -700.0); break;
        case 4: target = between(690.0, 709.8); break;
        case 5: target = expo(-55, 0); break;
        default: target = between(-745.0, 709.8); break;
      }
      *x = a;
      *y = target / l;
      break;
    }
  }
  if (f != EXP && f != EXP2 && f != LOG && f != LOG2 && f != POW && (rnd() & 1)) *x = -*x;
  if (f == EXP && rnd() % 8 == 0) *x = -*x;
}

typedef struct Found {
  double err, x, y;
} Found;

/* keeps the n largest, worst last */
static void keep(Found* a, int n, double err, double x, double y) {
  if (!(err > a[0].err)) return;
  int i = 0;
  while (i + 1 < n && a[i + 1].err < err) {
    a[i] = a[i + 1];
    i++;
  }
  a[i].err = err, a[i].x = x, a[i].y = y;
}

#define SPOTS 512
static Found* worst;
static Found pre[SPOTS];
static int nkeep = 200;
static long long used, wrong, special;

static void try_one(int f, double x, double y) {
  sb_f64_probe.h = sb_f64_probe.l = 0;
  double got = eval(f, x, y);
  F64dd parts = sb_f64_probe;
  if (x - x != 0.0 || y - y != 0.0) { special++; return; }
  exact(f, x, y);
  if (got != got || mpfr_nan_p(MR) || mpfr_inf_p(MR) || mpfr_zero_p(MR)) {
    /* outside the domain, or at a pole or a zero: it has to be the same here */
    double v = mpfr_get_d(MR, MPFR_RNDN);
    if (!(got == v || (got != got && v != v))) {
      printf("BAD %s %a %a -> %a, not %a\n", names[f], x, y, got, v);
      exit(1);
    }
    special++;
    return;
  }
  double ref = mpfr_get_d(MR, MPFR_RNDN);
  if (got - got != 0.0 || got == 0.0) {
    /* the correctly rounded one is subnormal or infinite here too, or it's an error */
    if (mpfr_get_exp(MR) > -1060 && mpfr_get_exp(MR) < 1000 && got != ref) {
      printf("BAD %s %a %a -> %a\n", names[f], x, y, got);
      exit(1);
    }
    if (got == ref) return;
  }
  used++;
  if (got != ref) wrong++;
  if ((f == EXP2 || f == HALF) && x != floor(x) && fabs(x) > 0x1p-55) {
    /* the second step by itself, which has to get every one of these right */
    int n = sb_f64_second_steps;
    double second = exp2_second(x);
    sb_f64_second_steps = n;
    if (second != ref) {
      printf("BAD second step, exp2 %a -> %a, not %a\n", x, second, ref);
      exit(1);
    }
  }
  int e = (int)mpfr_get_exp(MR) - 53; /* exp gives [1/2, 1), so the ulp is 2^(exp - 53) */
  if (e < -1074) e = -1074;
  mpfr_sub_d(MT, MR, got - got == 0.0 ? got : copysign(DBL_MAX, got), MPFR_RNDN);
  mpfr_div_2si(MT, MT, e, MPFR_RNDN);
  double err = fabs(mpfr_get_d(MT, MPFR_RNDN));
  keep(worst, nkeep, err, x, y);
  if (parts.h != 0.0 && got - got == 0.0 && fabs(got) >= 0x1p-1022) {
    /* the parts are the result but for a sign and a power of two */
    mpfr_set_d(MT, parts.h, MPFR_RNDN);
    mpfr_add_d(MT, MT, parts.l, MPFR_RNDN);
    int n = ilogb(got) - ilogb(parts.h + parts.l);
    double ratio = fabs(ldexp(parts.h + parts.l, n) / got);
    if (ratio > 1.4) n--; /* the two are on different sides of a power of two */
    if (ratio < 0.7) n++;
    mpfr_mul_2si(MT, MT, n, MPFR_RNDN);
    if ((got < 0.0) != (parts.h + parts.l < 0.0)) mpfr_neg(MT, MT, MPFR_RNDN);
    mpfr_sub(MT, MT, MR, MPFR_RNDN);
    mpfr_div_2si(MT, MT, e, MPFR_RNDN);
    keep(pre, SPOTS, fabs(mpfr_get_d(MT, MPFR_RNDN)), x, y);
  }
}

int main(int argc, char** argv) {
  if (argc < 4) return 2;
  int f = 0;
  while (f < COUNT && strcmp(names[f], argv[1])) f++;
  if (f == COUNT) return 2;
  long long n = atoll(argv[2]);
  state = strtoull(argv[3], NULL, 0) * 1000003u + (uint64_t)f;
  if (argc > 4) nkeep = atoi(argv[4]);
  if (nkeep < 1) nkeep = 1;
  worst = calloc((size_t)nkeep, sizeof *worst);
  mpfr_init2(MX, 53), mpfr_init2(MY, 53), mpfr_init2(MR, 160), mpfr_init2(MT, 1300), mpfr_init2(MPI2, 1300);
  mpfr_const_pi(MPI2, MPFR_RNDN);
  mpfr_div_2ui(MPI2, MPI2, 1, MPFR_RNDN);
  mpfr_set_prec(MT, 1300);
  double x, y;
  for (long long i = 0; i < n / 2; i++) {
    pick(f, &x, &y);
    try_one(f, x, y);
  }
  for (long long i = 0; i < n / 2; i++) {
    Found c = pre[rnd() % SPOTS];
    if (f == HALF) { /* being near a halfway point is all these are for */
      pick(f, &x, &y);
      try_one(f, x, y);
      continue;
    }
    if (c.err == 0.0) continue;
    x = c.x * (1.0 + sgn(expo(-52, -14)));
    y = c.y * (rnd() & 1 ? 1.0 : 1.0 + sgn(expo(-52, -14)));
    try_one(f, x, y);
  }
  Found* w = &worst[nkeep - 1];
  printf("%-5s %lld inputs, %lld special, %lld not correctly rounded; max error %.4f ulp at %a %a; before rounding %.4f at %a %a\n",
         names[f], used, special, wrong, w->err, w->x, w->y, pre[SPOTS - 1].err, pre[SPOTS - 1].x, pre[SPOTS - 1].y);
  if (f == EXP2 || f == HALF) printf("%-5s second step %d times\n", names[f], sb_f64_second_steps);
  for (int i = nkeep - 1; i >= 0 && worst[i].err > 0; i--)
    printf("v %s %016llx %016llx\n", names[f == HALF ? EXP2 : f], (unsigned long long)f64_bits(worst[i].x), (unsigned long long)f64_bits(worst[i].y));
  return 0;
}
