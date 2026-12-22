/* Times the f64 functions next to the C library's. Not one of the tests; run it by hand.
 *
 * Two figures for each: ns a call over an array of arguments, where the processor can overlap one
 * call with the next, and ns a call when each argument waits for the previous result. */
#include <math.h>
#include <stdio.h>
#include <time.h>

#include "samebits/f64.h"

#define N 4096
#define PASSES 40
#define ROUNDS 12

typedef double (*F1)(double);
typedef double (*F2)(double, double);

static double xs[N], ys[N];
static volatile double sink;
static unsigned rng = 1;

static double unit(void) {
  rng = rng * 1664525u + 1013904223u;
  return (double)(rng >> 4) * (1.0 / 268435456.0);
}

/* the C library's sine and cosine, as the pair sb_f64_sincos is compared with */
static double sb_pair(double x) {
  double s, c;
  sb_f64_sincos(x, &s, &c);
  return s + c;
}
static double libm_pair(double x) { return sin(x) + cos(x); }

static double time_one(F1 f1, F2 f2, int chained) {
  double best = 1e30;
  for (int r = 0; r < ROUNDS; r++) {
    double s = 0.0;
    clock_t start = clock();
    for (int p = 0; p < PASSES; p++) {
      for (int i = 0; i < N; i++) {
        double x = chained ? xs[i] + s * 0.0 : xs[i];
        double v = f1 ? f1(x) : f2(x, ys[i]);
        s = chained ? v : s + v;
      }
    }
    double ns = (double)(clock() - start) / CLOCKS_PER_SEC * 1e9 / ((double)PASSES * N);
    if (ns < best) best = ns;
    sink = s;
  }
  return best;
}

static void row(const char* name, double lo, double hi, double ylo, double yhi, F1 a1, F1 b1, F2 a2, F2 b2) {
  for (int i = 0; i < N; i++) {
    xs[i] = lo + (hi - lo) * unit();
    ys[i] = ylo + (yhi - ylo) * unit();
  }
  printf("%-7s [%g, %g]: samebits %.1f ns, libm %.1f ns; chained samebits %.1f, libm %.1f\n", name, lo, hi,
         time_one(a1, a2, 0), time_one(b1, b2, 0), time_one(a1, a2, 1), time_one(b1, b2, 1));
}

int main(void) {
#define ONE(name, lo, hi) row(#name, lo, hi, 0, 1, sb_f64_##name, name, NULL, NULL)
  ONE(sin, -0.7, 0.7);
  ONE(sin, -100, 100);
  ONE(sin, 1e7, 1e9);
  ONE(cos, -100, 100);
  row("sincos", -100, 100, 0, 1, sb_pair, libm_pair, NULL, NULL);
  ONE(tan, -100, 100);
  ONE(asin, -1, 1);
  ONE(acos, -1, 1);
  ONE(atan, -5, 5);
  row("atan2", -5, 5, -5, 5, NULL, NULL, sb_f64_atan2, atan2);
  ONE(exp, -20, 20);
  ONE(exp2, -20, 20);
  ONE(log, 0.01, 100);
  ONE(log2, 0.01, 100);
  row("pow", 0.01, 20, -5, 5, NULL, NULL, sb_f64_pow, pow);
  return 0;
}
