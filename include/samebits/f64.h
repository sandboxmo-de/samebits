/* samebits/f64.h: elementary functions in double precision, with the same bits on every platform.
 *
 * The module is built when samebits is configured with -DSB_F64=ON, which is the default. Linking
 * samebits then defines SB_F64=1 for the code that links it. samebits/samebits.h doesn't include
 * this file.
 *
 * Every function takes any double, subnormals, infinities and NaNs included, and is within 1 ulp
 * of the exact value over its whole domain; docs/f64.md has the measured maximum of each, which
 * is under 0.75. exp2 is correctly rounded: it returns the double nearest to 2^x for every x.
 * Angles are in radians.
 *
 * Special values follow C99 Annex F: sin(-0) is -0, exp(-infinity) is +0, log(+-0) is -infinity,
 * atan2(+-0, -0) is +-pi, pow(x, +-0) and pow(1, y) are 1 even when the other argument is a NaN,
 * and so on. errno is never set, and the floating-point exception flags mean nothing.
 *
 * Every NaN returned is the same one, SB_F64_NAN_BITS: positive, quiet, with no payload.
 * A NaN argument's sign and payload don't carry through. IEEE 754 leaves those to the processor,
 * and x86, ARM and PowerPC choose differently. (Arithmetic a caller does on the result is up to
 * the processor again.)
 *
 * Results that a double holds exactly come out exact:
 *   exp(0) and exp2(0) are 1, and exp2(n) is 2^n for every integer n, down to 2^-1074;
 *   log(1) is +0, and log2(2^n) is n for every power of two, the subnormal ones included;
 *   pow(x, y) is x^y whenever x^y is a double: pow(x, 1) == x, pow(3, 33), pow(-7, 5),
 *   pow(2, -1074), pow(2.25, 1.5) and so on;
 *   sin, tan, asin and atan of +-0 are +-0, cos(0) is 1, and acos(1) is +0.
 * sin(-x) == -sin(x) for every x, and the same goes for tan, asin and atan; cos(-x) == cos(x).
 *
 * Requirements. The code uses + - * / and comparisons on doubles, integer operations, and one
 * sqrtf in asin and acos. It needs round-to-nearest, subnormals kept, and doubles evaluated as
 * doubles. Fused multiply-adds are turned off in the module's own sources as well as by the
 * build's flags. Options that let the compiler rearrange arithmetic (-ffast-math, /fp:fast) aren't
 * supported, and the sources stop with an #error where the compiler says one is on. */
#ifndef SB_F64_H
#define SB_F64_H

#ifdef __cplusplus
extern "C" {
#endif

/* The bit pattern of every NaN these functions return. */
#define SB_F64_NAN_BITS 0x7FF8000000000000ull

/* Which results this build of the module gives. It goes up by one whenever any function returns
 * different bits for any argument, fixes included, and stays put for changes that keep every bit,
 * such as making something faster, and for new functions. Two programs with the same revision get
 * the same bits, so networked peers can compare it and replays can record it. It's separate from
 * the library's version, which moves for other reasons too. A plain integer, usable in #if. */
#define SB_F64_REVISION 2

double sb_f64_sin(double x);
double sb_f64_cos(double x);
/* Both at once, with the same values as sb_f64_sin and sb_f64_cos, for less than the price of
 * the two. Either pointer may be NULL. */
void sb_f64_sincos(double x, double* s, double* c);
double sb_f64_tan(double x);

/* asin and acos of anything outside [-1, 1] are NaN. */
double sb_f64_asin(double x);
double sb_f64_acos(double x);
double sb_f64_atan(double x);
/* The angle of the point (x, y), in [-pi, pi]. */
double sb_f64_atan2(double y, double x);

double sb_f64_exp(double x);
/* 2^x, correctly rounded. */
double sb_f64_exp2(double x);
/* The logarithms of a negative number are NaN. */
double sb_f64_log(double x);
double sb_f64_log2(double x);
/* x^y. A negative x with a y that isn't an integer gives NaN. */
double sb_f64_pow(double x, double y);

#ifdef __cplusplus
}
#endif

#endif
