/* samebits/ops_int.h: the integer half of samebits/ops.h, which includes it. It uses no floating
 * point and nothing else of samebits, so a build without floats can include it alone.
 *
 * C leaves signed overflow, long shifts and the lowest value divided by -1 undefined, and processors
 * differ on them. These functions give each a result:
 *
 *   add, sub, mul, neg, abs   wrap around; the abs of the lowest value is itself
 *   div, rem                  round toward zero, and the remainder has the left side's sign. The lowest
 *                             value divided by -1 is itself, with remainder 0. Dividing by zero is the
 *                             caller's to catch: b must not be 0.
 *   shl, sar, shr             use the count's low 5 bits (i32) or 6 (i64). sar keeps the sign and
 *                             shr fills with zeros.
 *   mulq                      the 64-bit product shifted right by the count's low 6 bits, rounding toward
 *                             minus infinity, and the low 32 bits of that
 *   min, max, clamp, sign     as they read; clamp(x, lo, hi) tests lo first
 *   u32 div, rem, lt, le, gt, ge   an int32_t here holds a uint32_t's bits. b must not be 0 for div and
 *                             rem. add, sub, mul, shl and == are the i32 ones; shr is sb_i32_shr.
 *
 * Everything is inline and has no state. The only branch div and rem add is on b == -1, which goes
 * away when b is a constant.
 *
 * They rely on two things C leaves to the compiler and every supported one does: converting an
 * unsigned value to a signed type keeps the bits, and >> of a negative number keeps the sign. */
#ifndef SB_OPS_INT_H
#define SB_OPS_INT_H

#include <stdint.h>

/* Which results the functions in ops_int.h and ops.h give. It goes up by one whenever any of them
 * returns something different for any input, and stays put for changes that keep every result and for
 * new functions, as SB_F32_REVISION does. A plain integer, usable in #if. */
#define SB_OPS_REVISION 1

typedef char sb_ops_shift_keeps_the_sign[(-1 >> 1) == -1 ? 1 : -1];

static inline int32_t sb_i32_add(int32_t a, int32_t b) { return (int32_t)((uint32_t)a + (uint32_t)b); }
static inline int32_t sb_i32_sub(int32_t a, int32_t b) { return (int32_t)((uint32_t)a - (uint32_t)b); }
static inline int32_t sb_i32_mul(int32_t a, int32_t b) { return (int32_t)((uint32_t)a * (uint32_t)b); }
static inline int32_t sb_i32_neg(int32_t a) { return (int32_t)(0u - (uint32_t)a); }
static inline int32_t sb_i32_abs(int32_t a) { return a < 0 ? sb_i32_neg(a) : a; }
static inline int32_t sb_i32_div(int32_t a, int32_t b) { return b == -1 ? sb_i32_neg(a) : a / b; }
static inline int32_t sb_i32_rem(int32_t a, int32_t b) { return b == -1 ? 0 : a % b; }
static inline int32_t sb_i32_shl(int32_t a, int32_t n) { return (int32_t)((uint32_t)a << (n & 31)); }
static inline int32_t sb_i32_sar(int32_t a, int32_t n) { return a >> (n & 31); }
static inline int32_t sb_i32_shr(int32_t a, int32_t n) { return (int32_t)((uint32_t)a >> (n & 31)); }
static inline int32_t sb_i32_mulq(int32_t a, int32_t b, int32_t n) {
  return (int32_t)(uint32_t)(uint64_t)(((int64_t)a * b) >> (n & 63));
}
static inline int32_t sb_i32_min(int32_t a, int32_t b) { return b < a ? b : a; }
static inline int32_t sb_i32_max(int32_t a, int32_t b) { return b > a ? b : a; }
static inline int32_t sb_i32_clamp(int32_t x, int32_t lo, int32_t hi) { return x < lo ? lo : x > hi ? hi : x; }
static inline int32_t sb_i32_sign(int32_t a) { return (a > 0) - (a < 0); }

static inline int32_t sb_u32_div(int32_t a, int32_t b) { return (int32_t)((uint32_t)a / (uint32_t)b); }
static inline int32_t sb_u32_rem(int32_t a, int32_t b) { return (int32_t)((uint32_t)a % (uint32_t)b); }
static inline int32_t sb_u32_lt(int32_t a, int32_t b) { return (uint32_t)a < (uint32_t)b; }
static inline int32_t sb_u32_le(int32_t a, int32_t b) { return (uint32_t)a <= (uint32_t)b; }
static inline int32_t sb_u32_gt(int32_t a, int32_t b) { return (uint32_t)a > (uint32_t)b; }
static inline int32_t sb_u32_ge(int32_t a, int32_t b) { return (uint32_t)a >= (uint32_t)b; }

static inline int64_t sb_i64_add(int64_t a, int64_t b) { return (int64_t)((uint64_t)a + (uint64_t)b); }
static inline int64_t sb_i64_sub(int64_t a, int64_t b) { return (int64_t)((uint64_t)a - (uint64_t)b); }
static inline int64_t sb_i64_mul(int64_t a, int64_t b) { return (int64_t)((uint64_t)a * (uint64_t)b); }
static inline int64_t sb_i64_neg(int64_t a) { return (int64_t)((uint64_t)0 - (uint64_t)a); }
static inline int64_t sb_i64_abs(int64_t a) { return a < 0 ? sb_i64_neg(a) : a; }
static inline int64_t sb_i64_div(int64_t a, int64_t b) { return b == -1 ? sb_i64_neg(a) : a / b; }
static inline int64_t sb_i64_rem(int64_t a, int64_t b) { return b == -1 ? 0 : a % b; }
static inline int64_t sb_i64_shl(int64_t a, int32_t n) { return (int64_t)((uint64_t)a << (n & 63)); }
static inline int64_t sb_i64_sar(int64_t a, int32_t n) { return a >> (n & 63); }
static inline int64_t sb_i64_shr(int64_t a, int32_t n) { return (int64_t)((uint64_t)a >> (n & 63)); }
static inline int64_t sb_i64_min(int64_t a, int64_t b) { return b < a ? b : a; }
static inline int64_t sb_i64_max(int64_t a, int64_t b) { return b > a ? b : a; }

#endif
