/* samebits/fx.h: sine, cosine and 2^x in 16.16 fixed point, with integer arithmetic only.
 *
 * The module is built when samebits is configured with -DSB_FX=ON, which is the default. Linking
 * samebits then defines SB_FX=1 for the code that links it.
 *
 * It's for builds with no floating point at all, such as an ARM7TDMI with no FPU: the code
 * uses only int32 and int64 multiplies, adds and shifts, and a few small constant tables
 * (2,568 bytes in all). There are no floats, no divisions and no libm calls, so every platform
 * returns the same bits.
 *
 * Every result is the correctly rounded one: the nearest Q16 value to the exact function,
 * checked on every input by scripts/gen_fx_tables.py and test/fx/test_fx.c.
 *
 * Angles are in Q16 turns: 65536 is one turn, 16384 a quarter turn (90 degrees). Any int32 is
 * accepted, and only its low 16 bits matter, so the angle wraps the way an int32 or uint16
 * angle counter does. Results are Q16, 65536 = 1.0, so sine and cosine are in -65536..65536.
 *
 *   sb_fx_sin(0) == 0, sb_fx_sin(16384) == 65536, sb_fx_sin(-x) == -sb_fx_sin(x),
 *   sb_fx_cos(x) == sb_fx_sin(x + 16384), and both are periodic in 65536.
 *
 * Nothing allocates and there's no state. */
#ifndef SB_FX_H
#define SB_FX_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Which results this build of the module gives. It goes up by one whenever any function returns a
 * different value for any argument, and stays put for changes that keep every value and for new
 * functions, so networked peers can compare it and replays can record it, as with
 * SB_F32_REVISION and SB_F64_REVISION. A plain integer, usable in #if. */
#define SB_FX_REVISION 1

/* One turn, a quarter turn and 1.0, in the module's units. */
#define SB_FX_TURN 65536
#define SB_FX_QUARTER 16384
#define SB_FX_ONE 65536

/* exp2's range in Q16: sb_fx_exp2(x) is 0 for x < SB_FX_EXP2_MIN, and INT32_MAX for
 * x > SB_FX_EXP2_MAX. */
#define SB_FX_EXP2_MIN (-1114111) /* -17 + 1/65536 */
#define SB_FX_EXP2_MAX 983039     /* 15 - 1/65536 */

/* sin(2 pi turns / 65536) in Q16. */
int32_t sb_fx_sin(int32_t turns_q16);

/* cos(2 pi turns / 65536) in Q16. */
int32_t sb_fx_cos(int32_t turns_q16);

/* Both at once; the same values as sb_fx_sin and sb_fx_cos. Either pointer may be NULL. */
void sb_fx_sincos(int32_t turns_q16, int32_t* s, int32_t* c);

/* 2^(x / 65536) in Q16, for x in Q16.
 *
 * For x in SB_FX_EXP2_MIN..SB_FX_EXP2_MAX (about -17.0 to 15.0) the result is the correctly
 * rounded Q16 value, from 1 up to 2,147,460,935. At or above 15.0 (x >= 983040) the true value
 * is at least 2^31, and the result saturates to INT32_MAX. At or below -17.0 (x <= -1114112)
 * it's at most half a Q16 unit, and the result is 0; at exactly -17.0 the value is 0.5, a tie,
 * which rounds to even. Every integer x / 65536 in range gives its power of two exactly, and
 * sb_fx_exp2(0) is 65536. The result is never negative, and it never decreases as x grows. */
int32_t sb_fx_exp2(int32_t x_q16);

#ifdef __cplusplus
}
#endif

#endif
