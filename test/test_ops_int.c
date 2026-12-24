/* ops_int.h by itself: it needs no floating point and no other header of samebits. */
#include "samebits/ops_int.h"

#if defined(FLT_RADIX) || defined(SB_SAMEBITS_H)
#error "ops_int.h includes more than it says"
#endif

int ops_int_alone(void);
int ops_int_alone(void) { return sb_i32_mulq(3 << 16, -(5 << 16), 16) == -(15 << 16); }
