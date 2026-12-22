/* Sine, cosine and 2^x in 16.16 fixed point. See samebits/fx.h.
 *
 * Integer arithmetic only. The tables come from scripts/gen_fx_tables.py, which also runs a
 * Python copy of this file's arithmetic on every input and checks that each result is the
 * correctly rounded one; keep the two in step.
 *
 * Sine. The angle is folded into the first quarter turn, x in 0..16384, using
 * sin(1/2 - x) = sin x and sin(x + 1/2) = -sin x (in turns). Then x = 64 i + r, with r in
 * -32..31, so a = 2 pi i / 1024 is a table point and d = 2 pi r / 65536 is under 0.0031 rad:
 *
 *   sin(a + d) = sin a - sin a (1 - cos d) + cos a sin d
 *
 * with cos a = sin(2 pi (256 - i) / 1024) from the same table. The sum is formed in Q62 in a
 * uint64 and rounded to Q16 once. sin a has to be good to about 2^-34 for every result to round
 * the right way (at 3679 turns, sin x * 65536 is within 6e-6 of a half), so the table keeps it in
 * Q40, as 32 + 8 bits. The other two terms are small and need far less.
 *
 * 2^x. x = 65536 k + f, with f in 0..65535 split into 6, 5 and 5 bits h, m, l, so
 * 2^(f / 65536) = 2^(h / 64) 2^(m / 2048) 2^(l / 65536): three Q63 table entries and two
 * 64 x 64-bit high products, built from 32 x 32-bit ones. That gives 2^(f / 65536) in Q61 within
 * a few units, and the result is that times 2^(k + 16 - 61), rounded with one shift. */
#include "samebits/fx.h"

#include "fx_tables.h"

/* The high 64 bits of a * b. */
static uint64_t mulhi64(uint64_t a, uint64_t b) {
  uint64_t al = (uint32_t)a, ah = a >> 32, bl = (uint32_t)b, bh = b >> 32;
  uint64_t ll = al * bl, lh = al * bh, hl = ah * bl, hh = ah * bh;
  uint64_t mid = (ll >> 32) + (uint32_t)lh + (uint32_t)hl;
  return hh + (lh >> 32) + (hl >> 32) + (mid >> 32);
}

/* sin of u / 65536 turns, for the low 16 bits of u. */
static int32_t fx_sin_u(uint32_t u) {
  uint32_t quad = (u >> 14) & 3u, x = u & 0x3FFFu;
  if (quad & 1u) x = 16384u - x;
  uint32_t i = (x + 32u) >> 6;
  int32_t r = (int32_t)x - (int32_t)(i << 6);
  uint32_t a = (uint32_t)(r < 0 ? -r : r);
  uint64_t v;
  if (i == 0) {
    v = (uint64_t)fx_sin_d[a] << 22; /* sin d; r >= 0 here */
  } else if (i == 256) {
    v = ((uint64_t)1 << 62) - ((uint64_t)fx_cos_e[a] << 14); /* cos d; r <= 0 here */
  } else {
    uint64_t s = fx_sin_t[i], c = fx_sin_t[256 - i];
    uint64_t d = (c * fx_sin_d[a]) >> 10;
    v = (s << 30) + ((uint64_t)fx_sin_lo[i] << 22) - ((s * fx_cos_e[a]) >> 18);
    v = r < 0 ? v - d : v + d;
  }
  int32_t m = (int32_t)((v + ((uint64_t)1 << 45)) >> 46);
  return (quad & 2u) ? -m : m;
}

int32_t sb_fx_sin(int32_t turns_q16) { return fx_sin_u((uint32_t)turns_q16); }

int32_t sb_fx_cos(int32_t turns_q16) { return fx_sin_u((uint32_t)turns_q16 + 16384u); }

void sb_fx_sincos(int32_t turns_q16, int32_t* s, int32_t* c) {
  if (s) *s = sb_fx_sin(turns_q16);
  if (c) *c = sb_fx_cos(turns_q16);
}

int32_t sb_fx_exp2(int32_t x_q16) {
  if (x_q16 < SB_FX_EXP2_MIN) return 0;
  if (x_q16 > SB_FX_EXP2_MAX) return INT32_MAX;
  uint32_t u = (uint32_t)(x_q16 + 1114112); /* 1..2^21 - 1: x + 17, so the shift is a floor */
  int32_t k = (int32_t)(u >> 16) - 17;
  uint32_t f = u & 0xFFFFu;
  uint64_t p = mulhi64(fx_exp_h[f >> 10], fx_exp_m[(f >> 5) & 31u]); /* Q62 */
  p = mulhi64(p, fx_exp_l[f & 31u]);                                  /* Q61 */
  uint32_t shift = (uint32_t)(45 - k);                                /* 31..62 */
  return (int32_t)((p + ((uint64_t)1 << (shift - 1))) >> shift);
}
