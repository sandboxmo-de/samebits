/* The determinism digest: runs every function over a large fixed set of inputs and hashes
 * the bit patterns of what comes out. Every platform has to print the same digests, and they
 * have to equal the ones checked in (revisions.h and f64/f64_revisions.h).
 *
 * Inputs come from integer arithmetic only (bit patterns, and integers scaled by powers of two),
 * so they're the same everywhere before the library touches them. The float functions' NaNs are
 * hashed as one pattern, since IEEE 754 leaves a NaN's sign and payload to the hardware. */
#include "determinism.h"

#include <stdio.h>
#include <string.h>

#include "samebits/samebits.h"
#include "revisions.h"
#if SB_FX
#include "samebits/fx.h"
#endif
#if SB_F64
#include "samebits/f64.h"
#include "f64/f64_revisions.h"
#endif

typedef struct Hash {
  uint64_t h;
} Hash;

static void hash_u32(Hash* s, uint32_t u) {
  /* FNV-1a over the four bytes, low byte first */
  for (int i = 0; i < 4; i++) {
    s->h ^= (u >> (8 * i)) & 0xFFu;
    s->h *= 0x100000001B3ull;
  }
}

static void hash_f(Hash* s, float f) {
  uint32_t u;
  memcpy(&u, &f, sizeof u);
  if ((u & 0x7FFFFFFFu) > 0x7F800000u) u = 0x7FC00000u;
  hash_u32(s, u);
}

static float from_bits(uint32_t u) {
  float f;
  memcpy(&f, &u, sizeof f);
  return f;
}

static void section_trig(Hash* s) {
  /* 2^20 bit patterns spread over all of them (NaNs and infinities included), and 2^19 evenly
   * spaced arguments in [-32, 32) and [-1, 1) */
  for (uint32_t i = 0; i < (1u << 20); i++) {
    float x = from_bits(i * 4099u + 17u);
    float sn, cs;
    sb_sincosf(x, &sn, &cs);
    hash_f(s, sb_sinf(x));
    hash_f(s, sb_cosf(x));
    hash_f(s, sn);
    hash_f(s, cs);
    hash_f(s, sb_tanf(x));
    hash_f(s, sb_atanf(x));
    hash_f(s, sb_asinf(x));
    hash_f(s, sb_acosf(x));
    hash_f(s, sb_atan2f(x, from_bits(i * 2654435761u)));
  }
  for (int32_t i = -(1 << 18); i < (1 << 18); i++) {
    float x = (float)i * (1.0f / 8192.0f);
    float u = (float)i * (1.0f / 262144.0f);
    hash_f(s, sb_sinf(x));
    hash_f(s, sb_cosf(x));
    hash_f(s, sb_tanf(x));
    hash_f(s, sb_atanf(x));
    hash_f(s, sb_asinf(u));
    hash_f(s, sb_acosf(u));
    hash_f(s, sb_atan2f(x, u));
  }
}

static void section_exp2(Hash* s) {
  /* 2^20 bit patterns spread over all of them, every 1/4096 over [-152, 130), and every 1/65536
   * over [-10, 10) where callers use it */
  for (uint32_t i = 0; i < (1u << 20); i++) hash_f(s, sb_exp2f(from_bits(i * 4099u + 17u)));
  for (int32_t i = -152 * 4096; i < 130 * 4096; i++) hash_f(s, sb_exp2f((float)i * (1.0f / 4096.0f)));
  for (int32_t i = -10 * 65536; i < 10 * 65536; i++) hash_f(s, sb_exp2f((float)i * (1.0f / 65536.0f)));
}

#if SB_FX
/* sine and cosine of every angle in a turn and of 2^16 int32 angles spread over the whole range,
 * then 2^x for every x in [-18, 16) in Q16 and for the same spread. scripts/gen_fx_tables.py
 * prints the same digest from its correctly rounded references. */
static void section_fx(Hash* s) {
  for (int32_t u = 0; u < 65536; u++) hash_u32(s, (uint32_t)sb_fx_sin(u));
  for (int32_t u = 0; u < 65536; u++) hash_u32(s, (uint32_t)sb_fx_cos(u));
  for (uint32_t i = 0; i < 65536u; i++) {
    int32_t a = (int32_t)(i * 0x9E3779B1u);
    hash_u32(s, (uint32_t)sb_fx_sin(a));
    hash_u32(s, (uint32_t)sb_fx_cos(a));
  }
  for (int32_t x = -18 * 65536; x < 16 * 65536; x++) hash_u32(s, (uint32_t)sb_fx_exp2(x));
  for (uint32_t i = 0; i < 65536u; i++) hash_u32(s, (uint32_t)sb_fx_exp2((int32_t)(i * 0x9E3779B1u)));
}
#endif

#if SB_F64
/* The bits as they are, NaNs included, since the f64 module returns only one. */
static void hash_d(Hash* s, double d) {
  uint64_t u;
  memcpy(&u, &d, sizeof u);
  hash_u32(s, (uint32_t)u);
  hash_u32(s, (uint32_t)(u >> 32));
}

static double d_from_bits(uint64_t u) {
  double d;
  memcpy(&d, &u, sizeof d);
  return d;
}

/* A double with the given sign bit and exponent field and 52 bits from r. */
static double d_make(uint64_t sign, uint32_t field, uint64_t r) {
  return d_from_bits(((sign & 1u) << 63) | ((uint64_t)field << 52) | (r & 0xFFFFFFFFFFFFFull));
}

static void f64_all(Hash* s, double x, double y) {
  double sn, cs;
  sb_f64_sincos(x, &sn, &cs);
  hash_d(s, sb_f64_sin(x));
  hash_d(s, sb_f64_cos(x));
  hash_d(s, sn);
  hash_d(s, cs);
  hash_d(s, sb_f64_tan(x));
  hash_d(s, sb_f64_asin(x));
  hash_d(s, sb_f64_acos(x));
  hash_d(s, sb_f64_atan(x));
  hash_d(s, sb_f64_atan2(x, y));
  hash_d(s, sb_f64_exp(x));
  hash_d(s, sb_f64_exp2(x));
  hash_d(s, sb_f64_log(x));
  hash_d(s, sb_f64_log2(x));
  hash_d(s, sb_f64_pow(x, y));
}

/* Every f64 function on: all pairs of 24 special values; 2^17 bit patterns spread over all
 * doubles; 2^17 numbers of ordinary size, |x| from 2^-16 to 2^16; and 2^16 each close to 1, in
 * [-1, 1) and in [-745, 745). The inputs are made from bits. */
static void section_f64(Hash* s) {
  static const uint64_t special[24] = {
      0x0000000000000000ull, 0x8000000000000000ull, 0x3FF0000000000000ull, 0xBFF0000000000000ull,
      0x7FF0000000000000ull, 0xFFF0000000000000ull, 0x7FF8000000000000ull, 0xFFFC000000001234ull,
      0x7FF0000000000001ull, 0x0000000000000001ull, 0x8000000000000001ull, 0x000FFFFFFFFFFFFFull,
      0x0010000000000000ull, 0x7FEFFFFFFFFFFFFFull, 0xFFEFFFFFFFFFFFFFull, 0x4000000000000000ull,
      0xC008000000000000ull, 0x3FE0000000000000ull, 0xBFE0000000000000ull, 0x3FF921FB54442D18ull,
      0x400921FB54442D18ull, 0x4340000000000001ull, 0x3FEFFFFFFFFFFFFFull, 0x3FF0000000000001ull,
  };
  for (int i = 0; i < 24; i++)
    for (int j = 0; j < 24; j++) f64_all(s, d_from_bits(special[i]), d_from_bits(special[j]));
  uint64_t a = 0x243F6A8885A308D3ull;
  for (uint32_t i = 0; i < (1u << 17); i++) {
    a = a * 6364136223846793005ull + 1442695040888963407ull;
    uint64_t u = a ^ (a >> 32), v = (u * 0x9E3779B97F4A7C15ull) ^ (u >> 29);
    f64_all(s, d_from_bits(u), d_from_bits(v));
    f64_all(s, d_make(u >> 63, 1007u + (uint32_t)((u >> 52) & 31u), u), d_make(v >> 63, 1018u + (uint32_t)((v >> 52) & 7u), v));
    if (i & 1u) continue;
    double w = d_make(0, 1023, v) - 1.0; /* [0, 1) in steps of 2^-52 */
    double one = d_make(0, 1023, u >> 7);
    f64_all(s, (i & 2u) ? one : 2.0 - one, d_make(v >> 63, 1023u + (uint32_t)((v >> 52) & 15u), v));
    f64_all(s, (i & 2u) ? w : w - 1.0, w);
    f64_all(s, (w - 0.5) * 1490.0, (w - 0.5) * 8.0);
  }
}
#endif

/* The digest listed for a section's current revision, or 0 when its list doesn't end with that
 * revision or isn't numbered 1, 2, 3 and so on. */
static uint64_t expected_f32(int section) {
  for (int i = 0; i < F32_REVISION_COUNT; i++)
    if (f32_revisions[i].revision != i + 1) return 0;
  return F32_REVISION_COUNT == SB_F32_REVISION ? f32_revisions[F32_REVISION_COUNT - 1].digest[section] : 0;
}

#if SB_FX
static uint64_t expected_fx(int section) {
  (void)section;
  for (int i = 0; i < FX_REVISION_COUNT; i++)
    if (fx_revisions[i].revision != i + 1) return 0;
  return FX_REVISION_COUNT == SB_FX_REVISION ? fx_revisions[FX_REVISION_COUNT - 1].digest : 0;
}
#endif

#if SB_F64
static uint64_t expected_f64(int section) {
  (void)section;
  for (int i = 0; i < F64_REVISION_COUNT; i++)
    if (f64_revisions[i].revision != i + 1) return 0;
  return F64_REVISION_COUNT == SB_F64_REVISION ? f64_revisions[F64_REVISION_COUNT - 1].digest : 0;
}
#endif

typedef struct Section {
  const char* name;
  void (*run)(Hash* s);
  uint64_t (*expected)(int section);
  const char* macro; /* the revision its results belong to, and the list with the digests */
  int revision;
  const char* list;
} Section;

#define F32 expected_f32, "SB_F32_REVISION", SB_F32_REVISION, "test/revisions.h"

/* the f32 sections come first, in the order of F32Revision's digests */
static const Section sections[] = {
    {"trig", section_trig, F32},
    {"exp2", section_exp2, F32},
#if SB_FX
    {"fx", section_fx, expected_fx, "SB_FX_REVISION", SB_FX_REVISION, "test/revisions.h"},
#endif
#if SB_F64
    {"f64", section_f64, expected_f64, "SB_F64_REVISION", SB_F64_REVISION, "test/f64/f64_revisions.h"},
#endif
};

int sb_determinism_run(int print_all) {
  int bad = 0;
  for (size_t i = 0; i < sizeof sections / sizeof sections[0]; i++) {
    Hash s;
    s.h = 0xCBF29CE484222325ull;
    sections[i].run(&s);
    int ok = s.h == sections[i].expected((int)i);
    if (!ok) bad++;
    if (print_all || !ok) {
      printf("samebits digest %-20s %08lx%08lx %s\n", sections[i].name, (unsigned long)(s.h >> 32),
             (unsigned long)(s.h & 0xFFFFFFFFu), ok ? "ok" : "MISMATCH");
    }
    if (!ok)
      printf("  This isn't the digest %s has for %s %d. If the results are meant to\n"
             "  change, raise %s and add the new digest there.\n",
             sections[i].list, sections[i].macro, sections[i].revision, sections[i].macro);
  }
  printf("samebits determinism: %s\n", bad ? "FAILED" : "all digests match");
  return bad ? 1 : 0;
}
