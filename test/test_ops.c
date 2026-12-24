/* ops.h: the results its header promises, and the exact functions against the C library's, which are
 * exact too. */
#include "samebits/ops.h"
#include "check.h"

int ops_int_alone(void);

static uint64_t raw(double x) {
  uint64_t u;
  memcpy(&u, &x, sizeof u);
  return u;
}
#define SAME(a, b) CHECK(sb_f64_bits(a) == sb_f64_bits(b))

static void integers(void) {
  CHECK(ops_int_alone());
  CHECK(sb_i32_add(INT32_MAX, 1) == INT32_MIN && sb_i32_sub(INT32_MIN, 1) == INT32_MAX);
  CHECK(sb_i32_mul(65536, 65536) == 0 && sb_i32_neg(INT32_MIN) == INT32_MIN && sb_i32_abs(INT32_MIN) == INT32_MIN);
  CHECK(sb_i32_div(-7, 2) == -3 && sb_i32_rem(-7, 2) == -1 && sb_i32_rem(7, -2) == 1);
  CHECK(sb_i32_div(INT32_MIN, -1) == INT32_MIN && sb_i32_rem(INT32_MIN, -1) == 0 && sb_i32_div(5, -1) == -5);
  CHECK(sb_i32_shl(1, 33) == 2 && sb_i32_shl(1, -1) == INT32_MIN && sb_i32_sar(-8, 33) == -4 && sb_i32_shr(-1, 28) == 15);
  CHECK(sb_i32_mulq(-1, 1, 1) == -1 && sb_i32_mulq(INT32_MIN, INT32_MIN, 31) == INT32_MIN);
  CHECK(sb_i32_clamp(5, 9, 1) == 9 && sb_i32_sign(-3) == -1 && sb_i32_sign(0) == 0);
  CHECK(sb_i64_add(INT64_MAX, 1) == INT64_MIN && sb_i64_abs(INT64_MIN) == INT64_MIN);
  CHECK(sb_i64_div(INT64_MIN, -1) == INT64_MIN && sb_i64_rem(INT64_MIN, -1) == 0 && sb_i64_rem(-7, 2) == -1);
  CHECK(sb_i64_shl(1, 65) == 2 && sb_i64_sar(INT64_MIN, 63) == -1 && sb_i64_shr(-1, 60) == 15);
}

static void conversions(void) {
  const double nan = sb_f64_from_bits(0xFFF8000000000001ull);
  CHECK(sb_f64_to_i32(nan) == 0 && sb_f64_to_i64(nan) == 0 && sb_f32_to_i32((float)nan) == 0);
  CHECK(sb_f64_to_i32(-2147483648.9) == INT32_MIN && sb_f64_to_i32(-2147483649.0) == INT32_MIN);
  CHECK(sb_f64_to_i32(2147483647.9) == INT32_MAX && sb_f64_to_i32(2147483648.0) == INT32_MAX);
  CHECK(sb_f64_to_i32(-1.9) == -1 && sb_f64_to_i32((double)INFINITY) == INT32_MAX);
  CHECK(sb_f64_to_i64(9223372036854774784.0) == 9223372036854774784LL && sb_f64_to_i64(9223372036854775808.0) == INT64_MAX);
  CHECK(sb_f64_to_i64(-9223372036854775808.0) == INT64_MIN && sb_f64_to_i64(-1e30) == INT64_MIN);
  CHECK(sb_f32_to_i32(2147483648.0f) == INT32_MAX && sb_f32_to_i32(-3e9f) == INT32_MIN);
  CHECK(sb_i32_to_f32(16777217) == 16777216.0f && sb_i32_to_f32(16777219) == 16777220.0f);
  CHECK(sb_i64_to_f64(9007199254740993LL) == 9007199254740992.0 && sb_i64_to_f64(9007199254740995LL) == 9007199254740996.0);
  CHECK(sb_f64_to_f32(1.0 + 1.0 / 16777216.0) == 1.0f);
}

static void choices(void) {
  const double nan = sb_f64_from_bits(SB_OPS_NAN64);
  CHECK(sb_f64_min(nan, 1.0) != sb_f64_min(nan, 1.0) && sb_f64_min(1.0, nan) == 1.0 && sb_f64_max(1.0, nan) == 1.0);
  CHECK(raw(sb_f64_min(0.0, -0.0)) == 0 && raw(sb_f64_max(-0.0, 0.0)) == raw(-0.0));
  CHECK(sb_f64_clamp(5.0, 9.0, 1.0) == 9.0 && sb_f64_sign(nan) == 0.0 && sb_f64_sign(-2.0) == -1.0);
  CHECK(sb_f64_step(1.0, 1.0) == 1.0 && sb_f64_step(1.0, 0.9) == 0.0);
  CHECK(sb_f64_smoothstep(0.0, 1.0, 0.5) == 0.5 && sb_f64_smoothstep(1.0, 1.0, 1.0) == 0.0);
  CHECK(sb_f64_mod(-7.5, 2.0) == 0.5 && sb_f64_fmod(-7.5, 2.0) == -1.5 && sb_f64_fract(-0.25) == 0.75);
  CHECK(sb_f64_bits(sb_f64_from_bits(0xFFF0000000000001ull)) == SB_OPS_NAN64);
  CHECK(sb_f32_bits(sb_f32_from_bits(0xFFC12345u)) == SB_OPS_NAN32 && sb_f32_bits(-0.0f) == 0x80000000u);
  CHECK(sb_ops_environment_ok());
}

/* The sign of a zero counts here, and any NaN equals any other. */
static void against_libm(double x, double y) {
  SAME(sb_f64_floor(x), floor(x));
  SAME(sb_f64_ceil(x), ceil(x));
  SAME(sb_f64_trunc(x), trunc(x));
  SAME(sb_f64_round(x), round(x));
  SAME(sb_f64_fmod(x, y), fmod(x, y));
}

/* The unsigned functions against 64-bit arithmetic, which holds every uint32_t */
static void unsigned_ones(void) {
  static const uint32_t v[] = {0,          1,          2,          3,          7,           10,          0xFFFF,     0x10000,
                               0x7FFFFFFF, 0x80000000, 0x80000001, 0xFFFFFFFE, 0xFFFFFFFFu, 4000000000u, 1234567890, 2147483655u};
  for (int i = 0; i < 16; i++) {
    int32_t a = (int32_t)v[i];
    int64_t wide = (int64_t)v[i];
    CHECK(sb_u32_to_f64(a) == (double)wide);
    CHECK(sb_f64_to_u32((double)wide) == a && sb_f64_to_u32((double)wide + 0.75) == a);
    for (int j = 0; j < 16; j++) {
      int32_t b = (int32_t)v[j];
      int64_t w = (int64_t)v[j];
      if (w) CHECK((int64_t)(uint32_t)sb_u32_div(a, b) == wide / w && (int64_t)(uint32_t)sb_u32_rem(a, b) == wide % w);
      CHECK(sb_u32_lt(a, b) == (wide < w) && sb_u32_le(a, b) == (wide <= w));
      CHECK(sb_u32_gt(a, b) == (wide > w) && sb_u32_ge(a, b) == (wide >= w));
    }
  }
  CHECK(sb_f64_to_u32((double)NAN) == 0 && sb_f64_to_u32(-0.0) == 0 && sb_f64_to_u32(-0.999) == 0);
  CHECK(sb_f64_to_u32(-1.0) == 0 && sb_f64_to_u32(-(double)INFINITY) == 0);
  CHECK(sb_f64_to_u32(4294967296.0) == -1 && sb_f64_to_u32((double)INFINITY) == -1 && sb_f64_to_u32(1e300) == -1);
}

int main(void) {
  static const double edges[] = {0.0,    0.25,  0.49999999999999994, 0.5, 0.75, 1.0, 1.5, 2.5, 3.0, 4503599627370495.5,
                                 4503599627370496.0, 4503599627370497.0, 9007199254740991.0, 1e300, 5e-324,
                                 2.2250738585072014e-308, 2.225073858507201e-308, 1.7976931348623157e308};
  integers();
  unsigned_ones();
  conversions();
  choices();
  for (int i = 0; i < 72; i++)
    for (int j = 0; j < 72; j++) {
      double x = i % 4 == 3 ? (double)INFINITY : edges[i / 4], y = j % 4 == 3 ? (double)NAN : edges[j / 4];
      against_libm(i & 1 ? -x : x, j & 1 ? -y : y);
    }
  against_libm(1.0, (double)INFINITY);
  uint64_t a = 0xA4093822299F31D0ull;
  for (uint32_t i = 0; i < 400000u && check_failures < 20; i++) {
    a = a * 6364136223846793005ull + 1442695040888963407ull;
    uint64_t u = a ^ (a >> 32), v = (u * 0x9E3779B97F4A7C15ull) ^ (u >> 29);
    against_libm(sb_f64_from_bits(u), sb_f64_from_bits(v));
    u = (u & 0x800FFFFFFFFFFFFFull) | ((uint64_t)(1015u + (uint32_t)((u >> 52) & 63u)) << 52);
    v = (v & 0x800FFFFFFFFFFFFFull) | ((uint64_t)(1015u + (uint32_t)((v >> 52) & 31u)) << 52);
    against_libm(sb_f64_from_bits(u), sb_f64_from_bits(v));
    against_libm(sb_f64_from_bits(u & 0x800FFFFFFFFFFFFFull), sb_f64_from_bits(v & 0x801FFFFFFFFFFFFFull));
  }
  return check_done("test_ops");
}
