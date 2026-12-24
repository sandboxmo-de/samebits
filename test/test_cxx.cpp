// samebits from C++: every header compiles as C++, and the library's sources, compiled as C++ into
// the samebits_cxx library this links against, give the same answers as the C build.
#include "samebits/ops.h"
#include "samebits/samebits.h"
#if SB_FX
#include "samebits/fx.h"
#endif
#if SB_F64
#include "samebits/f64.h"
#endif

#include <cstdio>
#include <cstring>

static uint32_t bits(float f) {
  uint32_t u;
  std::memcpy(&u, &f, sizeof u);
  return u;
}

int main() {
  int failures = 0;
  // correctly rounded values, which the C build returns too
  float s = 0, c = 0;
  sb_sincosf(0.5f, &s, &c);
  if (bits(s) != 0x3EF57744u || bits(c) != 0x3F60A940u || sb_sinf(0.5f) != s || sb_cosf(0.5f) != c ||
      sb_atan2f(0.0f, -1.0f) != SB_PI || sb_exp2f(-3.0f) != 0.125f || sb_version() != SB_VERSION_NUMBER) {
    std::printf("f32: %.9g (%08lx) %.9g (%08lx)\n", s, (unsigned long)bits(s), c, (unsigned long)bits(c));
    failures++;
  }
  if (sb_i32_div(INT32_MIN, -1) != INT32_MIN || sb_f64_to_i32(-1e10) != INT32_MIN || sb_f64_round(-2.5) != -3.0 ||
      sb_f64_fmod(-7.5, 2.0) != -1.5 || !sb_ops_environment_ok()) {
    std::printf("ops\n");
    failures++;
  }
#if SB_FX
  // the C++ build of fx gives the same integers: 1 / sqrt 2 at an eighth of a turn, sqrt 2
  int32_t fs = 0, fc = 0;
  sb_fx_sincos(8192, &fs, &fc);
  if (fs != 46341 || fc != 46341 || sb_fx_sin(16384) != 65536 || sb_fx_exp2(32768) != 92682 ||
      sb_fx_exp2(-17 * 65536) != 0) {
    std::printf("fx\n");
    failures++;
  }
#endif
#if SB_F64
  // exact results, so the C++ build has to give them too; pi / 6 is asin 1/2 correctly rounded
  if (sb_f64_pow(3.0, 33.0) != 5559060566555523.0 || sb_f64_log2(0.125) != -3.0 || sb_f64_exp2(10.0) != 1024.0 ||
      sb_f64_asin(0.5) != 0.5235987755982989 || sb_f64_atan2(-0.0, -1.0) != -3.141592653589793) {
    std::printf("f64\n");
    failures++;
  }
#endif
  std::printf("test_cxx: %s\n", failures ? "failed" : "ok");
  return failures ? 1 : 0;
}
