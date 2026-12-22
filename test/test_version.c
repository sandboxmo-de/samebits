/* The version macros agree with each other and with the compiled library. */
#include "check.h"

/* The version number has to work in the preprocessor too. */
#if SB_VERSION_NUMBER < 0x000201
#error "SB_VERSION_NUMBER is wrong in #if"
#endif

#include <stdio.h>

int main(void) {
  char s[32];
  snprintf(s, sizeof s, "%d.%d.%d", SB_VERSION_MAJOR, SB_VERSION_MINOR, SB_VERSION_PATCH);
  CHECK(strcmp(s, SB_VERSION) == 0);
  CHECK(SB_VERSION_NUMBER ==
        ((uint32_t)SB_VERSION_MAJOR << 16 | (uint32_t)SB_VERSION_MINOR << 8 | (uint32_t)SB_VERSION_PATCH));
  CHECK(sb_version() == SB_VERSION_NUMBER);
  return check_done("test_version");
}
