/* The determinism digest on the Wii. stdout goes to OSREPORT, which Dolphin logs, and the
 * program ends with exit(0) so a headless Dolphin stops by itself; the digests and the summary
 * line are the result.
 *
 * libogc starts the main thread with FPSCR[NI] set, which flushes denormal results to zero
 * and so changes some answers next to every other platform. It's cleared here before
 * anything else runs: that's what any Wii program that wants bit-exact results has to
 * do on each thread that uses it. */
#include <gccore.h>
#include <ogc/lwp_watchdog.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../determinism.h"
#define SB_WII_ROOT 1 /* checked here whether or not the library was built with it */
#include "../root_check.h"

static uint32_t read_fpscr(void) {
  double d;
  uint64_t u;
  __asm__ volatile("mffs %0" : "=f"(d));
  memcpy(&u, &d, sizeof u);
  return (uint32_t)u;
}

int main(void) {
  SYS_STDIO_Report(true);
  setvbuf(stdout, NULL, _IOLBF, 0);
  uint32_t before = read_fpscr();
#ifndef SB_WII_KEEP_NI /* defined only to see what flushing denormals does to the digests */
  __asm__ volatile("mtfsb0 29"); /* NI, non-IEEE mode */
#endif
  uint32_t after = read_fpscr();
  printf("samebits wii: FPSCR %08lx at start, %08lx after clearing NI\n", (unsigned long)before, (unsigned long)after);
  u64 start = gettime();
  int rc = sb_determinism_run(1);
  u64 end = gettime();
  u64 root = gettime();
  unsigned long differ = root_check();
  printf("samebits wii: square roots from the estimate: %lu differ, checked in %lu ms\n", differ,
         (unsigned long)ticks_to_millisecs(gettime() - root));
  if (differ) rc = 1;
  printf("samebits wii: finished with %d after %lu ms\n", rc, (unsigned long)ticks_to_millisecs(end - start));
  fflush(stdout);
  exit(0);
}
