/* A few macros for the tests. Each test program counts its failures and returns nonzero if
 * there were any. */
#ifndef SB_TEST_CHECK_H
#define SB_TEST_CHECK_H

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "samebits/samebits.h"

static int check_failures = 0;

#define CHECK(cond)                                                    \
  do {                                                                 \
    if (!(cond)) {                                                     \
      printf("%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); \
      check_failures++;                                                \
    }                                                                  \
  } while (0)

#define CHECK_NEAR(a, b, eps)                                                                       \
  do {                                                                                              \
    double check_a_ = (double)(a), check_b_ = (double)(b);                                          \
    if (!(fabs(check_a_ - check_b_) <= (double)(eps))) {                                           \
      printf("%s:%d: %s = %.9g, expected %s = %.9g (within %g)\n", __FILE__, __LINE__, #a, check_a_, \
             #b, check_b_, (double)(eps));                                                          \
      check_failures++;                                                                             \
    }                                                                                               \
  } while (0)

static int check_done(const char* name) {
  if (check_failures) {
    printf("%s: %d failed\n", name, check_failures);
    return 1;
  }
  printf("%s: ok\n", name);
  return 0;
}

#endif
