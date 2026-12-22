#ifndef SB_TEST_DETERMINISM_H
#define SB_TEST_DETERMINISM_H

#include <stdint.h>

/* Runs every section, prints each digest (all of them when print_all, else only mismatches)
 * and a summary line, and returns 0 when every digest equals the checked-in one. */
int sb_determinism_run(int print_all);

#endif
