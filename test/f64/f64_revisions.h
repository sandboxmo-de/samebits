/* The digest test's f64 section for each SB_F64_REVISION, oldest first. Only ever add to this
 * list: the entries before the last are what programs built with those revisions compute.
 *
 * The digest covers about 460,000 inputs, so a change that only touches others can get past it.
 * Whoever changes f64's arithmetic, constants or tables has to raise the revision unless they can
 * show that every result keeps its bits. */
#ifndef SB_TEST_F64_REVISIONS_H
#define SB_TEST_F64_REVISIONS_H

#include <stdint.h>

#include "samebits/f64.h"

typedef struct F64Revision {
  int revision;
  uint64_t digest;
} F64Revision;

static const F64Revision f64_revisions[] = {
    {1, 0xbb8c4636b84d669bull}, /* from before samebits 1.0.0, with exp2 not always correctly rounded */
    {2, 0x999ef51538d5f74dull}, /* exp2 correctly rounded */
};

#define F64_REVISION_COUNT ((int)(sizeof f64_revisions / sizeof f64_revisions[0]))

#endif
