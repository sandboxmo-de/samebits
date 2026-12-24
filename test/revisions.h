/* The digest test's results for each SB_F32_REVISION, SB_FX_REVISION and SB_OPS_REVISION, oldest first
 * (f64/f64_revisions.h has the f64 module's). Only ever add rows: the ones before the last are
 * what programs built with those revisions compute. A digest test for new functions goes in a
 * section of its own, with 0 for it in the older rows, since new functions don't raise a revision.
 *
 * The digests are samples, so a change that only touches other inputs can get past them. Whoever
 * changes the arithmetic, constants or tables has to raise the revision unless they can show that
 * every result keeps its bits. */
#ifndef SB_TEST_REVISIONS_H
#define SB_TEST_REVISIONS_H

#include <stdint.h>

#include "samebits/samebits.h"

enum { F32_SECTIONS = 2 };

typedef struct F32Revision {
  int revision;
  uint64_t digest[F32_SECTIONS]; /* in the order of the digest test's sections */
} F32Revision;

static const F32Revision f32_revisions[] = {
    {1,
     {0x8b338f1869fd6134ull,   /* trig */
      0xb9948aed26483238ull}}, /* exp2 */
};

#define F32_REVISION_COUNT ((int)(sizeof f32_revisions / sizeof f32_revisions[0]))

#include "samebits/ops_int.h"

typedef struct OpsRevision {
  int revision;
  uint64_t digest;
} OpsRevision;

static const OpsRevision ops_revisions[] = {
    {1, 0x93d21d57a9be5b88ull},
};

#define OPS_REVISION_COUNT ((int)(sizeof ops_revisions / sizeof ops_revisions[0]))

#if SB_FX
#include "samebits/fx.h"

typedef struct FxRevision {
  int revision;
  uint64_t digest;
} FxRevision;

static const FxRevision fx_revisions[] = {
    {1, 0x8a72371365641b2eull},
};

#define FX_REVISION_COUNT ((int)(sizeof fx_revisions / sizeof fx_revisions[0]))
#endif

#endif
