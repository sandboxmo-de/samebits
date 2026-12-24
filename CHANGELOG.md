# Changelog

samebits follows semantic versioning. A new function raises the minor number. Any change to what an
existing function returns raises the major number, since code that replays recorded inputs depends
on those bits, and so does removing a function. A fix that changes no result raises the patch
number.

## 1.1.0 (unreleased)

No existing result changes.

- `samebits/ops.h` and its integer half `samebits/ops_int.h`: header-only definitions of the plain
  operations for interpreters, compilers and anything else that has to agree on them, with
  `SB_OPS_REVISION` and a digest section, `ops`.

## 1.0.2 (2026-12-22)

No result changes.

- `SB_WII_ROOT` is on by default. On a Wii, the square root from the processor's estimate gave
  `sqrtf`'s bits for every float in [1, 4) and for 300,000 others.

## 1.0.1 (2026-12-22)

No result changes.

- `sb_sinf` and `sb_cosf` work out only the polynomial they need, which on the Wii takes about 30% less
  time in Dolphin.
- `SB_WII_ROOT`, off by default: the square root in `sb_asinf` and `sb_acosf` on the Wii from the
  processor's estimate, refined to `sqrtf`'s bits (`src/root.h`). The Wii test program compares it with
  `sqrtf` for every float in [1, 4). That passes in Dolphin and hasn't been run on a console, which is
  why it's off.

## 1.0.0 (2026-12-22)

The first release. The code comes from the geom library, version 2.1.0, where it was the `trig`,
`exp`, `fx` and `f64` modules. Every function returns the bits it did there.

- The names begin with `sb_` and `SB_` in place of `geom_` and `GEOM_`. The headers are
  `samebits/samebits.h` (the float functions, which were in `geom/trig.h` and `geom/exp.h`),
  `samebits/fx.h` and `samebits/f64.h`.
- `SB_F64_REVISION` is 2, the number the same results had in geom. `SB_F32_REVISION` and
  `SB_FX_REVISION` are 1. geom's `GEOM_F32_REVISION` covered these float functions together with
  geom's own.
