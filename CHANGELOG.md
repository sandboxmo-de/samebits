# Changelog

samebits follows semantic versioning. A new function raises the minor number. Any change to what an
existing function returns raises the major number, since code that replays recorded inputs depends
on those bits, and so does removing a function. A fix that changes no result raises the patch
number.

## 1.0.0 (2026-12-22)

The first release. The code comes from the geom library, version 2.1.0, where it was the `trig`,
`exp`, `fx` and `f64` modules. Every function returns the bits it did there.

- The names begin with `sb_` and `SB_` in place of `geom_` and `GEOM_`. The headers are
  `samebits/samebits.h` (the float functions, which were in `geom/trig.h` and `geom/exp.h`),
  `samebits/fx.h` and `samebits/f64.h`.
- `SB_F64_REVISION` is 2, the number the same results had in geom. `SB_F32_REVISION` and
  `SB_FX_REVISION` are 1. geom's `GEOM_F32_REVISION` covered these float functions together with
  geom's own.
