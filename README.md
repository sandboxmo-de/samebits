# samebits

Math functions in C99 that return the same bits on every platform. The C library's `sin`, `exp` and
`pow` differ in the last bit or two from one platform to the next, which breaks lockstep
networking, replays, and tests that compare output exactly. samebits has its own versions, with no
libm behind them, in three sets:

| Header | What's in it |
| --- | --- |
| `samebits/samebits.h` | single precision: `sb_sinf`, `sb_cosf`, `sb_sincosf`, `sb_tanf`, `sb_atanf`, `sb_atan2f`, `sb_asinf`, `sb_acosf`, `sb_exp2f`, and the library's version |
| `samebits/fx.h` | 16.16 fixed point, integer arithmetic only: `sb_fx_sin`, `sb_fx_cos`, `sb_fx_sincos`, `sb_fx_exp2` |
| `samebits/f64.h` | double precision: `sb_f64_sin`, `_cos`, `_sincos`, `_tan`, `_asin`, `_acos`, `_atan`, `_atan2`, `_exp`, `_exp2`, `_log`, `_log2`, `_pow` |

No header includes another. The library doesn't allocate, has no state, and needs nothing but the
C library's `sqrtf`, which IEEE 754 requires to be correctly rounded. It compiles as C99 and as
C++11.

## Building

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cd build && ctest --output-on-failure
```

In another project, `add_subdirectory(samebits)` and link `samebits::samebits`. The tests build by
default only when samebits is the top-level project (`SB_BUILD_TESTS`). `SB_FX` and `SB_F64`, both
on by default, say whether those two modules are built, and code that links the target sees them
as macros with the value 1.

### Compiler flags

The results are the same everywhere only when no multiply and add are fused into one rounding.

| Compiler | Flag |
| --- | --- |
| GCC, Clang, Emscripten, devkitPPC | `-ffp-contract=off` |
| clang-cl | `/clang:-ffp-contract=off` |
| MSVC | `/fp:precise` (the default), and never `/fp:contract` or `/fp:fast` |

The CMake target sets the right one as a PUBLIC compile option, so it applies to samebits and to
every target that links it. **If you compile the `.c` files into your own project without the CMake
target, add the flag yourself.** Without it, GCC fuses by default in its GNU modes, and Clang does
on ARM. Never build with `-ffast-math` or anything that implies it. The MSVC line hasn't been
tested; the Windows builds here use llvm-mingw's Clang.

The files in `src/f64` need only `include/` on the include path, so a project can compile
`f64_exp.c`, `f64_trig.c` and `f64_atan.c` directly. They turn contraction off themselves as well,
which `docs/f64.md` explains.

### Floating-point environment

The code assumes round-to-nearest and IEEE denormals (no flush to zero). libogc starts a Wii
program's main thread with FPSCR[NI] set, which flushes denormals. Clear it with
`__asm__ volatile("mtfsb0 29")` on each thread that uses samebits, as `test/wii/wii_main.c` does.
With NI left set, the trig digest no longer matches.

## Trigonometry

The C library's `sinf` and its relatives differ between platforms in the last bit. The ones
here are built from `+ - * /` and `sqrtf`, all of which IEEE 754 defines exactly. Each
function works in double inside and rounds to float once at the end. Doubles are IEEE binary64
on every target here, the Wii's Broadway included.

- sin, cos and tan reduce the argument to [-pi/4, pi/4]. Below 2^18 they use Cody and Waite's
  method with pi/2 split into three doubles. From 2^18 up they use Payne and Hanek's, done
  exactly in 64-bit integer arithmetic with a 96-bit window of 2/pi. The result is accurate
  for every finite float, 1e38 included.
- atan reduces to atan(i/8) plus a short series. asin and acos go through atan, with
  sqrt(1 - x^2) from `sqrtf` and one Newton step in double.
- The constants come from `scripts/gen_trig_constants.py`, which works pi out from Machin's
  formula in integer arithmetic.

Accuracy against the C library's double-precision functions on macOS arm64. The sweeps cover
4 million evenly spaced arguments in the main range, every 251st float bit pattern of both
signs, dense runs around 2^18, 1e9 and 1e30, and the floats nearest multiples of pi/2 up to
8.5e37 (`test/test_trig.c`; `build/test/sb_test_trig -v` prints this table):

| Function | Arguments | Max error | Not the correctly rounded float |
| --- | ---: | ---: | ---: |
| sin | 21,245,616 | 0.5000000 ulp | 1 |
| cos | 21,245,616 | 0.4999999 ulp | 0 |
| tan | 21,245,616 | 0.4999999 ulp | 0 |
| atan | 21,044,583 | 0.4999999 ulp | 0 |
| atan2 | 288,233,136 pairs | 0.5000000 ulp | 0 |
| asin | 21,044,583 | 0.5000000 ulp | 0 |
| acos | 21,044,583 | 0.5000000 ulp | 0 |

The one sin result that isn't the rounded reference is at x = -2.48638916, where the true value
sits within about 1e-7 ulp of halfway between two floats. The test fails if any function goes
over 0.52 ulp. Linux arm64 (glibc), Windows (UCRT) and Emscripten (musl) give the same table
against their own libm.

Special values follow C99 Annex F. Which NaN comes out of a NaN result isn't specified, since
hardware differs on a NaN's sign and payload.

## Exponential

`sb_exp2f` is built the same way: `+ - * /` in double and one rounding to float. It splits x
into the nearest integer k and a remainder r in [-1/2, 1/2], computes 2^r as 1 + r q(r) with a
degree-10 polynomial q, and multiplies by 2^k, which it puts together from the exponent bits.
q is a Chebyshev economization of the Taylor series of (2^r - 1) / r, fitted by
`scripts/gen_exp_constants.py` with ln 2 summed from its atanh series in exact rationals. The
fit's error is about 2e-17 of the result. Because r = 0 for integer x, every integer gives its
power of two exactly, and exp2f(0) is exactly 1. From x = 128 up the result is +infinity; below
-126 it goes through the denormals and reaches +0 at x = -150, where 2^-150 is a tie that rounds
to even.

Every float in [-150, 128] of both signs, against the C library's double `exp2`
(`test/test_exp.c`; `build/test/sb_test_exp -v` prints this, and the ctest run takes every 61st):

| Arguments | Count | Max error | Not the correctly rounded float |
| --- | ---: | ---: | ---: |
| [-150, 128] | 2,249,588,738 | 0.5000000 ulp | 0 |
| [-10, 10] | 2,185,232,386 | 0.5000000 ulp | 0 |

So on every float in that range it gives the correctly rounded result. macOS arm64, Linux
arm64 (glibc), Windows (UCRT) and Emscripten (musl) all give this table against their own libm.

## The fx module

`include/samebits/fx.h` (prefix `sb_fx_`) has sine, cosine and 2^x in 16.16 fixed point, for
builds with no floating point at all, such as an ARM7TDMI with no FPU. It uses only int32 and
int64 multiplies, adds and shifts, and 2,568 bytes of constant tables: no floats, no division
and no libm. Every result is the correctly rounded Q16 value, on every input.

It's built by default; `-DSB_FX=OFF` leaves it out. A program that doesn't call it doesn't link it,
since samebits is a static library.

| Function | Value | Input | Result |
| --- | --- | --- | --- |
| `sb_fx_sin(t)`, `sb_fx_cos(t)` | sin, cos of 2 pi t / 65536 | any int32; 65536 is a turn, only the low 16 bits matter | -65536..65536 |
| `sb_fx_sincos(t, &s, &c)` | both, the same values | as above | |
| `sb_fx_exp2(x)` | 2^(x / 65536) | any int32 | 0..INT32_MAX |

exp2 is correctly rounded for x in -1114111..983039 (`SB_FX_EXP2_MIN` to `SB_FX_EXP2_MAX`,
-17 + 2^-16 to 15 - 2^-16), where the result goes from 1 to 2,147,460,935. From x = 983040
(15.0) up the true value is at least 2^31 and the result saturates to INT32_MAX. At x = -1114112
(-17.0) the value is exactly half a unit, which rounds to even, to 0, and below that it's 0 too.
Integer exponents give their power of two exactly. sin(0) is 0, sin of a quarter turn is
exactly 65536, sin(-t) = -sin(t) and cos(t) = sin(t + 16384) for every t, and both repeat every
65536.

**How.** Sine folds the angle into the first quarter turn, x = 64 i + r with r in -32..31, and
uses sin(a + d) = sin a - sin a (1 - cos d) + cos a sin d with a = 2 pi i / 1024 from a
256-entry table and the two small terms of d = 2 pi r / 65536 from 33-entry tables. It adds that
up in Q62 in a uint64 and rounds once. 2^x splits x into its integer part k and 16 fraction bits,
takes 2^(fraction) as the product of three Q63 table entries (6, 5 and 5 bits of the fraction)
with two 64 x 64-bit high products built from 32 x 32-bit ones, and shifts by k with rounding.

| Table | Entries | Bytes |
| --- | --- | ---: |
| sin(2 pi i / 1024) in Q40, as 32 + 8 bits | 256 | 1,280 |
| sin d in Q40, 1 - cos d in Q48 | 2 x 33 | 264 |
| 2^(h / 64), 2^(m / 2048), 2^(l / 65536) in Q63 | 64 + 32 + 32 | 1,024 |

The sine table needs its 8 extra bits. With sin a in Q32 alone, four angles in a turn (3679
turns and its mirror images, where sin x * 65536 is within 6e-6 of a half) come out one unit off.
The low bytes cost 256 bytes and one byte load.

**Checks.** `scripts/gen_fx_tables.py` works out the references in integer arithmetic: pi from
Machin's formula, ln 2 from 2 atanh(1/3), sin and e^x from their Taylor series, all with 128
fraction bits and an error bound, and it stops if any rounding can't be decided from them. With
mpmath installed it compares every reference with mpmath at 200 bits. It writes the tables, then
runs a Python copy of `src/fx/fx.c`'s integer arithmetic, which gives the C code's bits, on all
65,536 angles for each of sine and cosine, every exp2 input from -18.0 up to 16.0 (2,228,224
of them), and 200,005 int32 values spread over the whole range, and fails if any result differs
from the correctly rounded one. None does: the max error is 0 units for all three functions. It
writes FNV-1a digests of the correctly rounded results to `test/fx/fx_expected.h`, and
`test/fx/test_fx.c` checks the C functions against them block by block, on every angle and every
exp2 input in [-18, 16), along with the properties above. As a second opinion the test also
rounds the host libm's double `sin`, `cos` and `exp2`; on macOS arm64 and on Linux arm64 (glibc)
that agrees on every input too.

**No floating point.** `src/fx/fx.c` built with `clang --target=armv4t-none-eabi
-mcpu=arm7tdmi -mfloat-abi=soft -ffreestanding` at -O0, -O2 and -Os has no floating-point or
coprocessor instructions and, in ARM mode, no calls at all; the 64-bit products are `umull` and
`umlal`, and the code is 640 bytes at -O2. In Thumb mode, which has no long multiply, it calls
the compiler's integer helpers `__aeabi_lmul`, `__aeabi_llsl` and `__aeabi_llsr`, and nothing
else.

## The f64 module

`include/samebits/f64.h` (prefix `sb_f64_`) has the elementary functions of a C library in double
precision, with the same bits on every platform: `sin`, `cos`, `sincos`, `tan`, `asin`, `acos`,
`atan`, `atan2`, `exp`, `exp2`, `log`, `log2` and `pow`. It's for code that computes in doubles and
has to agree across platforms, such as an evaluator for user-written expressions.

It's built by default; `-DSB_F64=OFF` leaves it out. It has 5.9 KB of tables and about 13.6 KB of
code on arm64, and a program that doesn't call it doesn't link it.

- Any double is a valid argument: subnormals, infinities, NaNs, and angles up to the largest
  double, reduced with as many bits of pi as they need. Special values follow C99 Annex F, signed
  zeros included. errno isn't touched, and the exception flags mean nothing.
- **NaNs.** Every NaN returned is `SB_F64_NAN_BITS`, 0x7FF8000000000000, whatever NaN came in.
  Processors choose the sign and payload of a NaN differently, so passing one through would break
  the promise of equal bits.
- **Exact results.** Whenever the exact result is a double, that's what's returned: `pow(x, y)` for
  any such x and y (`pow(3, 33)`, `pow(2.25, 1.5)`, `pow(x, 1)`), `exp2(n)` down to 2^-1074,
  `log2` of every power of two, `exp(0)`, `log(1)`, `cos(0)`, `acos(1)`.
- Subnormal results are rounded once.

| Function | Max error found, ulp | Before the last rounding | Not correctly rounded |
| --- | ---: | ---: | ---: |
| sin | 0.670 | 0.172 | 0.36% |
| cos | 0.670 | 0.171 | 0.25% |
| tan | 0.672 | 0.174 | 0.44% |
| asin | 0.731 | 0.235 | 1.63% |
| acos | 0.686 | 0.200 | 0.72% |
| atan | 0.647 | 0.148 | 0.42% |
| atan2 | 0.665 | 0.148 | 0.30% |
| exp | 0.517 | 0.017 | 0.18% |
| exp2 | 0.500 | 0.019 | 0 |
| log | 0.504 | 0.004 | 0.06% |
| log2 | 0.503 | 0.003 | 0.05% |
| pow | 0.557 | 0.062 | 0.18% |

These are the largest from 40 million inputs a function (160 million for asin and pow) against MPFR
and 3 million against mpmath, picked in each function's hard regions as well as over its whole
domain; the last column is from the 3 million. "Before the last rounding" is the error of the
two-part sum each function ends with, from the MPFR run; 0.5 plus that is about as large as an
error can get. These are measurements, not proofs, except for exp2.

**exp2 is correctly rounded**: it returns the double nearest to 2^x, for every x. Its first step is
good to a proved 0.0202 ulp, which decides all but about 4% of arguments. The rest go to a second
step in 128-bit integers, proved to be good to 2^-121 of the result's leading bit. By Lefèvre and
Muller's exhaustive search, 2^-113 is enough for every double. `docs/f64.md` has that argument, the
methods of all the functions, the error analysis and the search.

**How.** Tables of 128 entries or fewer and short polynomials, with double-double arithmetic where
53 bits aren't enough: Cody and Waite's and Payne and Hanek's argument reductions, and Tang-style
table methods for the exponentials and logarithms. pow carries ln x to about 67 bits. There's no
fused multiply-add, and `sqrtf` is the only library call.

**Speed.** `build/test/sb_bench_f64`, on an M1 Pro, in ns: over an array, and with each argument waiting
for the last result. libm is macOS's. exp2's figures are averages: 4.5 ns (22 chained) when the
first step decides, and 34 (59 chained) when it doesn't.

| Function | Arguments | samebits | libm | samebits, chained | libm, chained |
| --- | --- | ---: | ---: | ---: | ---: |
| sin | -0.7 to 0.7 | 7.7 | 1.8 | 31 | 16 |
| sin | -100 to 100 | 12.3 | 4.7 | 43 | 25 |
| sin | 1e7 to 1e9 | 29.2 | 8.3 | 71 | 31 |
| cos | -100 to 100 | 10.6 | 4.7 | 42 | 26 |
| sincos | -100 to 100 | 16.8 | 9.5 | 48 | 28 |
| tan | -100 to 100 | 20.6 | 4.6 | 65 | 27 |
| asin | -1 to 1 | 9.1 | 5.8 | 32 | 28 |
| acos | -1 to 1 | 10.4 | 6.3 | 31 | 26 |
| atan | -5 to 5 | 5.5 | 5.8 | 33 | 26 |
| atan2 | -5 to 5 | 12.1 | 16.9 | 38 | 33 |
| exp | -20 to 20 | 4.1 | 3.5 | 23 | 19 |
| exp2 | -20 to 20 | 7.1 | 2.2 | 25 | 16 |
| log | 0.01 to 100 | 4.9 | 2.7 | 25 | 17 |
| log2 | 0.01 to 100 | 8.1 | 2.7 | 36 | 17 |
| pow | 0.01 to 20 | 20.2 | 9.3 | 54 | 34 |

**Checks.** `sb_test_f64` compares 24,000 results with bits worked out by `scripts/gen_f64_vectors.py`
from mpmath, the largest errors found among them, then the special values, the exact cases and the
symmetries. The digest test has a section for the module.

## The operations

`samebits/ops.h` defines what an interpreter's or compiler's arithmetic gives, one inline function an
operation, so that an interpreter, a code generator's fallbacks and constant folding share them. A plain
float add is the processor's add and compiles to that instruction. The rest settle what C or the hardware
leaves open: integer overflow, long shifts, the lowest value divided by -1, out-of-range conversions,
remainders, rounding, and min and max with NaNs. The headers list every rule.

- `samebits/ops_int.h` is the integer half. It has no floating point and includes nothing else.
- Both are only headers. `ops.h` calls `sqrt` and `fabs`; the rest of `floor`, `fmod` and so on is its own.
- Integer division by zero is the caller's to catch.
- `sb_ops_environment_ok()` tells whether a thread rounds to nearest and keeps denormals, and whether the
  build fuses a multiply and an add.

## Revisions

Programs that have to agree on every result, such as peers in a networked game, can compare these
when they connect, and a replay can record them:

| Number | Now | Header | Covers | Digests |
| --- | ---: | --- | --- | --- |
| `SB_F32_REVISION` | 1 | `samebits/samebits.h` | the float functions | `test/revisions.h` |
| `SB_FX_REVISION` | 1 | `samebits/fx.h` | the fx module | `test/revisions.h` |
| `SB_F64_REVISION` | 2 | `samebits/f64.h` | the f64 module | `test/f64/f64_revisions.h` |
| `SB_OPS_REVISION` | 1 | `samebits/ops_int.h` | the operations | `test/revisions.h` |

Each goes up by one when any of its functions gives a different result for any input, even when
the change is a fix, and stays put otherwise, new functions included. The digest test fails when
results change and the number doesn't. The digests are samples (fx's sine and cosine apart, where
every angle is covered), so anyone changing the arithmetic raises the number unless they can show
that no result moves. The sign and payload of a NaN from the float functions aren't covered, since
the hardware picks them.

## Tests

`test/determinism.c` runs every function over a large fixed set of inputs and hashes the bit
patterns of the results with FNV-1a, in five sections. Inputs come from integer arithmetic only.

| Section | Inputs | Digest |
| --- | --- | --- |
| trig | 2^20 bit patterns spread over all floats, 2^19 evenly spaced arguments | `8b338f1869fd6134` |
| exp2 | 2^20 bit patterns, every 1/4096 in [-152, 130), every 1/65536 in [-10, 10) | `b9948aed26483238` |
| ops | all pairs of 48 awkward values, 2^18 other pairs | `93d21d57a9be5b88` |
| fx | every angle in a turn, every exp2 input in [-18, 16), 2^16 other int32 values | `8a72371365641b2e` |
| f64 | all pairs of 24 special values, about 460,000 others | `999ef51538d5f74d` |

| Platform | Compiler | How it ran | Result |
| --- | --- | --- | --- |
| macOS arm64 | Apple Clang 21 | ctest, debug and release, and with the address and undefined-behavior sanitizers | all match |
| macOS x86_64 | Apple Clang 21 | ctest under Rosetta | all match |
| Windows x64 | llvm-mingw Clang | ctest, every program under CrossOver | all match |
| WebAssembly | Emscripten 6.0.13 | ctest under node | all match |
| Linux arm64 | GCC 14.2 | ctest in a container: release, `-O0`, `-O3` with LTO, native, and without `SB_FX` or `SB_F64` | all match |
| Wii | devkitPPC | the digest program in headless Dolphin | all match |

`sb_test_ops` also compares `floor`, `ceil`, `trunc`, `round` and `fmod` with the C library's on
1.2 million pairs.

The Wii row is headless Dolphin, and a run on a real Wii would settle what Dolphin can't.

Scripts for the platforms that need one:

- `scripts/run_linux_docker.sh IMAGE`: Linux, in a docker image that has gcc, cmake and ninja.
- `scripts/run_wii.sh`: builds the digest test as a DOL with devkitPro's Wii toolchain, and runs it
  in headless Dolphin when `WII_RUN` names a runner script.
- Windows: configure with an llvm-mingw toolchain file and run the test programs under Wine or
  CrossOver.
- Emscripten: `emcmake cmake -S . -B build-wasm`, then `ctest` in that folder.

## Versions

`samebits/samebits.h` defines `SB_VERSION_MAJOR`, `SB_VERSION_MINOR`, `SB_VERSION_PATCH`, the string
`SB_VERSION` and `SB_VERSION_NUMBER` (major << 16 | minor << 8 | patch), and `sb_version()` returns
the number the library was built with. CHANGELOG.md lists the releases.

New functions arrive in a minor release. Any change to what an existing function returns means a
major release, even when the change is a fix, because it breaks replays recorded against the old
results. Removing a function is a major release too. A change that leaves every result alone, such
as making something faster, is a patch release.

## License

MIT; see LICENSE. docs/provenance.md says what each part was written from.
