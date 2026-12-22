#!/usr/bin/env python3
"""Checks the f64 module against mpmath, and writes the expected bits ctest compares with.

    python3 scripts/gen_f64_vectors.py [--count N] [--found FILE ...]   check, then write
    python3 scripts/gen_f64_vectors.py --check                          recheck the written file

It compiles src/f64 into a shared library with the host's compiler (CC, default cc) and calls it.
Every reference value comes from mpmath: computed with 160 bits (more next to a cancellation),
rounded to a double here in integers, to nearest with ties to even, subnormals included. If the
160-bit value is too close to a halfway point to decide, it's computed again with 1200 bits; what's
still a tie then is an exact one.

The run has two parts. The first takes --count inputs for each function (3 million by default),
random ones over all doubles and over the function's ordinary range and targeted ones in its hard
regions, plus, for sin, cos and tan, the double nearest a multiple of pi/2 for every exponent,
found with continued fractions, and for exp2 200,000 arguments with results close to halfway
between two doubles. It fails if a result is off by 0.75 ulp or more, if one of exp2's isn't
correctly rounded, or if one that's exactly a double isn't exact, and it prints the largest error
of each function.

The second writes test/f64/f64_expected.h: about 2,000 inputs a function, namely the ones with the
largest errors from the first part and from the --found files (output of scripts/f64_search.c),
the exact cases, and an even spread. Each has the correctly rounded result, and by how many ulps
the module's differs from it, so the test knows the exact bits to expect. --check recomputes all of it.

mpmath (tested with 1.3) is all it needs besides the standard library.
"""
import argparse
import ctypes
import heapq
import math
import multiprocessing
import os
import random
import struct
import subprocess
import sys
import tempfile
from fractions import Fraction

import mpmath
from mpmath import libmp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECTED = os.path.join(HERE, "test", "f64", "f64_expected.h")
ONE_ARG = ["sin", "cos", "tan", "asin", "acos", "atan", "exp", "exp2", "log", "log2"]
FUNCS = ONE_ARG + ["atan2", "pow"]
INF = float("inf")
LIMIT = 0.75
PER_FUNC = 2000


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def from_bits(u):
    return struct.unpack("<d", struct.pack("<Q", u))[0]


def order(x):
    """doubles as integers in order, so a difference is a count of ulps"""
    u = bits(x)
    return u if u < 1 << 63 else (1 << 63) - u


# ---- references ----

def mp_value(f, x, y, prec):
    """The function at doubles x and y as a raw mpmath float (sign, man, exp, bc)."""
    a = libmp.from_float(x)
    rnd = libmp.round_nearest
    if f == "sin":
        return libmp.mpf_sin(a, prec, rnd)
    if f == "cos":
        return libmp.mpf_cos(a, prec, rnd)
    if f == "tan":
        return libmp.mpf_tan(a, prec, rnd)
    if f == "asin":
        return libmp.mpf_asin(a, prec, rnd)
    if f == "acos":
        return libmp.mpf_acos(a, prec, rnd)
    if f == "atan":
        return libmp.mpf_atan(a, prec, rnd)
    if f == "exp":
        return libmp.mpf_exp(a, prec, rnd)
    if f == "exp2":
        if x == int(x):
            return libmp.mpf_shift(libmp.fone, int(x))
        t = libmp.mpf_mul(a, libmp.mpf_ln2(prec + 40))
        return libmp.mpf_exp(t, prec, rnd)
    if f == "log":
        return libmp.mpf_log(a, prec, rnd)
    if f == "log2":
        m, e = math.frexp(x)
        if m == 0.5:
            return libmp.from_int(e - 1)
        return libmp.mpf_div(libmp.mpf_log(a, prec + 20, rnd), libmp.mpf_ln2(prec + 20), prec, rnd)
    if f == "atan2":
        return libmp.mpf_atan2(a, libmp.from_float(y), prec, rnd)
    # pow
    ax = abs(x)
    if y == int(y) and abs(y) <= 1100 or (2 * y == int(2 * y) and abs(y) < 60):
        # maybe exact: work it out in rationals when it can be
        v = exact_pow(ax, y)
        if v is not None:
            m = v.numerator
            s = v.denominator.bit_length() - 1
            assert v.denominator == 1 << s
            r = libmp.from_man_exp(m, -s)
            return libmp.mpf_neg(r) if x < 0 and int(y) % 2 else r
    la = libmp.mpf_log(libmp.from_float(ax), prec + 80, rnd)
    r = libmp.mpf_exp(libmp.mpf_mul(la, libmp.from_float(y)), prec, rnd)
    return libmp.mpf_neg(r) if x < 0 and y % 2 == 1 else r


def exact_pow(ax, y):
    """ax^y as a Fraction when it's a dyadic number of at most 2200 bits, else None"""
    v = Fraction(ax)
    if y != int(y):
        n, d = math.isqrt(v.numerator), math.isqrt(v.denominator)
        if n * n != v.numerator or d * d != v.denominator:
            return None
        v, y = Fraction(n, d), 2 * y
    y = int(y)
    if y < 0:
        if v.numerator & (v.numerator - 1):
            return None
        v, y = 1 / v, -y
    if (v.numerator.bit_length() + v.denominator.bit_length()) * y > 2200:
        return None
    return v ** y


def round_mpf(v, prec):
    """(correctly rounded double, exponent of its ulp, True if the value is known to be exact,
    False if prec wasn't enough). prec None means v is taken as exact."""
    sign, man, exp, bc = v
    man = int(man)
    if not man:
        return 0.0, -1074, True
    ulp = max(exp + bc - 53, -1074)
    shift = ulp - exp
    if shift <= 0:
        n, exact = man << -shift, True
    else:
        n, rest = man >> shift, man & ((1 << shift) - 1)
        half = 1 << (shift - 1)
        exact = rest == 0
        if prec is not None and rest and abs(rest - half) <= 1 << max(0, bc - prec + 3):
            return None
        if rest > half or (rest == half and n & 1):
            n += 1
    if n.bit_length() + ulp > 1024:
        r = INF
    else:
        r = math.ldexp(n, ulp)
    return (-r if sign else r), ulp, exact


def reference(f, x, y):
    """(correctly rounded double, error function)"""
    v = mp_value(f, x, y, 160)
    r = round_mpf(v, 160)
    if r is None:
        v = mp_value(f, x, y, 1200)
        r = round_mpf(v, None)
    return r[0], r[1], v


def ulp_error(got, ulp, v):
    """|got - v| in units of 2^ulp, for a finite got"""
    d = libmp.mpf_sub(libmp.from_float(got), v, 80, libmp.round_nearest)
    return abs(libmp.to_float(libmp.mpf_shift(d, -ulp)))


# ---- the module, through ctypes ----

GLUE = """
#include "samebits/f64.h"
#define ONE(name) void many_##name(const double* x, const double* y, double* r, long n) \\
  { (void)y; for (long i = 0; i < n; i++) r[i] = sb_f64_##name(x[i]); }
#define TWO(name) void many_##name(const double* x, const double* y, double* r, long n) \\
  { for (long i = 0; i < n; i++) r[i] = sb_f64_##name(x[i], y[i]); }
ONE(sin) ONE(cos) ONE(tan) ONE(asin) ONE(acos) ONE(atan) ONE(exp) ONE(exp2) ONE(log) ONE(log2)
TWO(atan2) TWO(pow)
"""


def build(folder):
    src = os.path.join(folder, "glue.c")
    lib = os.path.join(folder, "glue.so")
    with open(src, "w") as fh:
        fh.write(GLUE)
    subprocess.check_call([os.environ.get("CC", "cc"), "-std=c99", "-O2", "-ffp-contract=off", "-shared", "-fPIC",
                           "-I" + os.path.join(HERE, "include"), src]
                          + [os.path.join(HERE, "src", "f64", "f64_%s.c" % n) for n in ("trig", "atan", "exp")]
                          + ["-lm", "-o", lib])
    return lib


def call(lib, f, xs, ys):
    n = len(xs)
    arr = ctypes.c_double * n
    out = arr()
    fn = getattr(lib, "many_" + f)
    fn.argtypes = [ctypes.c_void_p] * 3 + [ctypes.c_long]
    fn(arr(*xs), arr(*ys), out, n)
    return list(out)


# ---- inputs ----

def near_quadrants():
    """For each exponent, the doubles nearest a multiple of pi/2 relative to their size, from the
    continued fraction of 2^e / (pi/2): m 2^e is close to k pi/2 when k / m is a convergent."""
    mp = mpmath.mp.clone()
    mp.prec = 2600
    half_pi = mp.pi / 2
    out = []
    for e in range(-52, 972):
        v = mp.mpf(2) ** e / half_pi
        p0, q0, p1, q1 = 0, 1, 1, 0
        while True:
            a = int(mp.floor(v))
            p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
            if q1 >= 1 << 53:
                break
            v = 1 / (v - a)
        if q0 and p0:
            out.append((math.ldexp(q0, e), 0.0))
    return out


def between(r, a, b):
    return a + (b - a) * r.random()


def expo(r, lo, hi):
    return math.ldexp(1.0 + r.random(), r.randint(lo, hi))


def any_double(r):
    while True:
        x = from_bits(r.getrandbits(64))
        if x - x == 0.0:
            return x


def pick(r, f):
    k = r.randrange(8)
    s = r.choice((1.0, -1.0))
    if f in ("sin", "cos", "tan"):
        if k == 0:
            return any_double(r), 0.0
        if k == 1:
            return s * expo(r, 20, 1023), 0.0
        if k == 2:
            return s * expo(r, -30, 0), 0.0
        if k == 3:  # next to a multiple of pi/2
            x = r.randrange(1, 1 << r.randint(1, 40)) * (math.pi / 2)
            return s * from_bits(bits(x) + r.randint(-2, 2)), 0.0
        if k == 4:
            return s * between(r, 0, 1048576.0), 0.0
        return s * between(r, 0, 0.8 if k < 7 else 100.0), 0.0
    if f in ("asin", "acos"):
        if k == 0:
            return s * expo(r, -40, -1), 0.0
        if k == 1:
            return s * (1.0 - expo(r, -53, -2)), 0.0
        if k == 2:
            return s * (0.5 + expo(r, -54, -4)), 0.0
        return s * r.random(), 0.0
    if f == "atan":
        if k == 0:
            return any_double(r), 0.0
        if k == 1:
            return s * expo(r, -30, 62), 0.0
        return s * between(r, 0, (0.15, 1.0, 1.0, 1.0, 5.0, 20.0)[k - 2]), 0.0
    if f == "atan2":
        if k == 0:
            return any_double(r), any_double(r)
        d = expo(r, *((-1074, -890), (980, 1023), (-20, 20))[min(k - 1, 2)])
        t = expo(r, -28, 3) if k < 5 else between(r, 0, 2)
        y = s * t * d
        return (y if y - y == 0.0 else 1.0), r.choice((1.0, 1.0, -1.0)) * d
    if f in ("exp", "exp2"):
        lo, hi = (-745.14, 709.79) if f == "exp" else (-1075.0, 1024.0)
        if k == 0:
            return s * expo(r, -60, 9), 0.0
        if k == 1:
            return between(r, lo, lo * 0.948), 0.0  # subnormal results
        if k == 2:
            return between(r, hi * 0.99, hi), 0.0
        if k == 3:
            return between(r, -1, 1), 0.0
        return between(r, lo, hi), 0.0
    if k == 0:
        x = abs(any_double(r)) or 1.5
    elif k == 1:
        x = 1.0 + s * expo(r, -52, -5)
    elif k == 2:
        x = between(r, 0.98, 1.02)
    elif k == 3:
        x = from_bits(r.getrandbits(r.randint(2, 52)) or 3)
    elif k == 4:
        x = expo(r, -3, 3)
    else:
        x = between(r, 0.5, 2.0)
    if f != "pow":
        return x, 0.0
    k = r.randrange(8)
    if k == 0:
        return between(r, 0.001, 20), between(r, -10, 10)
    if k == 1:
        return s * r.randrange(1, 2000), float(r.randint(-20, 40))
    if k == 2:
        return math.ldexp(r.randrange(1, 64), r.randint(-8, 8)) ** 2, r.randint(-9, 19) * 0.5
    if x == 1.0:
        x = 1.5
    target = (lambda: between(r, -745.2, -700), lambda: between(r, 690, 709.8), lambda: s * expo(r, -55, 0),
              lambda: between(r, -745, 709.8), lambda: between(r, -20, 20))[k - 3]()
    return x, target / math.log(x)


# exp2 is correctly rounded, and these are close to halfway between two doubles: the arguments
# Lefevre and Muller's Table 6 lists as the worst of all, and some that a result good to only
# 0.02 ulp gets wrong
EXP2_HARD = [float.fromhex(v) for v in """
-0x1.2863abaeaf7b2p-15 -0x1.416f6c6445acfp-20 -0x1.055601c8ab3f1p-32 -0x1.185b8db6d581dp-33
0x1.bfbbde44edfc5p-25 0x1.e4596526bf94dp-10
0x1.d555555555555p-1 0x1.2aaaaaaaaaaabp-7 -0x1.02aaaaaaaaaabp-3 -0x1.36eeb5a8p+0
0x1.e7d5555555555p+2 0x1.a7d5555555555p+2 0x1.67d5555555555p+2 0x1.27d5555555555p+2
-0x1.182aaaaaaaaabp+2 -0x1.582aaaaaaaaabp+2 -0x1.982aaaaaaaaabp+2 -0x1.d82aaaaaaaaabp+2
-0x1.60aaab5bp+4 -0x1.08aaab2fp+5 -0x1.1aaaab38p+5 -0x1.b555563p+5 -0x1.dcaaab99p+5
-0x1.18aaab37p+6 -0x1.1caaab39p+6 -0x1.1e2aab39cp+6 -0x1.02cccd0d8p+5 -0x1.07333375p+5
-0x1.f9999a18p+5 -0x1.51cccd214p+6 -0x1.3888888888889p+2 -0x1.7888888888889p+2
-0x1.b888888888889p+2 -0x1.f888888888889p+2 -0x1.1c44444444444p+3 -0x1.3c44444444444p+3
-0x1.5c44444444444p+3 -0x1.7c44444444444p+3 -0x1.9c44444444444p+3 -0x1.bc44444444444p+3
-0x1.dc44444444444p+3 -0x1.fc44444444444p+3 -0x1.0e22222222222p+4
""".split()]


def exp2_halfways(r, count):
    """Arguments whose 2^x is close to halfway between two doubles: log2 of a random halfway point
    of any size, rounded to a double. A third have subnormal results."""
    mp = mpmath.mp.clone()
    mp.prec = 200
    out = []
    while len(out) < count:
        i = r.getrandbits(r.randint(1, 51)) + mp.mpf(0.5)
        k = r.randrange(3)
        if k == 0:
            x = float(mp.log(i, 2) - 1074)
        elif k == 1:
            x = float(mp.log(1 + i * mp.mpf(2) ** -52, 2)) + r.choice((0, 0, r.randint(-1021, 1022)))
        else:
            x = float(mp.log(1 - i * mp.mpf(2) ** -53, 2))
        if x != int(x):
            out.append((x, 0.0))
    return out


EXACT = {
    "exp": [(0.0, 0.0), (-0.0, 0.0)],
    "exp2": [(float(n), 0.0) for n in list(range(-1075, -1060)) + list(range(-1024, -1018)) + list(range(-12, 13)) + [1022, 1023]],
    "log": [(1.0, 0.0)],
    "log2": [(math.ldexp(1.0, n), 0.0) for n in list(range(-1074, -1060)) + list(range(-1024, -1018)) + list(range(-12, 13)) + [1022, 1023]],
    "pow": [(float(b), float(n)) for b in (3, 5, 7, 10, 12, -3, -7) for n in range(1, 54) if abs(b) ** n < 1 << 53]
           + [(2.0, float(n)) for n in range(-1076, -1066)] + [(2.0, 1023.0), (0.5, 1074.0), (0.5, 1075.0), (4.0, -537.0)]
           + [(2.25, 1.5), (1e300, 1.0), (1e-300, 1.0), (5e-324, 1.0), (5e-324, 0.5), (0.0625, -0.75), (6.25, 2.5), (-1.5, 3.0)],
    "cos": [(0.0, 0.0)],
    "acos": [(1.0, 0.0), (-1.0, 0.0), (0.0, 0.0)],
    "asin": [(1.0, 0.0), (-1.0, 0.0)],
}


# ---- the run ----

def usable(f, x, y):
    return x - x == 0.0 and y - y == 0.0 and x != 0.0 or (x, y) in EXACT.get(f, ())


def check_block(job):
    """Checks one block; returns (function, checked, not correctly rounded, worst list)."""
    lib_path, f, inputs, seed, count, keep = job
    r = random.Random(seed)
    lib = ctypes.CDLL(lib_path)
    if inputs is None:
        inputs = [pick(r, f) for _ in range(count)]
    inputs = [p for p in inputs if usable(f, *p)]
    if not inputs:
        return f, 0, 0, []
    got = call(lib, f, [p[0] for p in inputs], [p[1] for p in inputs])
    worst, off = [], 0
    for (x, y), g in zip(inputs, got):
        ref, ulp, v = reference(f, x, y)
        if g == ref and g - g != 0.0:
            continue
        if g - g != 0.0 or ref - ref != 0.0:
            err = ulp_error(math.copysign(math.nextafter(INF, 0.0), v[0] and -1.0 or 1.0), ulp, v) if g != g else 1.0
            if g != g or abs(order(g) - order(ref)) > 1:
                raise RuntimeError("%s(%r, %r) gave %r, not %r" % (f, x, y, g, ref))
        else:
            err = ulp_error(g, ulp, v)
        off += g != ref
        if f == "exp2" and g != ref:
            raise RuntimeError("exp2(%r) isn't correctly rounded" % x)
        if err >= LIMIT:
            raise RuntimeError("%s(%r, %r) is off by %.4f ulp" % (f, x, y, err))
        # a result that's exactly a double has to come out exact
        if g != ref and ulp_error(ref, ulp, v) == 0.0:
            raise RuntimeError("%s(%r, %r) should be exactly %r" % (f, x, y, ref))
        item = (err, x, y)
        if len(worst) < keep:
            heapq.heappush(worst, item)
        elif item > worst[0]:
            heapq.heapreplace(worst, item)
    return f, len(inputs), off, worst


def read_expected():
    out = {}
    name = None
    with open(EXPECTED) as fh:
        for line in fh:
            if line.startswith("static const F64Case"):
                name = line.split("f64_cases_")[1].split("[")[0]
                out[name] = []
            elif line.startswith("{0x"):
                a = line.strip("{},\n").split(",")
                u = [int(v[:-3], 16) for v in a[:-1]]
                out[name].append((u[0], u[1] if len(u) == 3 else 0, u[-1], int(a[-1])))
    return out


def case_rows(lib, f, inputs):
    got = call(lib, f, [p[0] for p in inputs], [p[1] for p in inputs])
    rows = []
    for (x, y), g in zip(inputs, got):
        ref, _, _ = reference(f, x, y)
        rows.append((bits(x), bits(y), bits(ref), order(g) - order(ref)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--count", type=int, default=3000000)
    ap.add_argument("--found", nargs="*", default=[])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        path = build(folder)
        lib = ctypes.CDLL(path)
        if args.check:
            bad = 0
            for f, cases in read_expected().items():
                rows = case_rows(lib, f, [(from_bits(c[0]), from_bits(c[1])) for c in cases])
                n = sum(a != b for a, b in zip(rows, cases))
                print("%-5s %d cases, %d different" % (f, len(cases), n))
                bad += n
            return 1 if bad else 0

        found = {f: [] for f in FUNCS}
        for name in args.found:
            with open(name) as fh:
                for line in fh:
                    a = line.split()
                    if a and a[0] == "v":
                        found[a[1]].append((from_bits(int(a[2], 16)), from_bits(int(a[3], 16))))
        near = near_quadrants()
        halfways = exp2_halfways(random.Random("halfway"), 200000)
        jobs = []
        block = 20000
        for f in FUNCS:
            fixed = EXACT.get(f, []) + found[f]
            if f in ("sin", "cos", "tan"):
                fixed = fixed + near
            if f == "exp2":
                fixed = fixed + [(x, 0.0) for x in EXP2_HARD] + halfways
            jobs.append((path, f, fixed, 0, 0, 1600))
            for i in range(max(1, args.count // block)):
                jobs.append((path, f, None, "%s %d" % (f, i), min(block, args.count), 400))
        total = {f: [0, 0, []] for f in FUNCS}
        with multiprocessing.Pool() as pool:
            for f, n, off, worst in pool.imap_unordered(check_block, jobs):
                t = total[f]
                t[0] += n
                t[1] += off
                t[2] = heapq.nlargest(1600, t[2] + worst)
        lines = ["/* Generated by scripts/gen_f64_vectors.py; don't edit.",
                 " *",
                 " * For each function: the arguments, the correctly rounded result, all as bits, and how many",
                 " * ulps the module's result is above it (0, 1 or -1). For atan2 the first argument is y. */",
                 "typedef struct F64Case1 {", "  uint64_t x, want;", "  int off;", "} F64Case1;",
                 "typedef struct F64Case2 {", "  uint64_t x, y, want;", "  int off;", "} F64Case2;"]
        for f in FUNCS:
            n, off, worst = total[f]
            print("%-5s %9d inputs, %7d (%.2f%%) not correctly rounded, max error %.4f ulp at %s" % (
                f, n, off, 100.0 * off / n, worst[0][0], ", ".join(v.hex() for v in worst[0][1:(3 if f in ("atan2", "pow") else 2)])))
            r = random.Random("spread " + f)
            chosen = list(EXACT.get(f, []))
            if f in ("sin", "cos", "tan"):
                chosen += near[::16]
            if f == "exp2":
                # the hard ones, and half of the rest with subnormal results, which the list of
                # the worst wouldn't have many of
                chosen += [(x, 0.0) for x in EXP2_HARD]
                chosen += [c for c in halfways if c[0] < -1022.0][:600] + halfways[:300]
            chosen += [(x, y) for _, x, y in worst]
            seen, unique = set(), []
            for c in chosen:
                key = (bits(c[0]), bits(c[1]))
                if key not in seen and len(unique) < PER_FUNC - 250:
                    seen.add(key)
                    unique.append(c)
            while len(unique) < PER_FUNC:
                c = pick(r, f)
                if usable(f, *c):
                    unique.append(c)
            rows = case_rows(lib, f, unique)
            assert all(abs(row[3]) <= 1 for row in rows)
            if f in ONE_ARG:
                lines.append("static const F64Case1 f64_cases_%s[%d] = {" % (f, len(rows)))
                lines += ["{0x%Xull,0x%Xull,%d}," % (row[0], row[2], row[3]) for row in rows]
            else:
                lines.append("static const F64Case2 f64_cases_%s[%d] = {" % (f, len(rows)))
                lines += ["{0x%Xull,0x%Xull,0x%Xull,%d}," % row for row in rows]
            lines.append("};")
        with open(EXPECTED, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        print("wrote %s" % os.path.relpath(EXPECTED, HERE))
    return 0


if __name__ == "__main__":
    sys.exit(main())
