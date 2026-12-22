#!/usr/bin/env python3
"""Writes the constants and tables of the f64 module: src/f64/f64_trig_tables.h,
src/f64/f64_atan_tables.h and src/f64/f64_exp_tables.h.

    python3 -I scripts/gen_f64_tables.py            writes the three files
    python3 -I scripts/gen_f64_tables.py --check    compares them with what it would write

Everything is worked out here in exact rationals and 1400-bit fixed point, with nothing but
Python's standard library: pi from Machin's formula, ln 2 from 2 atanh(1/3), and the functions
from their Taylor series. Polynomials are Chebyshev economizations (Lanczos, 1938) of Taylor
series: the series is rewritten in Chebyshev polynomials over the interval it's used on, and the
high ones are dropped, which is close to the minimax polynomial of that degree. For each one the
script prints the error of the fit, with the coefficients as rounded, relative to the function.

It also checks the facts src/f64 relies on: which products and sums are exact, how large the
reduced arguments get, and that the first term of each two-term sum is the larger one.
"""
import os
import sys
from fractions import Fraction as Fr
from math import comb

BITS = 1400
ONE = 1 << BITS
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# ---- constants and functions, as Fractions good to about 1390 bits ----

def atan_inv(n):
    """atan(1/n) in fixed point, by its Taylor series."""
    total, term, k = 0, ONE // n, 0
    while term:
        total += term // (2 * k + 1) if k % 2 == 0 else -(term // (2 * k + 1))
        term //= n * n
        k += 1
    return total


def trim(v):
    """v cut to a multiple of 2^-1400, to keep the fractions short."""
    return Fr(v.numerator * ONE // v.denominator, ONE)


PI = Fr(4 * (4 * atan_inv(5) - atan_inv(239)), ONE)


def atanh_series(z):
    total, term, k = Fr(0), z, 0
    while abs(term) > Fr(1, ONE):
        total += term / (2 * k + 1)
        term = trim(term * z * z)
        k += 1
    return trim(total)


LN2 = 2 * atanh_series(Fr(1, 3))


def ln(v):
    """ln v for v near 1, from 2 atanh((v - 1) / (v + 1))"""
    return 2 * atanh_series(trim((v - 1) / (v + 1))) if v != 1 else Fr(0)


def exp(v):
    total, term, n = Fr(1), Fr(1), 1
    while abs(term) > Fr(1, ONE):
        term = trim(term * v / n)
        total += term
        n += 1
    return total


def sin_cos(v):
    s, c, term, n = Fr(0), Fr(0), Fr(1), 0
    while abs(term) > Fr(1, ONE):
        if n % 2 == 0:
            c += term if n % 4 == 0 else -term
        else:
            s += term if n % 4 == 1 else -term
        n += 1
        term = trim(term * v / n)
    return s, c


def atan(v):
    """atan v for 0 <= v <= 1. Euler's series, which converges at v = 1 too."""
    if v == 0:
        return Fr(0)
    y = v * v / (1 + v * v)
    term = trim(v / (1 + v * v))
    total, n = Fr(0), 0
    while term > Fr(1, ONE):
        total += term
        n += 1
        term = trim(term * y * 2 * n / (2 * n + 1))
    return total


# ---- rounding ----

def round_bits(v, p):
    """v rounded to p significant bits, ties to even"""
    if v == 0:
        return Fr(0)
    a, e = abs(v), 0
    while a >= Fr(2) ** (e + 1):
        e += 1
    while a < Fr(2) ** e:
        e -= 1
    unit = Fr(2) ** (e - p + 1)
    return round(v / unit) * unit


def dbl(v):
    return float(v)  # Fraction to float is correctly rounded


def lit(v):
    f = float(v)
    assert Fr(f) == Fr(v), "not a double"
    return repr(f)


def flit(v):
    assert round_bits(Fr(v), 24) == Fr(v), "not a float"
    return repr(float(v)) + "f"


def split(v, unit=None, low_bits=53):
    """v as a first part and a second: the first is a double, or a multiple of unit"""
    hi = Fr(dbl(v)) if unit is None else round(v / unit) * unit
    assert Fr(dbl(hi)) == hi
    return hi, round_bits(v - hi, low_bits)


# ---- polynomial fits ----

def cheb_table(n):
    t = [[1], [0, 1]]
    for k in range(2, n + 1):
        nxt = [0] * (k + 1)
        for i, c in enumerate(t[k - 1]):
            nxt[i + 1] += 2 * c
        for i, c in enumerate(t[k - 2]):
            nxt[i] -= c
        t.append(nxt)
    return t


def shift_poly(a, mid, half):
    """coefficients in u of a(mid + half u)"""
    out = [Fr(0)] * len(a)
    for n, c in enumerate(a):
        for i in range(n + 1):
            out[i] += c * comb(n, i) * mid ** (n - i) * half ** i
    return out


def economize(taylor, lo, hi, count):
    """`count` coefficients, lowest first, for the series on [lo, hi]"""
    mid, half = (lo + hi) / 2, (hi - lo) / 2
    a = shift_poly(taylor, mid, half)
    t = cheb_table(len(a) - 1)
    b = [Fr(0)] * len(a)
    for k in range(len(a) - 1, -1, -1):
        b[k] = a[k] / t[k][k]
        for i, tc in enumerate(t[k]):
            a[i] -= b[k] * tc
    out = [Fr(0)] * count
    for k in range(count):
        for i, tc in enumerate(t[k]):
            out[i] += b[k] * tc
    return [Fr(dbl(c)) for c in shift_poly(out, -mid / half, 1 / half)]


def horner(a, z):
    r = Fr(0)
    for c in reversed(a):
        r = r * z + c
    return r


def log2_abs(v):
    """log2 |v| to a few digits, for printing"""
    from math import log2
    v = abs(v)
    if v == 0:
        return float("-inf")
    e = v.numerator.bit_length() - v.denominator.bit_length()
    return e + log2(float(v / Fr(2) ** e))


def fit(name, taylor, lo, hi, count, weight, note):
    """Fits, prints the largest weighted error on a grid, and returns the #define lines.
    weight(z) turns the polynomial's error at z into an error relative to the function."""
    c = economize(taylor, lo, hi, count)
    worst = Fr(0)
    for i in range(401):
        z = lo + (hi - lo) * i / 400
        worst = max(worst, abs((horner(c, z) - horner(taylor, z)) * weight(z)))
    print("  %-10s %2d coefficients, error of the fit 2^%.1f %s" % (name, count, log2_abs(worst), note))
    return ["#define %s_%d %s" % (name, i, lit(v)) for i, v in enumerate(c)]


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def rows(items, per_line):
    out = []
    for i in range(0, len(items), per_line):
        out.append("    " + ", ".join(items[i:i + per_line]) + ",")
    return out


HEAD = "/* Generated by scripts/gen_f64_tables.py; don't edit. */"


# ---- sin, cos, tan ----

def trig_tables():
    print("sin, cos, tan")
    out = [HEAD]
    half_pi = PI / 2
    # three parts of 33 bits, each times an integer below 2^20 exact in a double, and a tail
    p1 = round_bits(half_pi, 33)
    p2 = round_bits(half_pi - p1, 33)
    p3 = round_bits(half_pi - p1 - p2, 33)
    rest3 = Fr(dbl(half_pi - p1 - p2))
    p4 = Fr(dbl(half_pi - p1 - p2 - p3))
    kmax = 667544  # round(2^20 * 2/pi)
    assert kmax == round(Fr(2 ** 20) / half_pi)
    for p in (p1, p2, p3):
        assert Fr(dbl(p * kmax)) == p * kmax and kmax < 2 ** 20
    # |x - k p1| > |k p2| wherever the short path is taken
    assert kmax * abs(p2) < Fr(1, 2 ** 14)
    print("  pi/2 in parts: short path off by 2^%.1f, long path by 2^%.1f at most" % (
        log2_abs((half_pi - p1 - p2 - rest3) * kmax), log2_abs((half_pi - p1 - p2 - p3 - p4) * kmax)))
    h, l = split(half_pi)
    out += [
        "/* pi/2 to a double and the rest, and pi/4 */",
        "#define PIO2_HI %s" % lit(h),
        "#define PIO2_LO %s" % lit(l),
        "#define PIO4 %s" % lit(h / 2),
        "#define TWO_OVER_PI %s" % lit(dbl(1 / half_pi)),
        "/* pi/2 = PIO2_A + PIO2_B + PIO2_C + PIO2_D, the first three with 33 significant bits;",
        " * PIO2_CD is PIO2_C + PIO2_D to a double */",
        "#define PIO2_A %s" % lit(p1),
        "#define PIO2_B %s" % lit(p2),
        "#define PIO2_C %s" % lit(p3),
        "#define PIO2_D %s" % lit(p4),
        "#define PIO2_CD %s" % lit(rest3),
    ]
    words = 39
    bits = int((1 / half_pi) * Fr(2) ** (32 * (words - 2)))
    ws = [0, 0] + [(bits >> (32 * (words - 3 - i))) & 0xFFFFFFFF for i in range(words - 2)]
    out += ["/* the bits of 2/pi after the binary point, 32 to a word, after two words of zeros */",
            "static const uint32_t two_over_pi[%d] = {" % words]
    out += rows(["0x%08Xu" % w for w in ws], 8) + ["};"]

    n = 51  # round(64 pi/4) = 50, and one more for a reduced argument just over pi/4
    s_hi, c_hi, s_lo, c_lo = [], [], [], []
    for i in range(n):
        s, c = sin_cos(Fr(i, 64))
        a, b = split(s, low_bits=24)
        s_hi.append(lit(a)), s_lo.append(flit(b))
        a, b = split(c, low_bits=24)
        c_hi.append(lit(a)), c_lo.append(flit(b))
    out += ["/* sin(i/64) and cos(i/64), each a double and a float with what the double misses */",
            "#define SC_POINTS %d" % n,
            "static const double sc_hi[SC_POINTS][2] = {"]
    out += rows(["{%s, %s}" % p for p in zip(s_hi, c_hi)], 2) + ["};",
            "static const float sc_lo[SC_POINTS][2] = {"]
    out += rows(["{%s, %s}" % p for p in zip(s_lo, c_lo)], 2) + ["};"]

    sin_t = [Fr((-1) ** (k + 1), fact(2 * k + 3)) for k in range(12)]   # (sin d / d - 1) / d^2
    cos_t = [Fr((-1) ** k, fact(2 * k + 4)) for k in range(12)]         # (cos d - 1 + d^2/2) / d^4
    zmax = Fr(1, 127) ** 2
    out.append("/* sin d = d + d^3 (SD_0 + SD_1 d^2) and cos d = 1 - d^2/2 + d^4 (CD_0 + CD_1 d^2), |d| < 1/127 */")
    out += fit("SD", sin_t, Fr(0), zmax, 2, lambda z: z, "of sin d")
    out += fit("CD", cos_t, Fr(0), zmax, 2, lambda z: z * z, "of cos d")
    zmax = Fr(118, 1000) ** 2
    out.append("/* sin r = r + r^3 (SR_0 + SR_1 r^2 + ...), |r| < 0.118 */")
    out += fit("SR", sin_t, Fr(0), zmax, 5, lambda z: z, "of sin r")
    size = 4 * words + n * (16 + 8)
    print("  tables: %d bytes" % size)
    return out, size


# ---- atan, atan2, asin, acos ----

def atan_tables():
    print("atan, atan2, asin, acos")
    out = [HEAD]
    h, l = split(PI / 2)
    out += [
        "/* pi/2 and pi, each a double and the rest */",
        "#define PIO2_HI %s" % lit(h),
        "#define PIO2_LO %s" % lit(l),
        "#define PI_HI %s" % lit(2 * h),
        "#define PI_LO %s" % lit(2 * l),
        "/* atan(i/64), a double and a float with what the double misses */",
        "static const double atan_hi[65] = {",
    ]
    parts = [split(atan(Fr(i, 64)), low_bits=24) for i in range(65)]
    assert abs(sum(parts[64]) - PI / 4) < Fr(1, 2 ** 76)
    out += rows([lit(p[0]) for p in parts], 4) + ["};", "static const float atan_lo[65] = {"]
    out += rows([flit(p[1]) for p in parts], 5) + ["};"]
    at = [Fr((-1) ** (k + 1), 2 * k + 3) for k in range(24)]            # (atan u / u - 1) / u^2
    out.append("/* atan u = u + u^3 (AU_0 + AU_1 u^2 + ...), |u| < 1/126 */")
    out += fit("AU", at, Fr(0), Fr(1, 126) ** 2, 3, lambda z: z, "of atan u")
    out.append("/* atan t = t + t^3 (AT_0 + AT_1 t^2 + ...), |t| < 0.118 */")
    out += fit("AT", at, Fr(0), Fr(118, 1000) ** 2, 8, lambda z: z, "of atan t")
    asn = [Fr(comb(2 * k + 2, k + 1), 4 ** (k + 1) * (2 * k + 3)) for k in range(64)]  # (asin s / s - 1) / s^2
    out.append("/* asin s = s + s^3 (AS_0 + AS_1 s^2 + ...), |s| <= 1/2 */")
    out += fit("AS", asn, Fr(0), Fr(1, 4), 14, lambda z: z, "of asin s")
    size = 65 * 12
    print("  tables: %d bytes" % size)
    return out, size


# ---- exp, exp2, log, log2, pow ----

class Bound:
    """A computed double: the largest size its exact counterpart can have, and the largest
    difference from it. Each operation adds the operands' errors and half an ulp of the largest
    result, which is what one rounding to nearest can add."""

    def __init__(self, size, err=Fr(0)):
        self.size, self.err = Fr(size), Fr(err)

    @staticmethod
    def rounded(size, err):
        top = size + err
        e = top.numerator.bit_length() - top.denominator.bit_length() + 1
        while Fr(2) ** e > top:
            e -= 1
        # top is in [2^e, 2^(e+1)); a rounded result may reach the next power of two, whose own
        # half ulp isn't needed, since rounding up to it moves by at most half the smaller ulp
        return Bound(size, err + Fr(2) ** (e - 53))

    def __add__(self, o):
        return Bound.rounded(self.size + o.size, self.err + o.err)

    def __mul__(self, o):
        return Bound.rounded(self.size * o.size, self.size * o.err + o.size * self.err + self.err * o.err)


EXP2_BYTES = 2 * 8 * 16 + 7 * 16 + 7 * 8


def exp2_fast_bound(ex):
    """The most src/f64/f64_exp.c's table value plus correction can differ from 2^(j/64) 2^t, for
    |t| <= 1/128. ex are the coefficients EX_0 to EX_4. The exact counterparts are those of the
    polynomial at the exact r = t ln 2; what the polynomial itself misses is added at the end,
    term by term."""
    t = Bound(Fr(1, 128))
    ln2 = Bound(LN2, abs(Fr(dbl(LN2)) - LN2))
    r = t * ln2
    z = r * r
    c = [Bound(v) for v in ex]
    p = r + z * ((c[0] + r * c[1]) + z * ((c[2] + r * c[3]) + z * c[4]))
    rmax = LN2 / 128
    miss = sum(abs(Fr(1, fact(i + 2)) - v) * rmax ** (i + 2) for i, v in enumerate(ex))
    miss += rmax ** 7 / fact(7) * Fr(101, 100)
    worst = Fr(0)
    for j in range(64):
        hi, lo = split(exp(LN2 * j / 64), low_bits=24)
        short = abs(exp(LN2 * j / 64) - hi - lo)
        s = Bound(abs(lo)) + Bound(hi) * p
        worst = max(worst, s.err + hi * miss + short * exp(rmax) + abs(lo) * (exp(rmax) - 1))
    # products of tiny r can underflow, which adds less than this
    return worst + Fr(1, 2 ** 1000)


def exp2_second_run(k_f, tables):
    """exp2_second's arithmetic on f in Q128, in Python integers: 2^f in Q124"""
    eighth, sixtyfourth, ln2, high, low = tables
    m64 = (1 << 64) - 1

    def mul(a, b):
        ah, al, bh, bl = a >> 64, a & m64, b >> 64, b & m64
        return ah * bh + ((ah * bl) >> 64) + ((al * bh) >> 64)

    ab = mul(eighth[k_f >> 125], sixtyfourth[(k_f >> 122) & 7])
    y = mul((k_f << 6) & ((1 << 128) - 1), ln2)
    t = high[0]
    for c in high[1:]:
        t = c + (((t * (y >> 64)) >> 64) >> 6)
    a = t << 48
    for c in low:
        a = c + (mul(a, y) >> 6)
    a = (1 << 126) + (mul(a, y) >> 6)
    assert a < 1 << 128 and ab < 1 << 128
    return mul(a, ab)


def exp2_constants(tmax):
    """The bound for exp2's rounding test and the integers of its second step."""
    assert tmax == Fr(1, 128)
    ex = [Fr(dbl(v)) for v in economize([Fr(1, fact(k + 2)) for k in range(20)], -(LN2 / 128 + Fr(1, 2 ** 20)),
                                        LN2 / 128 + Fr(1, 2 ** 20), 5)]
    bound = exp2_fast_bound(ex)
    err = Fr(17, 16) * Fr(1, 2 ** 58) * Fr(5, 4)
    print("  exp2: first step off by 2^%.3f at most, %.4f of the unit 2^-52; EXP2_ERR is %.4f of it" % (
        log2_abs(bound), float(bound * 2 ** 52), float(err * 2 ** 52)))
    # The test computes s.l +- EXP2_ERR, with one rounding of a number below 2^-51
    assert bound + Fr(1, 2 ** 105) < err

    q = lambda v, n: int(v * 2 ** n)  # truncated
    eighth = [q(exp(LN2 * i / 8), 127) for i in range(8)]
    sixtyfourth = [q(exp(LN2 * i / 64), 127) for i in range(8)]
    ln2 = q(LN2, 128)
    high = [q(Fr(1, fact(n)), 78) for n in range(14, 7, -1)]
    low = [q(Fr(1, fact(n)), 126) for n in range(7, 0, -1)]
    tables = (eighth, sixtyfourth, ln2, high, low)

    # How far below the exact value each number of the second step can be. Everything is
    # truncated, so nothing is ever above it. A product in 128 bits loses less than 3 units.
    u = lambda n: Fr(1, 2 ** n)
    ymax = LN2 / 64
    dy = u(128) / 64 + 3 * u(134)
    s, ds = Fr(1, fact(14)), u(78)  # the exact series goes on: see `tail`
    dy64 = dy + u(70)               # y cut to its high 64 bits
    for n in range(13, 7, -1):
        ds = u(78) + ds * ymax + s * dy64 + u(84) + u(78)
        s = Fr(1, fact(n)) + s * ymax
    for n in range(7, 0, -1):
        ds = u(126) + ds * ymax + s * dy + 3 * u(132) + u(126)
        s = Fr(1, fact(n)) + s * ymax
    tail = ymax ** 15 / fact(15) * Fr(101, 100)
    de = ds * ymax + s * dy + 3 * u(132) + u(126) + tail
    dab = 2 * u(127) * 2 + 3 * u(126)
    total = 2 * de + exp(ymax) * dab + 3 * u(124)
    print("  exp2: second step low by less than 2^%.2f; 2^-113 is enough" % log2_abs(total))
    assert total < u(120)

    import random
    rng = random.Random(1)
    worst = Fr(0)
    for i in range(400):
        f = [1 << 73, (1 << 128) - (1 << 73), (1 << 122) - 1, (1 << 128) - 1][i] if i < 4 else rng.getrandbits(128)
        d = exp(LN2 * Fr(f, 1 << 128)) - Fr(exp2_second_run(f, tables), 1 << 124)
        assert 0 <= d < total
        worst = max(worst, d)
    print("  exp2: largest seen in 400 runs of a copy of its arithmetic 2^%.2f" % log2_abs(worst))

    # The first step returns 1 by itself for |x| <= 2^-54, so the second can take that as given:
    # it only runs when s.l is within EXP2_ERR of a halfway point, and the ones next to 1 are
    # 2^-54 below it and 2^-53 above.
    assert Fr(1, 2 ** 54) * LN2 + 2 * err < Fr(1, 2 ** 54)

    pair = lambda v: "0x%016Xull, 0x%016Xull" % (v >> 64, v & ((1 << 64) - 1))
    out = ["/* exp2: the most its first step can be off, for its rounding test */",
           "#define EXP2_ERR %s" % lit(err),
           "/* exp2's second step, 128-bit integers as high and low halves: 2^(i/8) and 2^(i/64) in Q127, ln 2",
           " * in Q128, 1/n! for n = 14 to 8 in Q78 (64 bits) and for n = 7 to 1 in Q126 */",
           "static const uint64_t exp2_eighth[8][2] = {"]
    out += rows(["{%s}" % pair(v) for v in eighth], 2) + ["};", "static const uint64_t exp2_64th[8][2] = {"]
    out += rows(["{%s}" % pair(v) for v in sixtyfourth], 2)
    out += ["};", "#define LN2_Q128_H 0x%016Xull" % (ln2 >> 64), "#define LN2_Q128_L 0x%016Xull" % (ln2 & ((1 << 64) - 1)),
            "static const uint64_t exp2_high[7] = {"]
    out += rows(["0x%016Xull" % v for v in high], 4) + ["};", "static const uint64_t exp2_low[7][2] = {"]
    out += rows(["{%s}" % pair(v) for v in low], 2) + ["};"]
    return out


def exp_tables():
    print("exp, exp2, log, log2, pow")
    out = [HEAD]
    # exp: x = k ln2/64 + r, |k| <= 1075 * 64 + 64 < 2^17
    step = LN2 / 64
    a = round_bits(step, 35)
    b = Fr(dbl(step - a))
    kmax = 1076 * 64
    assert Fr(dbl(a * kmax)) == a * kmax and kmax < 2 ** 17
    print("  k ln2/64 off by 2^%.1f at most" % log2_abs((step - a - b) * kmax))
    out += [
        "/* ln 2 / 64 as a 35-bit part and the rest, its reciprocal, and ln 2 */",
        "#define LN2_64_A %s" % lit(a),
        "#define LN2_64_B %s" % lit(b),
        "#define INV_LN2_64 %s" % lit(dbl(1 / step)),
        "#define LN2 %s" % lit(dbl(LN2)),
        "/* 2^(j/64), a double and a float with what the double misses */",
        "static const double exp_hi[64] = {",
    ]
    parts = [split(exp(LN2 * j / 64), low_bits=24) for j in range(64)]
    out += rows([lit(p[0]) for p in parts], 4) + ["};", "static const float exp_lo[64] = {"]
    out += rows([flit(p[1]) for p in parts], 5) + ["};"]
    et = [Fr(1, fact(k + 2)) for k in range(20)]                         # (e^r - 1 - r) / r^2
    rmax = step / 2 + Fr(1, 2 ** 20)
    out.append("/* e^r = 1 + r + r^2 (EX_0 + EX_1 r + ...), |r| < 0.00542 */")
    out += fit("EX", et, -rmax, rmax, 5, lambda r: r * r, "of e^r")

    out += exp2_constants(step / 2 / LN2)

    # log: x = 2^k m, m in [1, 2) or halved from LOG_HALVE up, r = m c - 1
    unit = Fr(1, 2 ** 42)
    ln_a, ln_b = split(LN2, unit)
    halve = 52
    cs, his, los = [], [], []
    rlo = rhi = Fr(0)
    for j in range(128):
        lo, hi = 1 + Fr(j, 128), 1 + Fr(j + 1, 128)
        if j >= halve:
            lo, hi = lo / 2, hi / 2
        grid = 256 if j < halve else 128
        c = Fr(round(2 * grid / (lo + hi)), grid)
        if j == 0 or j == 127:
            c = Fr(1)
        r0, r1 = lo * c - 1, hi * c - 1
        # m is a multiple of 2^-52 (2^-53 when halved), so r is one of 2^-60, and it's a double
        # when it's below 2^-7
        assert max(abs(r0), abs(r1)) <= Fr(1, 128)
        rlo, rhi = min(rlo, r0), max(rhi, r1)
        h, l = split(-ln(c), unit)
        assert c == 1 or abs(h) > max(abs(r0), abs(r1))
        # k LN2_A + h is a multiple of 2^-42 below 2^10
        cs.append(flit(c)), his.append(lit(h)), los.append(lit(l))
    print("  log: m c - 1 in [%.6f, %.6f]" % (float(rlo), float(rhi)))
    inv = 1 / LN2
    ih, il = split(inv)
    out += [
        "/* ln 2 as a multiple of 2^-42 and the rest, and 1 / ln 2 as a double and the rest */",
        "#define LN2_A %s" % lit(ln_a),
        "#define LN2_B %s" % lit(ln_b),
        "#define INV_LN2_HI %s" % lit(ih),
        "#define INV_LN2_LO %s" % lit(il),
        "/* For significands m in [1 + j/128, 1 + (j+1)/128), halved from j = LOG_HALVE up: c near 1/m,",
        " * a multiple of 1/256 (1/128 when m is halved), and -ln c as a multiple of 2^-42 and the rest */",
        "#define LOG_HALVE %d" % halve,
        "static const float log_c[128] = {",
    ]
    out += rows(cs, 8) + ["};", "static const double log_t[128][2] = {"]
    out += rows(["{%s, %s}" % p for p in zip(his, los)], 2) + ["};"]
    lt = [Fr((-1) ** k, k + 3) for k in range(40)]                       # (ln(1+r) - r + r^2/2) / r^3
    bound = Fr(1, 128)
    out.append("/* ln(1+r) = r - r^2/2 + r^3 (LG_0 + LG_1 r + ...), |r| < 1/128 */")
    out += fit("LG", lt, -bound, bound, 6, lambda r: r * r, "of ln(1+r)")
    out.append("/* the same with more terms, for pow */")
    out += fit("LP", lt, -bound, bound, 7, lambda r: r * r, "of ln(1+r)")
    size = 64 * 12 + 128 * 20 + EXP2_BYTES
    print("  tables: %d bytes" % size)
    return out, size


def main():
    check = "--check" in sys.argv[1:]
    bad = total = 0
    for name, make in (("trig", trig_tables), ("atan", atan_tables), ("exp", exp_tables)):
        lines, size = make()
        total += size
        text = "\n".join(lines) + "\n"
        path = os.path.join(HERE, "src", "f64", "f64_%s_tables.h" % name)
        if check:
            with open(path) as f:
                same = f.read() == text
            print("  %s: %s" % (os.path.basename(path), "same" if same else "DIFFERENT"))
            bad += not same
        else:
            with open(path, "w") as f:
                f.write(text)
    print("%d bytes of tables in all" % total)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
