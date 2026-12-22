#!/usr/bin/env python3
"""Prints the constants src/trig.c uses, worked out from scratch with integer arithmetic.

    python3 -I scripts/gen_trig_constants.py

pi comes from Machin's formula, pi = 16 atan(1/5) - 4 atan(1/239), summed as a fixed-point
integer with plenty of guard bits. Everything else is derived from that integer, so the output
doesn't depend on the host's libm. The script prints C source fragments that were pasted into
src/trig.c; run it again to check them.
"""
from fractions import Fraction

BITS = 1200  # fixed-point fraction bits for the pi computation


def atan_inv(n, bits):
    """atan(1/n) * 2^bits, rounded down, by the Gregory series."""
    one = 1 << (bits + 32)
    total, term, k, sign = 0, one // n, 1, 1
    n2 = n * n
    while term:
        total += sign * (term // k)
        term //= n2
        k += 2
        sign = -sign
    return total >> 32


def pi_fixed(bits):
    return 16 * atan_inv(5, bits) - 4 * atan_inv(239, bits)


PI = Fraction(pi_fixed(BITS), 1 << BITS)


def to_double(fr):
    """The double nearest a Fraction, by Python's own correctly rounded conversion."""
    return fr.numerator / fr.denominator


def split(value, parts, bits_each):
    """value as a sum of doubles: every part but the last has at most bits_each significant
    bits, so a product with a small integer is exact."""
    out = []
    rest = value
    for i in range(parts):
        if i == parts - 1:
            out.append(to_double(rest))
            break
        # keep bits_each significant bits of rest, truncated
        x = to_double(rest)
        m, e = frexp_fraction(rest)
        scaled = int(m * (1 << bits_each))
        part = Fraction(scaled, 1 << bits_each) * Fraction(2) ** e
        out.append(float(part))
        assert Fraction(float(part)) == part
        rest -= part
    return out


def frexp_fraction(fr):
    """(m, e) with fr = m * 2^e and 0.5 <= m < 1, for fr > 0."""
    e = 0
    m = fr
    while m >= 1:
        m /= 2
        e += 1
    while m < Fraction(1, 2):
        m *= 2
        e -= 1
    return m, e


def atan_frac(x, bits=200):
    """atan(x) for a Fraction 0 <= x <= 1, by argument halving and the Taylor series."""
    # atan(x) = 2 atan(x / (1 + sqrt(1 + x^2))); halve until x is small
    scale = 1 << bits
    halvings = 0
    xf = x
    for _ in range(6):
        s = isqrt_frac(1 + xf * xf, bits)
        xf = xf / (1 + s)
        halvings += 1
    total = Fraction(0)
    term = xf
    k = 1
    x2 = xf * xf
    while abs(term) > Fraction(1, scale):
        total += term / k
        term = -term * x2
        k += 2
        # keep the fractions from growing without bound
        term = Fraction(round(term * scale), scale)
    return total * (1 << halvings)


def isqrt_frac(fr, bits):
    """sqrt of a Fraction to about `bits` bits."""
    n = fr.numerator * (1 << (2 * bits)) // fr.denominator
    from math import isqrt
    return Fraction(isqrt(n), 1 << bits)


def main():
    print("/* pi and its pieces, from Machin's formula (scripts/gen_trig_constants.py) */")
    print("#define PI_D %r" % to_double(PI))
    print("#define PIO2_D %r" % to_double(PI / 2))
    print("#define PIO4_D %r" % to_double(PI / 4))
    print("#define PIO2_F %rf" % float(to_double(PI / 2)))
    c = split(PI / 2, 3, 33)
    print("/* pi/2 = PIO2_1 + PIO2_2 + PIO2_3, the first two with 33 significant bits */")
    for i, v in enumerate(c):
        print("#define PIO2_%d %r" % (i + 1, v))
    print("/* error of the split: %g */" % float(PI / 2 - sum(Fraction(v) for v in c)))

    # bits of 2/pi after the binary point, 32 to a word
    words = 12
    inv = Fraction(2) / PI
    n = int(inv * (1 << (32 * words)))
    print("/* 2/pi = 0.TWO_OVER_PI[0] TWO_OVER_PI[1] ... in hexadecimal */")
    hexes = ["0x%08Xu" % ((n >> (32 * (words - 1 - i))) & 0xFFFFFFFF) for i in range(words)]
    for i in range(0, words, 4):
        print("    " + ", ".join(hexes[i:i + 4]) + ",")

    print("/* atan(i/8) for i = 0..8 */")
    for i in range(9):
        print("    %r," % to_double(atan_frac(Fraction(i, 8))))
    print("/* check: atan(1) * 4 - pi = %g */" % float(atan_frac(Fraction(1)) * 4 - PI))

    fact = 1
    sin_c, cos_c = [], []
    for n in range(1, 17):
        fact *= n
        if n % 2 == 1 and n >= 3:
            sin_c.append(("-" if (n // 2) % 2 else "") + repr(to_double(Fraction(1, fact))))
        if n % 2 == 0 and n >= 4:
            cos_c.append(("-" if (n // 2) % 2 else "") + repr(to_double(Fraction(1, fact))))
    print("/* sin: x + x^3 * (S3 + x^2 * (S5 + ...)), S_n = +-1/n! for n = 3..13 */")
    print("    " + ", ".join(sin_c[:6]))
    print("/* cos: 1 - x^2/2 + x^4 * (C4 + x^2 * (C6 + ...)), C_n = +-1/n! for n = 4..14 */")
    print("    " + ", ".join(cos_c[:6]))
    print("/* atan series: 1/3, 1/5, ..., 1/11 */")
    print("    " + ", ".join(repr(to_double(Fraction(1, k))) for k in (3, 5, 7, 9, 11)))
    print("#define TWO_OVER_PI_D %r" % to_double(2 / PI))


if __name__ == "__main__":
    main()
