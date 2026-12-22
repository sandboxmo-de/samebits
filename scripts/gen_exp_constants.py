#!/usr/bin/env python3
"""Prints the polynomial src/exp.c uses for 2^r on [-1/2, 1/2], fitted here from scratch.

    python3 -I scripts/gen_exp_constants.py [degree]

ln 2 comes from the series ln 2 = 2 atanh(1/3) = 2 * sum 1/((2k+1) 3^(2k+1)), summed in exact
rational arithmetic. With it, 2^r = 1 + r * q(r), where q(r) = sum_{n>=1} (ln 2)^n r^(n-1) / n!.
The script takes q's Taylor series far past where it matters, rewrites it in Chebyshev
polynomials over [-1/2, 1/2], and drops the high ones (Chebyshev economization, a near-minimax
fit). Keeping the 1 out of the fit means 2^0 comes out as exactly 1, so integer x is exact.

It prints the coefficients of q as C doubles, highest first for Horner's rule, and the bound on
the fit's relative error over the interval. Everything is exact Fractions until the coefficients
are rounded to double, and the bound is checked again afterwards with those rounded values on a
fine grid, so the output doesn't depend on the host's libm.
"""
import sys
from fractions import Fraction

TAYLOR_TERMS = 30   # q's Taylor series to r^29; the tail is below 1e-40 on the interval
HALF = Fraction(1, 2)


def ln2(terms=80):
    """ln 2 = 2 atanh(1/3), to about 1.58 * 2 * terms bits."""
    total = Fraction(0)
    for k in range(terms):
        total += Fraction(1, (2 * k + 1) * 3 ** (2 * k + 1))
    return 2 * total


def exp2_exact(r, l2, terms=60):
    """2^r = e^(r ln 2) by its Taylor series, for |r| <= 1/2, far beyond double precision."""
    t = r * l2
    total, term = Fraction(1), Fraction(1)
    for n in range(1, terms):
        term = term * t / n
        total += term
    return total


def cheb_monomials(n):
    """The monomial coefficients of the Chebyshev polynomials T_0..T_n, as lists of ints."""
    t = [[1], [0, 1]]
    for k in range(2, n + 1):
        nxt = [0] * (k + 1)
        for i, c in enumerate(t[k - 1]):
            nxt[i + 1] += 2 * c
        for i, c in enumerate(t[k - 2]):
            nxt[i] -= c
        t.append(nxt)
    return t[: n + 1]


def monomial_to_cheb(a):
    """Coefficients b with sum a_i u^i = sum b_k T_k(u)."""
    n = len(a) - 1
    t = cheb_monomials(n)
    b = [Fraction(0)] * (n + 1)
    rest = list(a)
    # peel off the top degree with T_k, whose leading coefficient is 2^(k-1) (1 for k = 0)
    for k in range(n, -1, -1):
        lead = t[k][k]
        c = rest[k] / lead
        b[k] = c
        for i, tc in enumerate(t[k]):
            rest[i] -= c * tc
    return b


def cheb_to_monomial(b):
    t = cheb_monomials(len(b) - 1)
    a = [Fraction(0)] * len(b)
    for k, c in enumerate(b):
        for i, tc in enumerate(t[k]):
            a[i] += c * tc
    return a


def fit(degree, l2):
    """q(r) to the given degree on [-1/2, 1/2]; returns monomial coefficients in r and the
    economization's bound on |q - fit|."""
    # q in r, then in u = 2r so the interval is [-1, 1]: coefficient of u^i is a_i / 2^i
    fact = Fraction(1)
    a_r = []
    for n in range(1, TAYLOR_TERMS + 1):
        fact *= n
        a_r.append(l2 ** n / fact)
    a_u = [c * HALF ** i for i, c in enumerate(a_r)]
    b = monomial_to_cheb(a_u)
    dropped = sum(abs(c) for c in b[degree + 1:])
    kept = cheb_to_monomial(b[: degree + 1])
    return [c * 2 ** i for i, c in enumerate(kept)], dropped


def main():
    degree = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    l2 = ln2()
    coeffs, bound = fit(degree, l2)
    doubles = [c.numerator / c.denominator for c in coeffs]

    # check with the rounded coefficients: p(r) = 1 + r q(r) against 2^r, relative, on a grid
    worst = Fraction(0)
    steps = 512
    for i in range(-steps, steps + 1):
        r = Fraction(i, 2 * steps)
        q = Fraction(0)
        for c in reversed(doubles):
            q = q * r + Fraction(c)
        p = 1 + r * q
        ref = exp2_exact(r, l2)
        err = abs(p - ref) / ref
        if err > worst:
            worst = err

    print("/* 2^r = 1 + r * q(r) on [-1/2, 1/2]; q's coefficients, r^%d first, by Chebyshev" % degree)
    print(" * economization of its Taylor series (scripts/gen_exp_constants.py %d). The fit's" % degree)
    print(" * error bound is %.2e of q; measured with these doubles, %.2e of 2^r. */" % (float(bound), float(worst)))
    for c in reversed(doubles):
        print("    %r," % c)
    print("/* ln 2 = %r */" % (l2.numerator / l2.denominator))


if __name__ == "__main__":
    main()
