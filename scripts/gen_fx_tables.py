#!/usr/bin/env python3
"""Generates the fx module's tables and the test's expected digests, and checks the module's
arithmetic against correctly rounded references on every input.

    python3 -I scripts/gen_fx_tables.py            write the files and run the checks
    python3 -I scripts/gen_fx_tables.py --check    the same, but compare with the files on
                                                   disk instead of writing them

It writes two files:
    src/fx/fx_tables.h        the sine and 2^x tables, for src/fx/fx.c
    test/fx/fx_expected.h     FNV-1a digests of the correctly rounded results, for test/fx/test_fx.c

The references. sin(2 pi q / 65536) for q in 0..16384 and 2^(f / 65536) for f in 0..65535 are
computed as fixed-point integers with W fraction bits: pi from Machin's formula, ln 2 from
2 atanh(1/3), sin from its Taylor series and e^y from its Taylor series. Each carries an error
of at most ERR units of its last bit, which is far more than the series actually lose. The
correctly rounded Q16 result is taken from that value, and the script stops if the value is
close enough to a rounding boundary that the error could change which way it rounds. Rounding
is to nearest; the only exact tie in any domain is 2^-17 (exactly 0.5 in Q16), which rounds to
even, to 0. With mpmath installed it also compares every reference with mpmath at 200 bits.

The model. model_sin and model_exp2 below do what src/fx/fx.c does, operation for operation, in
Python's integers, so their results are the C function's bits. The script runs them on every
input of one turn (sine and cosine), on every exp2 input in [-18.0, 16.0), which takes in both
saturated ends, and on 200,005 int32 values spread over the whole range, and reports how far
they are from the references, in Q16 units. It fails if any result is off at all. It also
prints the digest of test/determinism.c's fx section, worked out from the references.

It uses nothing outside Python's standard library (mpmath only for the optional cross-check).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

W = 128          # fraction bits of the references
ERR = 1 << 16    # bound on each reference's error, in units of 2^-W

QUARTER = 16384  # a quarter turn in Q16 turns
TURN = 65536

# exp2's range: below EXP2_ZERO the result is 0, from EXP2_SAT up it's INT32_MAX
EXP2_ZERO = -17 * 65536 + 1    # -16.99998..., the smallest input with a nonzero result
EXP2_SAT = 15 * 65536          # 2^15 in Q16 is 2^31, one more than INT32_MAX
INT32_MAX = (1 << 31) - 1

M64 = (1 << 64) - 1


# ---- references ------------------------------------------------------------------------------

def atan_inv_fixed(n, w):
    """atan(1/n) * 2^w for an integer n > 1, within a few units."""
    total, power, k, n2 = 0, (1 << w) // n, 0, n * n
    while power:
        term = power // (2 * k + 1)
        total += -term if k % 2 else term
        power //= n2
        k += 1
    return total


def pi_fixed(w):
    """pi * 2^w from Machin's formula, pi = 16 atan(1/5) - 4 atan(1/239)."""
    g = 16
    return (16 * atan_inv_fixed(5, w + g) - 4 * atan_inv_fixed(239, w + g)) >> g


def sin_fixed(x, w):
    """sin(x / 2^w) * 2^w for 0 <= x / 2^w <= 2."""
    x2 = x * x >> w
    total, mag, k = x, x, 1
    while mag:
        mag = (mag * x2 >> w) // ((2 * k) * (2 * k + 1))
        total += -mag if k % 2 else mag
        k += 1
    return total


def exp_fixed(y, w):
    """e^(y / 2^w) * 2^w for 0 <= y / 2^w < 1."""
    one = 1 << w
    total, term, n = one, one, 1
    while term:
        term = (term * y >> w) // n
        total += term
        n += 1
    return total


def ln2_fixed(w):
    """ln 2 * 2^w = 2 atanh(1/3) * 2^w."""
    total, power, k = 0, (1 << w) // 3, 0
    while power:
        total += power // (2 * k + 1)
        power //= 9
        k += 1
    return 2 * total


def sin_quarter_refs():
    """sin(2 pi q / 65536) * 2^W for q in 0..16384."""
    g = 32
    pi = pi_fixed(W + g)
    out = []
    for q in range(QUARTER + 1):
        x = pi * q >> 15   # 2 pi q / 65536 = pi q / 2^15, exact apart from pi's own error
        out.append(sin_fixed(x, W + g) >> g)
    out[0], out[QUARTER] = 0, 1 << W
    return out


def exp2_frac_refs():
    """2^(f / 65536) * 2^W for f in 0..65535."""
    g = 32
    ln2 = ln2_fixed(W + g)
    return [exp_fixed(ln2 * f >> 16, W + g) >> g for f in range(TURN)]


def rounded(v, shift, what):
    """The nearest integer to v / 2^shift, given v within ERR of the true value times 2^shift.
    Stops if the error bound straddles a rounding boundary."""
    lo, hi = v - ERR, v + ERR
    half = 1 << (shift - 1)
    a, b = (lo + half) >> shift, (hi + half) >> shift
    if a != b:
        sys.exit(f'gen_fx_tables: {what} is too close to a rounding boundary to decide')
    return a


def ref_sin_all(quarter):
    """The correctly rounded Q16 sine of every q in 0..65535."""
    qv = []
    for q in range(QUARTER + 1):
        if q == 0 or q == QUARTER:
            qv.append(quarter[q] >> (W - 16))   # 0 and 65536, exact
        else:
            qv.append(rounded(quarter[q], W - 16, f'sin q={q}'))
    out = []
    for q in range(TURN):
        quad, x = q >> 14, q & (QUARTER - 1)
        m = qv[x] if quad % 2 == 0 else qv[QUARTER - x]
        out.append(m if quad < 2 else -m)
    return out


def ref_exp2(x, fracs):
    """The correctly rounded Q16 value of 2^(x / 65536), saturated to the int32 range."""
    if x < EXP2_ZERO:
        return 0
    if x >= EXP2_SAT:
        return INT32_MAX
    k, f = x >> 16, x & 0xFFFF
    # value * 2^16 = fracs[f] * 2^(k + 16 - W)
    shift = W - 16 - k
    if f == 0:
        return fracs[0] >> shift   # an exact power of two, at least 1 here
    return rounded(fracs[f], shift, f'exp2 x={x}')


def cross_check(quarter, fracs):
    try:
        import mpmath
    except ImportError:
        print('mpmath not installed; skipping the cross-check')
        return
    mpmath.mp.prec = 200
    scale = mpmath.ldexp(1, W)
    worst = 0
    for q in range(QUARTER + 1):
        exact = mpmath.sin(2 * mpmath.pi * q / TURN) * scale
        worst = max(worst, abs(exact - quarter[q]))
    for f in range(TURN):
        exact = mpmath.power(2, mpmath.mpf(f) / TURN) * scale
        worst = max(worst, abs(exact - fracs[f]))
    if worst > ERR:
        sys.exit(f'gen_fx_tables: a reference is {float(worst):.3g} units from mpmath, over the bound')
    print(f'mpmath at 200 bits: every reference within {float(worst):.3g} units of 2^-{W} (bound {ERR})')


# ---- the tables --------------------------------------------------------------------------------

def tables(quarter, fracs):
    """The C tables, each entry correctly rounded from the references."""
    def q(v, bits):   # v * 2^(bits - W), rounded to nearest
        return rounded(v, W - bits, 'a table entry')

    # sin(2 pi i / 1024) correctly rounded in Q40 for i in 0..255, split into its top 32 bits
    # and its low 8; i = 256 (1.0) doesn't fit and isn't read
    sin_40 = [q(quarter[64 * i], 40) for i in range(256)]
    sin_t = [v >> 8 for v in sin_40]
    sin_lo = [v & 0xFF for v in sin_40]
    # sin(2 pi r / 65536) in Q40 and 1 - cos(2 pi r / 65536) in Q48, for r in 0..32
    sin_d = [q(quarter[r], 40) for r in range(33)]
    cos_e = [q((1 << W) - quarter[QUARTER - r], 48) for r in range(33)]
    # 2^(h / 64), 2^(m / 2048) and 2^(l / 65536) in Q63, for 6, 5 and 5 bits of the fraction
    exp_h = [q(fracs[1024 * h], 63) for h in range(64)]
    exp_m = [q(fracs[32 * m], 63) for m in range(32)]
    exp_l = [q(fracs[l], 63) for l in range(32)]
    for name, t in (('sin_t', sin_t), ('sin_d', sin_d), ('cos_e', cos_e)):
        assert all(0 <= v < 1 << 32 for v in t), name
    for name, t in (('exp_h', exp_h), ('exp_m', exp_m), ('exp_l', exp_l)):
        assert all(1 << 63 <= v < 1 << 64 for v in t), name
    return dict(sin_t=sin_t, sin_lo=sin_lo, sin_d=sin_d, cos_e=cos_e, exp_h=exp_h, exp_m=exp_m, exp_l=exp_l)


# ---- the model of src/fx/fx.c -------------------------------------------------------------------

def mulhi64(a, b):
    """The high 64 bits of a 64 x 64-bit product, from four 32 x 32-bit products as in fx.c."""
    al, ah, bl, bh = a & 0xFFFFFFFF, a >> 32, b & 0xFFFFFFFF, b >> 32
    ll, lh, hl, hh = al * bl, al * bh, ah * bl, ah * bh
    mid = (ll >> 32) + (lh & 0xFFFFFFFF) + (hl & 0xFFFFFFFF)
    return (hh + (lh >> 32) + (hl >> 32) + (mid >> 32)) & M64


def model_sin(turns, t):
    u = turns & 0xFFFF
    quad, x = u >> 14, u & (QUARTER - 1)
    if quad & 1:
        x = QUARTER - x
    i = (x + 32) >> 6
    r = x - (i << 6)
    a = -r if r < 0 else r
    if i == 0:
        v = t['sin_d'][a] << 22
    elif i == 256:
        v = (1 << 62) - (t['cos_e'][a] << 14)
    else:
        s, c = t['sin_t'][i], t['sin_t'][256 - i]
        v = (s << 30) + (t['sin_lo'][i] << 22) - ((s * t['cos_e'][a]) >> 18)
        d = (c * t['sin_d'][a]) >> 10
        v = v - d if r < 0 else v + d
    assert 0 <= v <= 1 << 62
    m = (v + (1 << 45)) >> 46
    return -m if quad & 2 else m


def model_cos(turns, t):
    return model_sin(turns + QUARTER, t)


def model_exp2(x, t):
    if x < EXP2_ZERO:
        return 0
    if x >= EXP2_SAT:
        return INT32_MAX
    u = x - EXP2_ZERO + 1            # 0..(32 * 65536 - 1), so the shift below is a floor
    k = (u >> 16) - 17
    f = u & 0xFFFF
    p = mulhi64(t['exp_h'][f >> 10], t['exp_m'][(f >> 5) & 31])   # Q62
    p = mulhi64(p, t['exp_l'][f & 31])                              # Q61
    shift = 45 - k
    assert 31 <= shift <= 62
    return (p + (1 << (shift - 1))) >> shift


# ---- digests -----------------------------------------------------------------------------------

def fnv(values):
    h = 0xCBF29CE484222325
    for v in values:
        u = v & 0xFFFFFFFF
        for i in range(4):
            h ^= (u >> (8 * i)) & 0xFF
            h = (h * 0x100000001B3) & M64
    return h


SIN_BLOCK = 4096
EXP2_FIRST = -18 * 65536     # the digests cover x in [-18, 16) in Q16, both saturated ends included
EXP2_END = 16 * 65536


def check_model(name, model, ref, inputs, t):
    worst, wrong, worst_at = 0, 0, None
    for x in inputs:
        e = abs(model(x, t) - ref(x))
        if e:
            wrong += 1
            if e > worst:
                worst, worst_at = e, x
    print(f'{name}: {len(inputs)} inputs, max error {worst} Q16 units, {wrong} not correctly rounded'
          + (f' (worst at {worst_at})' if wrong else ''))
    return wrong


# ---- output ------------------------------------------------------------------------------------

def c_array(ctype, name, values, fmt, per_line):
    lines = [f'static const {ctype} {name}[{len(values)}] = {{']
    for i in range(0, len(values), per_line):
        lines.append('    ' + ', '.join(fmt(v) for v in values[i:i + per_line]) + ',')
    lines.append('};')
    return lines


def render_tables(t):
    u32 = lambda v: f'0x{v:08x}u'
    u64 = lambda v: f'0x{v:016x}ull'
    out = ['/* Generated by scripts/gen_fx_tables.py; don\'t edit. The fx module\'s tables, each entry',
           ' * correctly rounded (the sine table in Q40, split in two). */',
           '#ifndef SB_FX_TABLES_H', '#define SB_FX_TABLES_H', '', '#include <stdint.h>', '',
           '/* sin(2 pi i / 1024) in Q40, i = 0..255: the top 32 bits here and the low 8 in fx_sin_lo */']
    out += c_array('uint32_t', 'fx_sin_t', t['sin_t'], u32, 6)
    out += ['', '/* the low 8 bits of sin(2 pi i / 1024) in Q40 */']
    out += c_array('uint8_t', 'fx_sin_lo', t['sin_lo'], lambda v: f'0x{v:02x}', 12)
    out += ['', '/* sin(2 pi r / 65536) in Q40, r = 0..32 */']
    out += c_array('uint32_t', 'fx_sin_d', t['sin_d'], u32, 6)
    out += ['', '/* 1 - cos(2 pi r / 65536) in Q48, r = 0..32 */']
    out += c_array('uint32_t', 'fx_cos_e', t['cos_e'], u32, 6)
    out += ['', '/* 2^(h / 64) in Q63, h = 0..63 */']
    out += c_array('uint64_t', 'fx_exp_h', t['exp_h'], u64, 3)
    out += ['', '/* 2^(m / 2048) in Q63, m = 0..31 */']
    out += c_array('uint64_t', 'fx_exp_m', t['exp_m'], u64, 3)
    out += ['', '/* 2^(l / 65536) in Q63, l = 0..31 */']
    out += c_array('uint64_t', 'fx_exp_l', t['exp_l'], u64, 3)
    out += ['', '#endif', '']
    return '\n'.join(out)


def render_expected(sin_blocks, cos_blocks, exp2_blocks):
    u64 = lambda v: f'0x{v:016x}ull'
    out = ['/* Generated by scripts/gen_fx_tables.py; don\'t edit. FNV-1a digests of the correctly',
           ' * rounded results, each over a block of consecutive inputs, every result hashed as a',
           ' * uint32 low byte first. */',
           '#ifndef SB_TEST_FX_EXPECTED_H', '#define SB_TEST_FX_EXPECTED_H', '',
           '#include <stdint.h>', '',
           f'#define FX_SIN_BLOCK {SIN_BLOCK}',
           f'#define FX_EXP2_FIRST ({EXP2_FIRST})',
           f'#define FX_EXP2_END {EXP2_END}', '',
           '/* sine and cosine of turns 0..65535, in blocks of FX_SIN_BLOCK */']
    out += c_array('uint64_t', 'fx_sin_digest', sin_blocks, u64, 3)
    out += c_array('uint64_t', 'fx_cos_digest', cos_blocks, u64, 3)
    out += ['', '/* 2^x for x in [FX_EXP2_FIRST, FX_EXP2_END), in blocks of 65536 (one per integer part) */']
    out += c_array('uint64_t', 'fx_exp2_digest', exp2_blocks, u64, 3)
    out += ['', '#endif', '']
    return '\n'.join(out)


def main():
    check_only = '--check' in sys.argv[1:]
    quarter = sin_quarter_refs()
    fracs = exp2_frac_refs()
    cross_check(quarter, fracs)
    t = tables(quarter, fracs)

    sin_ref = ref_sin_all(quarter)
    rs = lambda x: sin_ref[x & 0xFFFF]
    rc = lambda x: sin_ref[(x + QUARTER) & 0xFFFF]
    re = lambda x: ref_exp2(x, fracs)

    # properties of the references themselves
    assert sin_ref[0] == 0 and sin_ref[QUARTER] == 65536 and sin_ref[3 * QUARTER] == -65536
    assert all(sin_ref[(-q) & 0xFFFF] == -sin_ref[q] for q in range(TURN))

    bad = 0
    bad += check_model('sin', model_sin, rs, range(TURN), t)
    bad += check_model('cos', model_cos, rc, range(TURN), t)
    bad += check_model('exp2', model_exp2, re, range(EXP2_FIRST, EXP2_END), t)
    # a spread of int32 angles and exponents, wrapping and saturating
    spread = [(i * 2654435761 + 12345) % (1 << 32) - (1 << 31) for i in range(200000)]
    spread += [-(1 << 31), (1 << 31) - 1, -1, 0, 1]
    bad += check_model('sin, int32 spread', model_sin, rs, spread, t)
    bad += check_model('exp2, int32 spread', model_exp2, re, spread, t)
    if bad:
        sys.exit('gen_fx_tables: the model is not correctly rounded everywhere')

    sin_blocks = [fnv(sin_ref[b:b + SIN_BLOCK]) for b in range(0, TURN, SIN_BLOCK)]
    cos_blocks = [fnv([rc(x) for x in range(b, b + SIN_BLOCK)]) for b in range(0, TURN, SIN_BLOCK)]
    exp2_blocks = [fnv([re(x) for x in range(b, b + 65536)]) for b in range(EXP2_FIRST, EXP2_END, 65536)]

    # the fx section of test/determinism.c, from the references
    spread16 = [((i * 0x9E3779B1) & 0xFFFFFFFF) for i in range(65536)]
    spread16 = [v - (1 << 32) if v >> 31 else v for v in spread16]
    seq = [rs(u) for u in range(TURN)] + [rc(u) for u in range(TURN)]
    for a in spread16:
        seq += [rs(a), rc(a)]
    seq += [re(x) for x in range(EXP2_FIRST, EXP2_END)]
    seq += [re(a) for a in spread16]
    print(f'determinism digest, fx section: {fnv(seq):016x}')

    nbytes = 4 * (len(t['sin_t']) + len(t['sin_d']) + len(t['cos_e'])) + len(t['sin_lo'])
    ebytes = 8 * (len(t['exp_h']) + len(t['exp_m']) + len(t['exp_l']))
    print(f'tables: sine {nbytes} bytes, exp2 {ebytes} bytes, {nbytes + ebytes} in all')

    files = {
        os.path.join(ROOT, 'src', 'fx', 'fx_tables.h'): render_tables(t),
        os.path.join(ROOT, 'test', 'fx', 'fx_expected.h'): render_expected(sin_blocks, cos_blocks, exp2_blocks),
    }
    stale = 0
    for path, text in files.items():
        rel = os.path.relpath(path, ROOT)
        if check_only:
            try:
                with open(path) as fh:
                    same = fh.read() == text
            except OSError:
                same = False
            print(f'{rel}: {"matches" if same else "DIFFERS"}')
            stale += not same
        else:
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, 'w') as fh:
                fh.write(text)
            print(f'wrote {rel}')
    if stale:
        sys.exit(1)


if __name__ == '__main__':
    main()
