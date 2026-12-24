"""The bounds of sine and arctangent in ivu_x87_certified.hxx, in exact rational arithmetic.

Reads the model's constants from third_party/softfloat, follows the roundings of the model and of the double arithmetic
through the same steps as the sources, and prints each bound in units of 2^-64 beside the one the header uses.
Exits with 1 when the header's is smaller. With --table it prints the header's arctangent table and constants.
"""
import re
import sys
from fractions import Fraction as Q
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
U, CHOP, D = Q(1, 2**64), Q(1, 2**66), Q(1, 2**53)  # nearest to 64 bits, cut to 67 bits, a double's rounding


def float128(high, low):
    exponent, bits = high >> 48 & 0x7fff, (high & (1 << 48) - 1 | 1 << 48) << 64 | low
    return (-1 if high >> 63 else 1) * Q(bits) * Q(2)**(exponent - 16383 - 112) if high << 1 & (1 << 64) - 1 else Q(0)


def constants(name):
    text = (ROOT / 'third_party/softfloat/cpu/fpu' / name).read_text()
    value = {n + s: int(v, 16) for n, s, v in re.findall(r'#define \w+?_(\w+)_(HI|LO) BX_CONST64\((\w+)\)', text)}
    single = {n[:-2]: float128(value[n], value[n[:-2] + 'LO']) for n in value if n.endswith('HI')}
    tables = {n: [int(v, 16) for v in re.findall(r'BX_CONST64\((\w+)\)', body)]
              for n, body in re.findall(r'Bit64u (\w+)\[\d+\] = \{(.*?)\};', text, re.S)}
    return single, tables


class Value:
    """The exact value is at most `size`, the computed one within `error` of it."""

    def __init__(self, size, error=0):
        self.size, self.error = abs(Q(size)), Q(error)

    def rounded(self, rounding):
        return Value(self.size, self.error + rounding * (self.size + self.error))


def mul(a, b, rounding):
    return Value(a.size * b.size, a.size * b.error + b.size * a.error + a.error * b.error).rounded(rounding)


def add(a, b, rounding):
    return Value(a.size + b.size, a.error + b.error).rounded(rounding)


def double_pair(x):
    high = float(x)
    low = float(x - Q(high))
    return high, low


def arctangent(x):  # 0 <= x <= 1/31: the series to 2^-200
    total, power, i = Q(0), x, 0
    while power > Q(1, 2**200):
        total += (-1)**i * power / (2 * i + 1)
        power, i = power * x * x, i + 1
    return Q(round(total * 2**190), 2**190)


# ---- sine for |r| < 1/4. Everything relative to r; all grows with r, so r = 1/4 is the worst.
def model_polynomial(c, r2):
    s = Value(r2).rounded(CHOP + 2 * U)                       # f128_mul_e67: one factor cut to 64 bits
    t = mul(s, s.rounded(2 * U), CHOP)
    k = [None] + [Value(x) for x in c]
    p = mul(s, add(mul(t, add(mul(t, k[5], CHOP), k[3], U), CHOP), k[1], U), CHOP)
    q = mul(t, add(mul(t, add(mul(t, k[6], CHOP), k[4], U), CHOP), k[2], U), CHOP)
    return add(p, q, U)


def double_polynomial(c, r2):
    """s * c1 as a pair, the rest of the polynomial in doubles; returns the low part's error."""
    s = Value(r2).rounded(D)                                  # the high part of the square, where it stands alone
    k = [None] + [Value(x, D * abs(x)) for x in c]
    tail = k[6]
    for i in (5, 4, 3, 2):
        tail = add(mul(s, tail, D), k[i], D)
    tail = mul(mul(s, s, D), tail, D)
    small = Value(6 * D * r2 * abs(c[0]), 8 * D * D * r2)     # the products' rests and low parts
    return add(tail, small, D)


def sine_bound(A):
    r2 = Q(1, 16)
    model = mul(Value(1), model_polynomial(A, r2), CHOP)
    ours = mul(Value(1, D), double_polynomial(A, r2), D)
    low = add(ours, Value(3 * D, 8 * D * D), 2 * D)           # the last two additions of the low part
    return (model.error + U * (1 + Q(1, 2**48)) * (1 + model.size) + low.error) / U


# ---- arctangent: both sides against the true value
def approximation(c, z):
    """max |(1 + c1 z^2 + ... ) - atan(z) / z| for 0 <= z <= z, by the Bernstein coefficients of the difference."""
    a = [Q(0)] + [(x - Q((-1)**(i + 1), 2 * i + 3)) * z**(2 * i + 2) for i, x in enumerate(c)]
    n = len(a) - 1
    return max(abs(sum(Q(comb(j, i), comb(n, i)) * a[i] for i in range(j + 1))) for j in range(n + 1)) + z**(2 * n + 2) / (2 * n + 3)


def arctangent_bound(single, table, truth, pi):
    A, B = [single[f'A{i}'] for i in range(1, 5)], [single[f'B{i}'] for i in range(1, 7)]
    worst = Q(0)                                              # the model's w = atan(v / u) before the closing add, relative to w
    # 32 v / u < 1.5: the long polynomial, relative to z
    z = Q(3, 64)
    c = Value(z * z).rounded(2 * CHOP + 3 * U)
    h = mul(c, c, CHOP)
    k = [None] + [Value(x) for x in B]
    p = add(mul(h, add(mul(h, k[5], CHOP), k[3], U), CHOP), k[1], CHOP)
    q = mul(add(mul(h, add(mul(h, k[6], CHOP), k[4], U), CHOP), k[2], CHOP), c, CHOP)
    g = mul(mul(Value(1), c, CHOP), add(p, q, U), CHOP)
    worst = (CHOP + g.error + approximation(B, z)) / (1 - z * z / 3) + CHOP
    # the table: absolute, for every k
    k = [None] + [Value(x) for x in A]
    for i in range(2, 33):
        ratio = (Q(i) - Q(1, 2)) / 32                         # the smallest v / u of this k
        z = Q(1, 2) / (32 + i * ratio)
        c = Value(z * z).rounded(8 * CHOP + 3 * U)
        h = mul(c, c, CHOP)
        p = add(k[1], mul(h, k[3], CHOP), CHOP)
        q = mul(c, add(k[2], mul(h, k[4], CHOP), U), CHOP)
        zz = Value(z).rounded(3 * CHOP + 4 * CHOP * CHOP)
        g = add(zz, mul(mul(zz, c, CHOP), add(p, q, U), CHOP), CHOP)
        w = truth[i] - z
        worst = max(worst, (g.error + z * approximation(A, z) + abs(table[i] - truth[i])) / w + CHOP)
    # ours: T(k) + z + z^3 (-1/3 + ...), |z| <= 1/64; relative to w >= 31/32 z for k = 0, T(k) - 1/64 otherwise
    z = Q(1, 64) * (1 + Q(1, 2**40))
    s = Value(z * z).rounded(4 * D)
    tail = Value(Q(1, 11), D / 11)
    for d in (9, 7, 5, 3):
        tail = add(mul(s, tail, D), Value(Q(1, d), D / d), D)
    cube = mul(mul(s, Value(z, 3 * D * z), D), tail, D)
    low = add(cube, Value(8 * D * z, 64 * D * D * z), D)
    ours = max((low.error + z**13 / 13) / (z * (1 - z * z / 3)),
               (low.error + z**13 / 13 + 8 * D * D + 4 * D * D) / (truth[1] - z))
    low_sum = 8 * D * D / Q(1, 32)                            # the low parts of T(k) and the constant, added in doubles
    constant = max(abs(single['PI'] - pi) / (pi - pi / 4), abs(single['PIBY2'] - pi / 2) / (pi / 4))
    return (worst + ours + low_sum + constant + U * (1 + Q(1, 2**48)) * (1 + 4 * U)) / U


def main():
    sincos, _ = constants('fsincos_constants.h')
    atan, tables = constants('fpatan_constants.h')
    A = [sincos[f'A{i}'] for i in range(1, 7)]
    truth = [Q(0)]
    for k in range(1, 33):
        truth.append(truth[-1] + arctangent(Q(32, 1024 + k * (k - 1))))
    pi = 4 * truth[32]
    table = [float128(h, l) for h, l in zip(tables['fpatan_atan_hi'], tables['fpatan_atan_lo'])]
    assert sum(map(Q, double_pair(A[0]))) == A[0]  # the two parts are the model's constant
    if '--table' in sys.argv:
        print(*map(repr, (*double_pair(A[0]), *map(float, A[1:]))))
        for x in truth + [pi / 2, pi]:
            print('{%s, %s},' % tuple(repr(v) for v in double_pair(x)))
        return 0
    header = (ROOT / 'ivp_utility/ivu_x87_certified.hxx').read_text()
    numbers = [float(x) for x in re.findall(r'-?\d[\d.e+-]*', re.search(r'angles\[35\]\[2\] = \{(.*?)\};', header, re.S).group(1))]
    failed = numbers != [part for x in truth + [pi / 2, pi] for part in double_pair(x)]
    failed |= ', '.join(repr(x) for x in (*double_pair(A[0]), *map(float, A[1:]))) not in re.sub(r'\s+', ' ', header)
    print('constants of the header', 'DIFFERENT' if failed else 'as derived')
    for name, bound in (('sine', sine_bound(A)), ('arctangent', arctangent_bound(atan, table, truth, pi))):
        used = re.search(r'\b%s_bound = ([\d.]+)' % name, header)
        print(f'{name:11s} derived {float(bound):.4f}  used {used.group(1) if used else "-"}')
        failed |= bool(used) and Q(used.group(1)) < bound
    return failed


if __name__ == '__main__':
    sys.exit(main())
