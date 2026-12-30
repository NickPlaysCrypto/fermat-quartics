"""Construct the four polars on the degree-four model of X."""

import json
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path

from replay import add, conj, e, elt, mul, norm, primes, quadrics, sub, twists, v

H = quadrics("Z")
T = [
    [tuple(x) for x in row]
    for row in json.loads(Path(__file__).with_name("points.json").read_text())["Z"][
        "contacts"
    ]
]
tw = twists["Z"]


def div(a, b):
    return mul(a, conj(b), Q(1, norm(b)))


def binary_forms(j):
    y, z, _ = T[j]
    b, h, _, _ = H[j]
    return [
        [sub(mul(-1, b, y), mul(h, z)), mul(2, b, z), mul(-1, b, y)],
        [mul(b, z), mul(-2, b, y), sub(mul(b, z), mul(h, y))],
    ]


def P(j, x, y):
    return [
        add(mul(a, x, x), mul(b, x, y), mul(c, y, y)) for a, b, c in binary_forms(j)
    ]


def flat(a):
    return [t for u in a for t in u]


# Integer projective coordinates (U,V,W) on each rank-three cone.
solutions = [
    [
        [-140476944739840, -6537519562240, -825302050346560, -27884115449920],
        [39293798160, 1790403440, 238518363140, 8029698300],
        [10264531, 357765, -4621726, -155672],
    ],
    [
        [-1087408291840, 83646791680, -7528211251200, -250940375040],
        [-1324121856, 4577024, 143553664, 5245824],
        [271322, 8982, 303507, 10229],
    ],
]


def ext(x):
    return x if isinstance(x, tuple) and isinstance(x[0], tuple) else (elt(x), elt(0))


def plus(x, y, *rest):
    a, b = ext(x)
    c, d = ext(y)
    t = (add(a, c), add(b, d))
    return plus(t, *rest) if rest else t


def neg(x):
    return tuple(mul(-1, t) for t in ext(x))


def make(j):
    i = 1 - j
    B = mul(1 + j, (1217, -41))

    def times(x, y, *rest):
        a, b = ext(x)
        c, d = ext(y)
        t = (add(mul(a, c), mul(b, d, B)), add(mul(b, c), mul(a, d)))
        return times(t, *rest) if rest else t

    def nu(x):
        a, b = ext(x)
        return sub(mul(a, a), mul(B, b, b))

    b, h, _, _ = H[j]
    lam = (
        div(mul(-1, h), mul(2, b)),
        div(mul((2600, -88), 4, v), mul(B if j == 0 else (1217, -41), 2, b)),
    )

    def q(a):
        b, h, c, _ = H[a]
        return plus(times(b, lam, lam), times(h, lam), c)

    def coeffs(a):
        y, z = binary_forms(a)
        return [plus(t, neg(times(lam, u))) for t, u in zip(y, z)]

    assert q(j) == ext(0)
    c0, m0, n0 = coeffs(j)
    assert m0 == times(-2, lam, c0) and n0 == times(c0, lam, lam)
    C, m, t = coeffs(i)
    d = times(-1, H[i][3], q(i))
    n = times(tw, C, c0)
    w = T[i][2]
    half = times(m, Q(1, 2))
    assert times(C, t) == plus(times(half, half), neg(times(d, w, w)))
    u0, v0, w0 = [(tuple(x[:2]), tuple(x[2:])) for x in solutions[j]]
    assert times(u0, u0) == plus(times(d, v0, v0), times(n, w0, w0))
    # U=C*s_i + half*t_i, V=w*t_i. W=(s_j-lambda*t_j)/(tw if j==0 else 1).
    L = [None] * 4
    L[2 * i] = times(u0, C)
    L[2 * i + 1] = plus(times(u0, half), neg(times(d, v0, w)))
    L[2 * j] = times(-1, n, w0, div(1, tw) if j == 0 else 1)
    L[2 * j + 1] = times(-1, L[2 * j], lam)
    den = lcm(*(x.denominator for a in L for x in flat(a)))
    num = gcd(*(int(den * x) for a in L for x in flat(a)))

    def integral(z):
        a, b = times(z, Q(den, num))
        assert all(t.denominator == 1 for t in (*a, *b))
        return (tuple(map(int, a)), tuple(map(int, b)))

    L = [integral(a) for a in L]
    alpha = [((-6312, -104), (18891, 643)), ((-1578, 138), (3679, 121))][j]
    assert nu(alpha) == mul(16 if j == 0 else 1, (-2155904, 98944))
    assert mul((-2155904, 98944), e) == mul((13152, -352), (13152, -352))
    # Cancel all odd valuations above 5, 19, 41, before changing by S-units.
    base = mul((7272, 245), [(30, 1), (653, 22)][j])
    alpha = times(alpha, base)
    content = gcd(*(int(norm(nu(t))) for t in L))
    return B, L, alpha, primes(content)


cones = [make(j) for j in range(2)]
if __name__ == "__main__":
    for B, L, alpha, S in cones:
        print(B, L, alpha, S)
