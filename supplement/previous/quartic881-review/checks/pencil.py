"""Check the geometry of the degree-four model from the proposed planes."""

import math
from dataclasses import dataclass
from itertools import product

import sympy as sp

if not __debug__:
    raise RuntimeError("assertions required")
p = 881


@dataclass(frozen=True)
class F:
    a: int
    b: int = 0

    def __add__(self, y):
        if isinstance(y, int):
            return F(self.a + y, self.b)
        return F(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return F(-self.a, -self.b)

    def __sub__(self, y):
        return self + -y

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, int):
            return F(self.a * y, self.b * y)
        return F(self.a * y.a + p * self.b * y.b, self.a * y.b + self.b * y.a)

    __rmul__ = __mul__

    def __pow__(self, k):
        assert k >= 0
        x = F(1)
        for _ in range(k):
            x *= self
        return x

    def __mod__(self, m):
        return F(self.a % m, self.b % m)

    def bar(self):
        return F(self.a, -self.b)

    def norm(self):
        return self.a**2 - p * self.b**2

    def at(self, z):
        return self.a + self.b * z

    def __bool__(self):
        return bool(self.a or self.b)


v = F(0, 1)
delta = 2 * v * (v + 9)
beta = 6946 - 142 * v
tw = 8810 - 300 * v
a, b = 2 * v * (v - 71), 64 * v
assert a * a + b * b == 4 * p * beta
fields = [1217 - 41 * v, 2434 - 82 * v]
# Form rows represent A*y^2+2*B*y*z+C*z^2+D*w^2.
rows = [(b, a, -b, 2 * delta), (a - b, -a - b, b - a, -beta)]
contacts = [(5 * v - 155, F(80), 8 * v - 192), (103 - 37 * v, 342 + 38 * v, 38 * v)]


def matrix(h):
    A, B, C, D = h
    return [[A, B, F(0)], [B, C, F(0)], [F(0), F(0), D]]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def polar(h, R):
    return [dot(row, R) for row in matrix(h)]


def param(j, s, t):
    R = contacts[j]
    h = rows[j]
    Z = [s, t, F(0)]
    d = dot(polar(h, Z), Z)
    e = 2 * dot(polar(h, R), Z)
    return [d * x - e * y for x, y in zip(R, Z, strict=True)]


def block(j):
    P, Q, R = [param(j, F(x), F(y)) for x, y in [(1, 0), (0, 1), (1, 1)]]
    return [(x, z - x - y, y) for x, y, z in zip(P, Q, R, strict=True)]


blocks = [block(i) for i in range(2)]


def binary(c, x, y):
    return c[0] * x * x + c[1] * x * y + c[2] * y * y


# Values on 1,v,rho,v*rho, taken as untrusted hyperplanes.
raw = [
    [
        (525498880, 16697856, 1591861280, 53744928),
        (165557520, -9783408, 1582725310, 53032814),
        (72084160040, 267690088, 143811729163, 4819241795),
        (-14264707976, 1411566392, 128285067977, 4400264625),
    ],
    [
        (10543808, -232576, -8958008, -313752),
        (1874768, -32528, 1288903, 58767),
        (-156543128, -3347800, 518306396, 15332924),
        (2354560600, -88952808, 319040935, 11882047),
    ],
]
planes = [[(F(x, y), F(z, t)) for x, y, z, t in row] for row in raw]


def coefficients(u):
    return [
        (u * (7272 + 245 * v) * (30 + v), -6312 - 104 * v, 18891 + 643 * v),
        ((7272 + 245 * v) * (653 + 22 * v), -1578 + 138 * v, 3679 + 121 * v),
    ]


mask9 = -89 - 3 * v


def alpha(u):
    return [(d * x, d * y) for d, x, y in coefficients(u)]


def nrel(z, D):
    return z[0] ** 2 - D * z[1] ** 2


def factors(x):
    n = abs(x.norm())
    assert n
    return set(sp.factorint(n))


def pencil(j, L, twist=tw):
    # Test restriction to the plane by elimination in the quotient ring.
    # There is no use of the cone point or its claimed polar formula.
    B = fields[j]

    def plus(x, y):
        return x[0] + y[0], x[1] + y[1]

    def mul(x, y):
        return x[0] * y[0] + B * x[1] * y[1], x[0] * y[1] + x[1] * y[0]

    def scale(x, c):
        return x[0] * c, x[1] * c

    def sub(x, y):
        return plus(x, scale(y, -1))

    # The j-th singular binary block is a square and its kernel lies on L.
    # Thus lambda=-L[2j+1]/L[2j]. Include lambda only after testing the root.
    den = L[2 * j]
    num = scale(L[2 * j + 1], -1)
    A, C, D, _ = rows[j]
    zero = (F(0), F(0))
    assert (
        plus(
            plus(scale(mul(num, num), A), scale(mul(num, den), 2 * C)),
            scale(mul(den, den), D),
        )
        == zero
    )
    assert nrel(den, B) and nrel(num, B)
    M = [[zero] * 4 for _ in range(4)]
    for i in range(2):
        T = 1 if i == 0 else -twist
        u, w, z = [
            scale(sub(scale(den, h), scale(num, k)), T) for h, k in zip(*blocks[i][:2])
        ]
        assert (mul(w, w) == scale(mul(u, z), 4)) == (j == i)
        M[2 * i][2 * i] = scale(u, 2)
        M[2 * i][2 * i + 1] = M[2 * i + 1][2 * i] = w
        M[2 * i + 1][2 * i + 1] = scale(z, 2)
    # Substitute x0= -sum_{k>0} Lk*xk/L0, and require matrix rank 1.
    assert nrel(L[0], B)

    def restriction(r, s):
        return sub(
            plus(mul(M[r][s], mul(L[0], L[0])), mul(M[0][0], mul(L[r], L[s]))),
            mul(L[0], plus(mul(M[r][0], L[s]), mul(M[0][s], L[r]))),
        )

    R = [[restriction(r, s) for r in range(1, 4)] for s in range(1, 4)]
    assert any(t != zero for row in R for t in row)
    for i, k, s, t in product(range(3), repeat=4):
        assert mul(R[i][s], R[k][t]) == mul(R[i][t], R[k][s])


def support():
    S = {2, p}

    def resultant(f, g):
        return (f[0] * g[2] - f[2] * g[0]) ** 2 - (f[0] * g[1] - f[1] * g[0]) * (
            f[1] * g[2] - f[2] * g[1]
        )

    def disc(f):
        return f[1] ** 2 - 4 * f[0] * f[2]

    singular = []
    for j in range(2):
        h = rows[j]
        R = contacts[j]
        assert not dot(polar(h, R), R)
        assert math.isqrt(fields[j].norm()) ** 2 != fields[j].norm()
        # determinant of pencil block from its values at lambda=0,1,infinity.
        P, Q = blocks[j][:2]
        C = disc(P), disc([a - b for a, b in zip(P, Q)]) - disc(P) - disc(Q), disc(Q)
        for x, y in zip(C, [h[2], 2 * h[1], h[0]]):
            assert x * h[2] == y * C[0]
        singular.append(C)
        for z in [disc(C), resultant(P, Q), h[3], R[2], fields[j], tw]:
            S |= factors(z)
        pencil(j, planes[j])
        g = math.gcd(*(nrel(l, fields[j]).norm() for l in planes[j]))
        S |= set(sp.factorint(g))
    S |= factors(resultant(*singular))
    N = [nrel(x, B) for x, B in zip(alpha(mask9), fields)]
    t = (
        4
        * coefficients(mask9)[0][0]
        * coefficients(mask9)[1][0]
        * (-2155904 + 98944 * v)
    )
    assert N[0] * N[1] == t * t and t
    for x in N:
        S |= factors(x)
    # Exact contact and parametrization tests at five directions determine
    # every coefficient of the resulting degree-four binary forms.
    for j in (0, 1):
        for k in range(5):
            P = param(j, F(k), F(1))
            assert not dot(polar(rows[j], P), P)
            assert (
                dot(polar(rows[j], contacts[j]), P)
                == -2 * dot(polar(rows[j], contacts[j]), [k, 1, 0]) ** 2
            )
        try:
            pencil(j, planes[j], -tw)
        except AssertionError:
            pass
        else:
            raise AssertionError("accepted wrong twist")
        bad = planes[j].copy()
        u, w = bad[2 - 2 * j]
        bad[2 - 2 * j] = (u + 1, w)
        try:
            pencil(j, bad)
        except AssertionError:
            pass
        else:
            raise AssertionError("accepted bad plane")
    return sorted(map(int, S))


if __name__ == "__main__":
    print(support())
