"""Real X witnesses. All sign tests use rational enclosing intervals."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

from tangents import p
from tangents import H, T, binary_forms, cones, tw


class I:
    def __init__(self, a, b=None):
        self.a, self.b = Q(a), Q(a if b is None else b)
        assert self.a <= self.b

    def __add__(self, x):
        x = iv(x)
        return I(self.a + x.a, self.b + x.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, x):
        return self + -x

    def __mul__(self, x):
        x = iv(x)
        t = [a * b for a in (self.a, self.b) for b in (x.a, x.b)]
        return I(min(t), max(t))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = iv(x)
        assert x.a * x.b > 0
        return self * I(1 / x.b, 1 / x.a)

    def sqrt(self):
        assert self.a > 0
        d = 2**180
        return I(Q(isqrt(int(self.a * d * d)), d), Q(isqrt(int(self.b * d * d)) + 1, d))

    def bit(self):
        assert self.a * self.b > 0
        return int(self.a < 0)


def iv(x):
    return x if isinstance(x, I) else I(x)


def infinity(sign):
    v = sign * I(p).sqrt()

    def b(x):
        return I(x) if isinstance(x, int) else x[0] + v * x[1]

    def ext(j, z, x):
        return b(x[0]) + z * b(cones[j][0]).sqrt() * b(x[1])

    def dots(pt):
        return tuple(
            sum(a * ext(j, z, x) for a, x in zip(pt, cones[j][1], strict=True)).bit()
            for j, z in product(range(2), [1, -1])
        )

    def second(i, d):
        x, y = d
        a, h, c = binary_forms(i)[1]
        return b(a) * x * x + b(h) * x * y + b(c) * y * y

    out = set()
    y, z = (sign if p==4177 else (-1 if sign>0 else 0), 1)
    for sig in product([1, -1], repeat=3):
        dirs = []
        for i, ((a, h, c, d), (Y, Z, W)) in enumerate(zip(H, T, strict=True)):
            w = (-(b(a) * y * y + b(h) * y * z + b(c) * z * z) / b(d)).sqrt() * sig[i]
            dirs.append((b(W) * y - b(Y) * w, b(W) * z - b(Z) * w))
        # Each parameter maps to a nonzero multiple of (y,z), with z=1.
        ratio = (second(0, dirs[0]) / (b(tw) * second(1, dirs[1]))).sqrt() * sig[-1]
        out.add(dots([*dirs[0], *(ratio * t for t in dirs[1])]))
    out.update([tuple(1-i for i in t) for t in out])
    assert len(out) in (2,4)
    a = tuple(ext(j, z, cones[j][2]).bit() for j, z in product(range(2), [1, -1]))

    def evaluation(u):
        al = tuple(x ^ int(i < 2 and b(u).bit()) for i, x in enumerate(a))
        assert sum(al) % 2 == 0
        if not any(tuple(x ^ y for x, y in zip(d, al)) in out for d in out):
            return None
        vals = {sum(x * y for x, y in zip(al, t)) % 2 for t in out}
        assert len(vals) == 1
        return vals.pop()

    return evaluation
