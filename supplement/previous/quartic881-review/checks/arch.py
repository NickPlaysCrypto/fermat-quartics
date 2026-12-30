"""Verify real signs by integer enclosures and the second-block quadratic."""

from math import isqrt

from pencil import F, alpha, binary, blocks, dot, fields, mask9, p, planes, tw

scale = 2**196


class Interval:
    # Exact outward rounding in units of 2^-196
    def __init__(self, a, b):
        self.lo, self.hi = a, b
        assert a <= b

    def __add__(self, y):
        if isinstance(y, int):
            y = const(y)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + -y

    def __mul__(self, y):
        if isinstance(y, int):
            y = const(y)
        z = [a * b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Interval(min(z) // scale, -((-max(z)) // scale))

    __rmul__ = __mul__

    def sqrt(self):
        assert self.lo > 0
        return Interval(isqrt(self.lo * scale), isqrt(self.hi * scale) + 1)

    def sign(self):
        assert self.lo * self.hi > 0
        return int(self.hi < 0)


def const(x):
    return Interval(x * scale, x * scale)


def real(s, u=mask9):
    r = const(p).sqrt() * s

    def ev(x):
        return x.at(r)

    def split(j, z):
        x, y = z
        a = ev(x)
        b = ev(y) * ev(fields[j]).sqrt()
        return [a + b, a - b]

    A = tuple(e.sign() for j, Z in enumerate(alpha(u)) for e in split(j, Z))
    assert sum(A) % 2 == 0
    f, g = [[ev(c) for c in row] for row in blocks[0][:2]]
    h, k = [[ev(tw * c) for c in row] for row in blocks[1][:2]]
    samples = set()
    for i in range(1, 4097):
        x, y = const(i // 4 + 1) * (-1) ** i, const(1)
        if i % 4 >= 2:
            x, y = y, x
        a = binary(f, x, y)
        b = binary(g, x, y)
        L, M, N = [b * z - a * t for z, t in zip(h, k)]
        disc = M * M - 4 * L * N
        if disc.lo <= 0 or not L.lo * L.hi > 0:
            continue
        for t in (disc.sqrt(), -disc.sqrt()):
            z, w = t - M, 2 * L
            c = binary(h, z, w)
            if (a * c).lo <= 0:
                continue
            for e in ((a * c).sqrt(), -(a * c).sqrt()):
                P = [x * c, y * c, z * e, w * e]
                values = tuple(
                    dot(C, P).sign()
                    for j, R in enumerate(planes)
                    for C in zip(*(split(j, l) for l in R))
                )
                samples.add(values)
        if len(samples) >= 4:
            break
    assert len(samples) >= 4
    match = any(
        tuple(a ^ b ^ m for a, b in zip(A, S)) in samples
        for S in samples
        for m in [0, 1]
    )
    bits = {dot(A, x) % 2 for x in samples}
    return A, sorted(samples), match, bits


if __name__ == "__main__":
    for s in [-1, 1]:
        print(s, real(s))
        print(s, real(s, F(1)))
