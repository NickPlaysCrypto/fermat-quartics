"""Exact square classes and Hilbert symbols for the completions in this example."""

from functools import cache
from itertools import combinations, product

import sympy as sy

from prep import add,mul,sub,val
from tangents import p
def hilbert(a,b,q):
    m,x=a
    n,y=b
    return ((x-1)*(y-1)//4+m*((y*y-1)//8)+n*((x*x-1)//8))%2
from tangents import P, cones, tw


def prod(a, b, D):
    x, y = a
    z, t = b
    return x * z + D * y * t, x * t + y * z


def root(a, q, N):
    m = q**N
    a %= m
    h = val(a, q)
    assert h + 6 < N
    if h % 2:
        return None
    r = sy.sqrt_mod(a // q**h, m)
    if r is None:
        return None
    z = int(r) * q ** (h // 2)
    assert (z * z - a) % m == 0
    return z


# K=Q_2(sqrt(2)). The unit squares mod pi^5 are (1,0) and (3,2).
def unitrep(a, b):
    return min((a % 8, b % 4), ((3 * a + 4 * b) % 8, (2 * a + 3 * b) % 4))


def cls2(a, b):
    m = min(2 * val(a, 2), 1 + 2 * val(b, 2))
    if m % 2:
        a, b = b, a // 2
    return (m % 2, *unitrep(a >> (m // 2), b >> (m // 2)))


def dy_mul(x, y):
    h, a, b = x
    k, c, d = y
    return ((h + k) % 2, *unitrep(*prod((a, b), (c, d), 2)))


@cache
def dy_hilbert(x, y):
    if x[0] and y[0]:
        y = dy_mul(dy_mul(x, y), cls2(-1, 0))

    def squares(z):
        h, a, b = z
        c = prod((a, b), (0, 1), 2) if h else (a, b)
        return {
            (s % 8, t % 4, i % 2)
            for i, j in product(range(8), range(4))
            for s, t in [prod(c, prod((i, j), (i, j), 2), 2)]
        }

    for a, b, i in squares(x):
        for c, d, j in squares(y):
            for s, t, k in squares((0, 1, 0)):
                if (i or j or k) and (a + c - s) % 8 == 0 and (b + d - t) % 4 == 0:
                    assert (not x[0] and i) or (not y[0] and j) or k
                    return 0
    return 1


class Place:
    def __init__(self, q, r, D, s, j, N):
        self.q, self.r, self.D, self.s, self.j, self.N = q, r, D, s, j, N
        self.e = 2 if D == q else 1
        self.f = 2 if D not in (0, q) else 1

    def base(self, x):
        if isinstance(x, int):
            return x, 0
        a, b = x
        return (a + b * self.r, 0) if self.r is not None else (a, b)

    def ext(self, x):
        a, b = x
        u, v = self.base(a)
        w, z = prod(self.base(b), self.s, self.D)
        return u + w, v + z

    def order(self, x):
        a, b = x
        return min(self.e * val(a, self.q), self.e * val(b, self.q) + self.e - 1)

    def cls(self, x, precision=None):
        a, b = x
        q = self.q
        m = self.order(x)
        if precision is None:
            precision = self.e * self.N
        width = (2 * self.e + 1) if q == 2 else 1
        assert m + width <= min(precision, self.e * self.N)
        if q == 2 and self.e == 2:
            return cls2(a, b)
        if self.e == 2 and m % 2:
            a, b = b, a // q
        a //= q ** (m // self.e)
        b //= q ** (m // self.e)
        if q == 2:
            return m % 2, a % 8
        u = a if self.f == 1 else a * a - self.D * b * b
        assert u % q
        return m % 2, int(pow(u, (q - 1) // 2, q) != 1)

    def times(self, x, y):
        if self.q != 2:
            return x[0] ^ y[0], x[1] ^ y[1]
        if self.e == 1:
            return x[0] ^ y[0], x[1] * y[1] % 8
        return dy_mul(x, y)

    def bit(self, x, y):
        if self.q == 2:
            return hilbert(x, y, 2) if self.e == 1 else dy_hilbert(x, y)
        return (
            x[0] * y[1] + x[1] * y[0] + x[0] * y[0] * ((self.q**self.f - 1) // 2)
        ) % 2

    def tangent(self, pt, precision):
        a, b = 0, 0
        for x, l in zip(pt, cones[self.j][1], strict=True):
            u, v = prod(self.base(x), self.ext(l), self.D)
            a += u
            b += v
        return self.cls((a, b), precision * self.e // (2 if self.q == p else 1))


def places(q, r):
    N = 105 if q == 2 else 24
    m = q**N
    out = []
    if q == p:
        assert r is None
    else:
        assert (r * r - p) % (m * (2 if q == 2 else 1)) == 0
    for j, (B, *_) in enumerate(cones):
        a, b = B
        if q == p:
            s, t = int(sy.sqrt_mod(a, p)), 0
            for _ in range(32):
                s = (a - p * t * t + s * s) * pow(2 * s, -1, m) % m
                t = b * pow(2 * s, -1, m) % m
            assert (s * s + p * t * t - a) % m == 0 and (2 * s * t - b) % m == 0
            for z in [1, -1]:
                out.append(Place(q, r, p, (z * s, z * t), j, N))
        else:
            h = (a + b * r) % m
            s = root(h, q, N)
            if s is not None:
                for z in [1, -1]:
                    out.append(Place(q, r, 0, (z * s, 0), j, N-val(h,q)//2))
            elif q == 2:
                assert h % 2 == 0
                # Use the input root at one extra bit for the division.
                t = root((a + b * r) // 2, q, N)
                assert t is not None
                out.append(Place(q, r, 2, (0, t), j, N - 1))
            else:
                k=val(h,q)
                assert k%2==0 and k<8
                h//=q**k
                assert h % q and pow(h, (q - 1) // 2, q) == q - 1
                out.append(Place(q, r, h, (0, q**(k//2)), j, N-k))
    if q == 2:
        # Allow for precision lost when extracting the square roots.
        assert val(a + b * r, 2) < 20
        for loc in out:
            A, B = cones[loc.j][0]
            assert val(A + B * r, 2) < 20
            loc.N = 80
    return out


def certify(pt, ls):
    def order(a):
        return ls[0].order(ls[0].base(a)) // (ls[0].e if ls[0].r is not None else 1)

    assert min(map(order, pt)) == 0
    x, y, z, w0 = pt
    a, b = P(0, x, y)
    c, d = P(1, z, w0)
    n = min(order(sub(a, mul(tw, c))), order(sub(b, mul(tw, d))), min(l.N for l in ls))
    # Hensel with the best two columns of the Jacobian.
    cols = []
    for j, (s, t), f in [(0, (x, y), 1), (1, (z, w0), mul(-1, tw))]:
        from tangents import binary_forms

        u, w = binary_forms(j)
        cols.append([mul(f, add(mul(2, A, s), mul(B, t))) for A, B, C in (u, w)])
        cols.append([mul(f, add(mul(B, s), mul(2, C, t))) for A, B, C in (u, w)])
    h = min(
        order(sub(mul(a, d), mul(b, c))) for (a, b), (c, d) in combinations(cols, 2)
    )
    assert n > 2 * h
    return tuple(l.tangent(pt, n - h) for l in ls)
