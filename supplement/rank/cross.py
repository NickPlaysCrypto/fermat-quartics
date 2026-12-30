"""Check the mixed obstruction using only integer and rational arithmetic."""

import json
from itertools import product
from pathlib import Path

from places import certify, cls2, dy_hilbert, dy_mul, places
from real_places import infinity
from tangents import mul, norm, p, primes, sub, v
import prep, sympy as sy
from tangents import H, T, binary_forms, cones, make, solutions, tw


def needed():
    def res(f, g):
        a, b, c = f
        u, v, w = g
        t = sub(mul(a, w), mul(c, u))
        return sub(mul(t, t), mul(sub(mul(a, v), mul(b, u)), sub(mul(b, w), mul(c, v))))

    S = {2, p} | primes(norm(tw)) | primes(norm(res(H[0][:3], H[1][:3])))
    for i, (B, L, (a, b), content) in enumerate(cones):
        A, C, D, U = H[i]
        S |= primes(norm(mul(U, sub(mul(C, C), mul(4, A, D)), T[i][2])))
        S |= primes(norm(res(*binary_forms(i))))
        S |= primes(norm(B)) | content | primes(norm(sub(mul(a, a), mul(B, b, b))))
    return S


def dyadic_check():
    # Independent norm test via x^2 - a*y^2 over Q2(sqrt(2)).
    # For each nonsquare a, exhibiting 8 classes fills the norm subgroup.
    cs = {cls2(i, j) for i in range(8) for j in range(8) if i % 2 or j % 2}
    assert len(cs) == 16

    def sq(i, j):
        return i * i + 2 * j * j, 2 * i * j

    squares = {sq(i, j) for i, j in product(range(8), range(4))}
    for t in cs:
        h, a, b = t
        if h:
            a, b = 2 * b, a
        norms = set()
        for (u, w), (s, r) in product(squares, repeat=2):
            x, y = u - a * s - 2 * b * r, w - a * r - b * s
            if x or y:
                norms.add(cls2(x, y))
        assert len(norms) == (16 if t == (0, 1, 0) else 8)
        assert norms == {z for z in cs if not dy_hilbert(t, z)}
        for z in cs:
            assert dy_hilbert(t, z) == dy_hilbert(z, t)
            for w in cs:
                assert dy_hilbert(t, dy_mul(z, w)) == dy_hilbert(t, z) ^ dy_hilbert(
                    t, w
                )


def evaluate(q, r, P):
    ls = places(q, r)

    def times(x, y):
        return tuple(l.times(a, b) for l, a, b in zip(ls, x, y, strict=True))

    def match(a, b):
        return sum(l.bit(x, y) for l, x, y in zip(ls, a, b, strict=True)) % 2

    def base(c, first=False):
        return tuple(l.cls(l.base(1 if l.j and first else c)) for l in ls)

    a = tuple(l.cls(l.ext(cones[l.j][2])) for l in ls)
    if q not in [2, p]:
        assert len({u[0] for u in a})==1
    tables = [certify(list(map(tuple, pt)), ls) for pt in P]
    assert len(P) >= 3 and len({str(x) for x in P}) == len(P)
    dif = {times(tables[0], u) for u in tables}
    if q in (2, p):
        for y in [-1, 2, 5] if q == 2 else [v, int(sy.primitive_root(p))]:
            dif.update([times(k, base(y)) for k in dif])

    def evaluation(u):
        b = times(a, base(u, True))
        if q in (2, p) and b not in dif:
            return None
        if q not in (2, p):
            assert len({x[0] for x in b})==1
        assert all(match(b, base(y)) == 0 for y in [-1, 2, 3, 5, v])
        vals = {match(b, t) for t in tables}
        assert len(vals) == 1
        return vals.pop()

    return evaluation


def compute():
    data = json.loads(Path(__file__).with_name(f"witnesses{p}.json").read_text())
    S = needed()
    if not S <= {q for q,r,P in data}:
        data+=json.loads(Path(__file__).with_name(f"extra{p}.json").read_text())
    assert S <= {q for q, r, P in data}
    for q in {q for q, r, P in data}:
        rs = [r for l, r, P in data if l == q]
        if q == p:
            assert rs == [None]
        else:
            assert len(rs) == 2 and (rs[0] - rs[1]) % (4 if q == 2 else q)
    tags = ["R-", "R+"] + [
        str(q) + "." + str(r % (256 if q == 2 else q) if r else 0) for q, r, P in data
    ]
    checks = [infinity(i) for i in [-1, 1]] + [evaluate(*a) for a in data]
    good = {}
    units = [-1,prep.U,2,prep.K,v]
    for m in range(32):
        u=mul(*[t for i,t in enumerate(units) if m>>i&1])
        bits=[test(u) for test in checks]
        if None not in bits:
            good[m]=[tag for tag,h in zip(tags,bits,strict=True) if h]
    return good,len(data),sum(len(P) for q,r,P in data)
if __name__=='__main__':
    dyadic_check()
    print(p,needed(),compute())
