"""Check the mixed obstruction using only integer and rational arithmetic."""

import json
from itertools import product
from pathlib import Path

from places import certify, cls2, dy_hilbert, dy_mul, places
from real_places import infinity
from replay import mul, norm, p, primes, sub, v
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
        assert all(not u[0] for u in a)
    tables = [certify(list(map(tuple, pt)), ls) for pt in P]
    assert len(P) >= 3 and len({str(x) for x in P}) == len(P)
    dif = {times(tables[0], u) for u in tables}
    if q in (2, p):
        for y in [-1, 2, 5] if q == 2 else [v, 3]:
            dif.update([times(k, base(y)) for k in dif])

    def evaluation(u):
        b = times(a, base(u, True))
        if q in (2, p) and b not in dif:
            return None
        if q not in (2, p):
            assert all(not x[0] for x in b)
        assert all(match(b, base(y)) == 0 for y in [-1, 2, 3, 5, v])
        vals = {match(b, t) for t in tables}
        assert len(vals) == 1
        return vals.pop()

    return evaluation


def compute():
    data = json.loads(Path(__file__).with_name("witnesses.json").read_text())
    S = needed()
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
    units = [-1, (106316171432, 3581882825), 2, (89, 3), v]
    assert [norm(t) for t in units] == [1, -1, 4, -8, -p]
    for m in range(32):
        u = (1, 0)
        for i, t in enumerate(units):
            if m >> i & 1:
                u = mul(u, t)
        bits = [test(u) for test in checks]
        if None in bits:
            continue
        good[m] = [tag for tag, h in zip(tags, bits, strict=True) if h]
        assert sum(bits) % 2 == 1
    assert set(good) == {3, 7, 9, 13, 17, 21, 27, 31}
    return good, len(data), sum(len(P) for q, r, P in data)


def run():
    dyadic_check()
    good, n, count = compute()
    assert good[9] == ["2.103", "2.153", "5.4", "19.11", "881.0"]
    print(
        "Verified",
        count,
        "finite X witnesses at",
        n,
        "places and both real places.",
    )
    print("Masks with local witnesses and places contributing 1/2:", good)
    # A different section of a cone changes individual local invariants.
    for j, k in product([0, 1], [1, 2]):
        row, old = solutions[j][k], cones[j]
        try:
            solutions[j][k] = [-x for x in row]
            cones[j] = make(j)
            other, _, _ = compute()
            assert all(len(other[m]) % 2 == len(good[m]) % 2 for m in good)
            print("Changed cone", j, "coordinate", k, "mask 9 contributions", other[9])
        finally:
            solutions[j][k], cones[j] = row, old
    print("Mixed sum = 1/2. Mask 9 uses -(89+3v).")


if __name__ == "__main__":
    run()
