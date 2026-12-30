"""Independent route to the higher dyadic contributions. Run python3 -B reciprocity.py 3 or 5.

Uses the packet's plane coefficients, Hensel checks, embeddings and real
evaluations. No calls to its local Hilbert routines. For each dyadic place of
F we approximate the first witness separately, using a square at the other.
"""
import json
import math
import os
import sys
from pathlib import Path
from functools import cache

import sympy as sy

assert __debug__ and sys.argv[1] in ("3", "5")
folder = Path(__file__).resolve().parent / "rank"
os.chdir(folder)
sys.path.insert(0, str(folder))
from tangents import cones, p, v
from prep import sign, add, sub, mul, at, val, norm
from places import places, certify
from real_places import infinity

data = json.loads(Path(f"witnesses{p}.json").read_text())
dyads = [r for q, r, pts in data if q == 2]
assert len(dyads) == 2 and val(dyads[0]-dyads[1]) == 1


def alpha(j):
    return tuple(mul(u, v if j == 0 else 1) for u in cones[j][2])


def relative(j, x):
    a, b = x
    return sub(mul(a, a), mul(cones[j][0], b, b))


def linear(j, pt):
    return tuple(add(*(mul(h[k], x) for h, x in zip(cones[j][1], pt, strict=True)))
                 for k in range(2))


def odd_data(loc, x):
    """Normalized valuation and residue of unit (residue norm if quadratic)."""
    q = loc.q
    assert q > 2
    a, b = loc.ext(x)
    if q == p:
        assert loc.D == p
        n = min(2*val(a, p), 1+2*val(b, p))
        u = (b if n % 2 else a) // p**(n//2)
        f = 1
    else:
        n = min(val(a, q), val(b, q))
        if loc.D == 0:
            assert b == 0
            u, f = a//q**n, 1
        else:
            assert pow(loc.D, (q-1)//2, q) == q-1
            u, f = (a*a-loc.D*b*b)//q**(2*n), 2
    assert n < loc.N and u % q
    return n, u % q, f


def tame(loc, x, y):
    q = loc.q
    m, u, f = odd_data(loc, x)
    n, w, g = odd_data(loc, y)
    assert f == g
    residue = pow(-1, m*n*f, q)*pow(u, n, q)*pow(w, -m, q) % q
    return int(pow(residue, (q-1)//2, q) == q-1)


def real_sign(j, x, s, z):
    assert sign(cones[j][0], s) > 0
    n = sign(relative(j, x), s)
    assert n
    return sign(x[0], s) if n > 0 else z*sign(x[1], s)


@cache
def odd_places(q):
    if q == p:
        return places(q, None)
    roots = [int(x) for x in sy.sqrt_mod(p, q**24, all_roots=True)]
    assert len(roots) == 2 and (roots[0]-roots[1]) % q
    return [l for r in roots for l in places(q, r)]


def interpolate(r, other, x, y, width):
    # Integral interpolation at v=r,other to the stipulated absolute precision.
    m = 1 << width
    assert (x-y) % 2 == 0
    b = ((x-y)//2 * pow((r-other)//2, -1, m//2)) % (m//2)
    a = (y-other*b) % m
    assert (a+r*b-x) % m == 0 and (a+other*b-y) % m == 0
    return a, b


def via_product(j, r, L, width):
    other, = [s for s in dyads if s != r]
    m = 1 << width
    # L is the packet tangent evaluated at an approximate local point.
    # Use 4 at the second place to get compatible parities.
    gam = tuple(interpolate(r, other, at(u, r), 4 if i == 0 else 0, width)
                for i, u in enumerate(L))
    for s in dyads:
        for loc in places(2, s):
            if loc.j == j:
                x = L if r == s else ((4, 0), (0, 0))
                h = loc.order(loc.ext(x))
                assert width <= loc.N and width*loc.e > h+2*loc.e
    A = alpha(j)
    # Only accept representatives whose auxiliary primes split in F or ramify at p.
    # Keep primes below 2^64 for the deterministic primality test.
    for shift in (range(100) if width == 22 else range(-1, -101, -1)):
        y = (add(gam[0], shift*m), gam[1])
        N = abs(norm(relative(j, A))*norm(relative(j, y)))
        if not N:
            continue
        fac = {int(q): int(i) for q, i in sy.factorint(N).items()}
        assert N == math.prod(q**i for q, i in fac.items())
        if any(q >= 2**64 or (q not in (2, p) and pow(p, (q-1)//2, q) != 1)
               for q in fac):
            continue
        assert all(sy.isprime(q) for q in fac)
        break
    else:
        raise RuntimeError("no suitable representative")
    nonzero = []
    for q in sorted(set(fac)-{2}):
        ord_norm = 0
        for i, l in enumerate(odd_places(q)):
            if l.j != j:
                continue
            for x in (A, y):
                h, _, f = odd_data(l, x)
                ord_norm += h*f
            if tame(l, A, y):
                nonzero.append([q, i])
        assert ord_norm == fac[q]
    for s in (-1, 1):
        for z in (-1, 1):
            if real_sign(j, A, s, z) < 0 and real_sign(j, y, s, z) < 0:
                nonzero.append(["real", s, z])
    return dict(gamma=y, width=width, norm_factors=fac,
                nonzero_elsewhere=nonzero, bit=len(nonzero) % 2)


def run():
    bits = {"R"+str(s): infinity(s)(v) for s in [-1, 1]}
    assert set(bits.values()) <= {0, 1}
    trials = {}
    for q, r, pts in data:
        label = str(q)+"."+str(r % (256 if q == 2 else q) if r else 0)
        ls = places(q, r)
        pt = list(map(tuple, pts[0]))
        certify(pt, ls)
        if q == 2:
            results = [[via_product(j, r, linear(j, pt), w) for w in (22, 23)]
                       for j in range(2)]
            assert all(a["bit"] == b["bit"] and a["gamma"] != b["gamma"]
                       for a, b in results)
            trials[label] = results
            bits[label] = sum(row[0]["bit"] for row in results) % 2
        else:
            bits[label] = sum(tame(l, alpha(l.j), linear(l.j, pt)) for l in ls) % 2
    expected = {4177: {"2.9", "19.4", "4177.0"},
                4721: {"5.4", "5.1", "131.23", "131.108", "4721.0"}}
    assert {k for k, h in bits.items() if h} == expected[p]
    assert sum(bits.values()) % 2 == 1
    return dict(p=p, twice_local_invariants=bits, trials=trials)


print(json.dumps(run(), indent=2))
