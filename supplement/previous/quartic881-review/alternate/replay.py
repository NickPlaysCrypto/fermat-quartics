"""Exact certificates for the two isogeny lifts. No elliptic curve package."""

import json
import math
from pathlib import Path

import sympy as sy

if not __debug__:
    raise RuntimeError("Run without -O")
p = 881


def elt(r):
    if isinstance(r, tuple):
        return r
    return (r, 0)


def conj(x):
    a, b = elt(x)
    return (a, -b)


def mul(x, y, *rest):
    a, b = elt(x)
    c, d = elt(y)
    t = (a * c + p * b * d, a * d + b * c)
    return mul(t, *rest) if rest else t


def add(x, y, *rest):
    a, b = elt(x)
    c, d = elt(y)
    t = (a + c, b + d)
    return add(t, *rest) if rest else t


def sub(x, y):
    return add(x, mul(y, -1))


def norm(x):
    return mul(x, conj(x))[0]


v = (0, 1)
delta = (1762, 18)
e = (-50, 2)
k = (178, -6)
beta = (6946, -142)
twists = {"E": -1, "Z": (8810, -300)}
inputs = {
    "E": (1, e, 0, e),
    "V": (1, v, 0, v),
    "K": (1, k, 0, k),
    "Z": (beta, mul(2, v, (-71, 1)), mul(64, v), mul(2, v)),
}


def quadrics(name):
    d, a, b, m = inputs[name]
    assert add(mul(a, a), mul(b, b)) == mul(d, m, m)
    return [
        (b, mul(2, a), mul(-1, b), mul(2, delta)),
        (sub(a, b), mul(-2, add(a, b)), sub(b, a), mul(-1, d)),
    ]


def binary(H, y, z):
    a, b, c, _ = H
    return add(mul(a, y, y), mul(b, y, z), mul(c, z, z))


def tangents(hs, contacts):
    out = []
    for h, pt in zip(hs, contacts, strict=True):
        a, b, c, d = h
        y, z, s = map(tuple, pt)
        assert add(binary(h, y, z), mul(d, s, s)) == (0, 0)
        out.append(
            [add(mul(2, a, y), mul(b, z)), add(mul(b, y), mul(2, c, z)), mul(2, d, s)]
        )
    return out


def val(x, q):
    if not x:
        return 10**6
    n = 0
    while x % q == 0:
        x //= q
        n += 1
    return n


def residue(t, q, r):
    a, b = elt(t)
    if q == p:
        n = min(2 * val(a, p), 1 + 2 * val(b, p))
        return (n, 0 if n >= 10**6 else ((b if n % 2 else a) // p ** (n // 2)) % p)
    # r represents one split place. Account for the lost bit at 2.
    prec = 39 if q == 2 else 13
    value = (a + b * r) % q**prec
    n = min(val(value, q), prec)
    return (n, (value // q**n) % (8 if q == 2 else q))


def hilbert(a, b, q):
    m, x = a
    n, y = b
    if q == 2:
        return (
            (x - 1) * (y - 1) // 4 + m * ((y * y - 1) // 8) + n * ((x * x - 1) // 8)
        ) % 2
    return (
        n * (pow(x, (q - 1) // 2, q) != 1)
        + m * (pow(y, (q - 1) // 2, q) != 1)
        + m * n * ((q - 1) // 2)
    ) % 2


def finite(name, q, r, pt, hs, ls):
    def data(t):
        return residue(t, q, r)

    y, z, t, u = map(tuple, pt)
    L = []
    for w, h, l in zip((t, u), hs, ls, strict=True):
        n = data(add(binary(h, y, z), mul(h[3], w, w)))[0]
        j = data(mul(2, h[3], w))[0]
        polar = add(mul(l[0], y), mul(l[1], z), mul(l[2], w))
        assert n > 2 * j and n - j >= data(polar)[0] + (3 if q == 2 else 1)
        L.append(polar)
    product = mul(*L)

    def certain(a):
        n, b = data(a)
        if r is not None:
            assert n + (3 if q == 2 else 1) <= (39 if q == 2 else 13)
        assert b != 0
        return n, b

    if name in twists:
        n, b = certain(mul(product, twists[name]))
        assert n % 2 == 0 and (b == 1 if q == 2 else pow(b, (q - 1) // 2, q) == 1)
    return tuple(hilbert(certain(product), certain(c), q) for c in [e, v, k])


def sign(t, s):
    a, b = elt(t)
    b *= s
    if a * b >= 0:
        return (a + b > 0) - (a + b < 0)
    return (1 if a > 0 else -1) * (1 if a * a > p * b * b else -1)


def real(name, s, pt, hs, ls):
    y, z = pt
    result = 1
    for h, l in zip(hs, ls, strict=True):
        # w^2=-f/d. Determine sign(A+B*w) at the positive root.
        f = binary(h, y, z)
        d = h[3]
        assert sign(f, s) * sign(d, s) == -1
        A = add(mul(l[0], y), mul(l[1], z))
        B = l[2]
        a, b = sign(A, s), sign(B, s)
        if a * b >= 0:
            factor = (a + b > 0) - (a + b < 0)
        else:
            factor = a * sign(add(mul(A, A, d), mul(B, B, f)), s) * sign(d, s)
        assert factor
        result *= factor
    if name in twists:
        assert result * sign(twists[name], s) > 0
    return tuple(int(result < 0 and sign(c, s) < 0) for c in [e, v, k])


def primes(a):
    assert a
    return set(sy.factorint(abs(a)))


def check(name, record):
    hs = quadrics(name)
    ls = tangents(hs, record["contacts"])
    # Outside these primes the base and covers have good reduction and
    # each polar is the tangent at a primitive integral point of a smooth conic.
    S = (
        {2, p}
        | primes(norm(delta))
        | primes(norm(inputs[name][0]))
        | primes(norm(inputs[name][3]))
    )
    if name in twists:
        S |= primes(norm(twists[name]))
    for h, pt in zip(hs, record["contacts"], strict=True):
        a, b, c, d = h
        S |= primes(norm(mul(d, sub(mul(4, a, c), mul(b, b)))))
        S |= primes(math.gcd(*(norm(tuple(x)) for x in pt)))
    samples = record["finite"]
    assert {q for q, r, points in samples} == S
    for q in S:
        places = [r for l, r, _ in samples if l == q]
        if q == p:
            assert places == [None]
        else:
            assert len(places) == 2 and all(
                (r * r - p) % q ** (40 if q == 2 else 13) == 0 for r in places
            )
            assert (places[0] - places[1]) % (4 if q == 2 else q)
    bits = [
        real(name, s, t, hs, ls) for s, t in zip([-1, 1], record["real"], strict=True)
    ]
    for q, r, points in samples:
        assert len(points) == 2 and points[0][:2] != points[1][:2]
        a, b = [finite(name, q, r, pt, hs, ls) for pt in points]
        assert a == b
        bits.append(a)
    totals = [sum(col) % 2 for col in zip(*bits)]
    print(
        name,
        "places",
        len(bits),
        "twist",
        twists.get(name),
        "bits",
        bits,
        "sum",
        totals,
    )
    return totals


def maps():
    # Quotient from the 1681 sextic onto E over F.
    q, u, x = sy.symbols("q u x")
    t = (q - 9) / 20
    h = 1681 * t**4 + 1440 * t**3 + 972 * t**2 - 2880 * t + 6724
    H = 1681 * u * u - 31716 * u - 2533756
    assert (
        sy.cancel(
            20**6 * (t * t + 2) * h - q**3 * (q + p / q - 18) * H.subs(u, q + p / q)
        )
        == 0
    )
    r = sy.sqrt(p)
    D = 2 * r * (r + 9)
    b = -2 * r
    h0 = H.subs(u, b)
    a = h0 / 1600
    assert (
        sy.cancel(
            H.subs(u, (18 * a - b * x) / (a - x)) * (a - x) ** 2
            - h0 * (x * x + 2 * D * x - D**2)
        )
        == 0
    )
    assert (
        sy.expand(
            (3280 * r + 29520) ** 2 - (-1600) * ((-1600) ** 2 + 2 * D * (-1600) - D**2)
        )
        == 0
    )
    c = D * (41 + r) / 8
    assert sy.cancel((c * c - 4 * D * c + 8 * D * D) / (4 * c) - D**2 / 1600) == 0
    # Kummer transfer, including the rational translation.
    j = sy.I
    w = sy.sqrt(1762)
    theta = (-360 + 1762 * j + (40 - 9 * j) * w) / 1681
    q0 = 20 * theta + 9
    assert sy.expand(q0 * sy.conjugate(q0) - p) == 0
    assert sy.expand(H.subs(u, sy.expand(q0 + sy.conjugate(q0)))) == 0
    z = -89 - 84 * j + 2 * w + 2 * w * j
    n = sy.expand(z * sy.conjugate(z))
    gamma = 58146 + 82 * r
    assert sy.expand((n + 41 * r) ** 2 - gamma * n) == 0
    assert (
        sy.expand(gamma * (6946 - 142 * r) * 16 * c - (1585800 + 193480 * r) ** 2) == 0
    )
    assert (
        sy.expand((9 + r + 16 * sy.sqrt(2)) * (9 - r - 16 * sy.sqrt(2)) + 32 * (41 + w))
        == 0
    )
    assert sy.expand((18 * (25 + r)) * 2 * (r - 25)) == 96**2
    P = (25 + 16 * j) * (1 + j)
    a = (1 - j) / 2
    assert sy.expand(P * (a + w / (2 * a * P)) ** 2 - 41 - w).simplify() == 0
    assert sy.isprime(p) and sy.isprime(61) and sy.isprime(19)
    assert 106316171432**2 - p * 3581882825**2 == -1
    assert 89**2 - p * 3**2 == -8
    assert norm(e) == -1024 and norm(beta) == 2**13 * 61**2 and norm(k) == -32
    assert norm(mul(delta, (41, 1))) == 3200 * p * 800
    # A negative control with the wrong twist.
    assert (
        sy.expand(gamma * (6946 - 142 * r) * 16 * c + (1585800 + 193480 * r) ** 2) != 0
    )
    print("Quotient, translations, forward and reverse square classes OK")


def run():
    maps()
    data = json.loads(Path(__file__).with_name("points.json").read_text())
    rows = [check(name, data[name]) for name in "EVKZ"]
    assert rows == [[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 0, 0]]
    # Both lifts pass. Reversing a twist breaks a real witness.
    for name, original in list(twists.items()):
        H = quadrics(name)
        L = tangents(H, data[name]["contacts"])
        twists[name] = mul(-1, original)
        try:
            real(name, -1, data[name]["real"][0], H, L)
        except AssertionError:
            pass
        else:
            raise AssertionError("changed twist accepted")
        finally:
            twists[name] = original
    print("Both twisted lifts pass. Run cross.py for the higher pairing.")


if __name__ == "__main__":
    run()
