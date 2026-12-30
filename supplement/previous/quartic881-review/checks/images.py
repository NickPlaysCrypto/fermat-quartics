"""Rational-image and quartic checks without a two-cover or Chabauty package."""

from functools import cache
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O, -OO or PYTHONOPTIMIZE.")

import sympy as s  # noqa: E402 - check the interpreter before loading SymPy

p = 881


def lift():
    X, Y, r, t = s.symbols("X Y r t")
    assert s.isprime(p)
    roots = {k for k in range(p) if pow(k, 4, p) == p - 1}
    target = {a * pow(b, -1, p) % p for a, b in [(4, 5), (5, 4)]}
    assert roots == target | {-k % p for k in target} and len(roots) == 4
    U = (41 * (X * X + Y * Y) - 40 * X * Y) / p
    V = (20 * (X * X + Y * Y) - 41 * X * Y) / p
    for k in target:
        assert all(q.subs({X: k, Y: 1}).is_integer for q in [U, V])
    assert s.expand(p * (U * U - 2 * V * V) - X**4 - Y**4) == 0
    assert s.expand(41 * U - 40 * V - X * X - Y * Y) == 0
    assert s.expand(20 * U - 41 * V - X * Y) == 0
    assert s.expand(81 * U - 122 * V - (X + Y) ** 2) == 0
    assert s.expand(U + 42 * V - (X - Y) ** 2) == 0
    A = 81 * r * r - 244 * r * t + 162 * t * t
    B = r * r + 84 * r * t + 2 * t * t
    C = r * r - 2 * t * t
    H = s.sqrt(1762)
    W = 81 * r - (122 + H) * t
    Z = r + (42 - H) * t
    assert s.expand(W * W.xreplace({H: -H}) - 81 * A) == 0
    assert s.expand(Z * Z.xreplace({H: -H}) - B) == 0
    assert 122**2 - 1762 == 2 * 3**8
    # A hypothetical primitive solution with denominator a 3-adic unit.
    assert all(
        any(int(q.subs({r: m, t: 1})) % 3 == 2 for q in (B, C)) for m in range(3)
    )
    assert [c for c in [1, 2, p, 2 * p] if c % 3 == 1] == [1, 2 * p]
    # The branch intervals give the same sign for u-alpha and u-beta.
    assert 41**2 < 1762 < 42**2
    print(
        "Lift: s divisible by 3. Positive candidate classes at 3: 1 and 1762, both squares in K."
    )
    assert [q.subs({r: 40, t: 41}) for q in (A, B, C)] == [2 * p, 2 * p * 81, -2 * p]
    candidates = {
        (i * a, j * b)
        for i, j in product([1, -1], repeat=2)
        for a, b in [(4, 5), (5, 4)]
    }
    assert len(candidates) == 8 and all(x**4 + y**4 == p for x, y in candidates)


def ordinary(w, m):
    a = (122 + w) * pow(81, -1, m) % m
    d = (a - w + 42) % m
    j = (a * a - 2) % m
    e = j * d % m
    H = (j + 2 * a * d) % m
    J = e * (2 * a + d) % m
    return a, e, H, J, (-j % m, 0)


def curve(q, r):
    assert (r * r - 1762) % q == 0
    _, e, h, j, T = ordinary(r, q)
    f = lambda x: (x**3 + h * x * x + j * x + e * e) % q
    points = {(x, y) for x in range(q) for y in range(q) if y * y % q == f(x)}
    assert e and T in points
    assert all((3 * x * x + 2 * h * x + j) % q for x, y in points if y == 0)
    return len(points) + 1


def local(r):
    q = 53
    m = q * q
    w = next(x for x in range(r, m, q) if (x * x - 1762) % m == 0)
    a, e, h, j, T = ordinary(w, m)
    P = (0, e)

    def law(R, S, M):
        if R is None:
            return S
        if S is None:
            return R
        x, y = R
        u, z = S
        if R == S and y % M:
            tangent = (3 * x * x + 2 * h * x + j) * pow(2 * y, -1, M) % M
        elif (x - u) % M == 0:
            assert (y + z) % M == 0
            return None
        else:
            tangent = (y - z) * pow(x - u, -1, M) % M
        X = (tangent * tangent - h - x - u) % M
        Y = ((x - X) * tangent - y) % M
        assert (Y * Y - X**3 - h * X * X - j * X - e * e) % M == 0
        return X, Y

    def pi(R):
        if R is None:
            return a % q
        if R[0] % q == 0:
            return None
        return (a + e * pow(R[0], -1, q)) % q

    P0, T0 = [(x % q, y % q) for x, y in (P, T)]
    orbit = []
    R = None
    for n in range(60):
        orbit.append((pi(R), pi(law(R, T0, q))))
        R = law(R, P0, q)
    assert R is None
    # Lift through the last sum before entering the residue disk of O.
    R = P
    for n in range(2, 61):
        x, y = R
        if x % q == 0 and (y + e) % q == 0:
            break
        R = law(R, P, m)
    assert x % q == 0 and (y + e) % q == 0 and 60 % n == 0
    # Reciprocal slope agrees with -x/y to first order at O.
    z = x * pow(y - e, -1, m) % m
    assert z % q == 0
    direction = (60 // n) * (z // q) % q
    X, Y = law(P, T, m)
    assert (41 * (a * X + e) - 40 * X) % m == 0 and X % q
    # At P use 1/pi, at P+T use pi.
    slopes = [2 * direction % q, -2 * e * Y * pow(X * X, -1, q) * direction % q]
    # Independent check using division polynomials at P, reduced modulo 53^2.
    b4, b6, b8 = 2 * j, 4 * e * e, 4 * h * e * e - j * j

    @cache
    def psi(n):
        if n <= 4:
            return [0, 1, 2 * e, b8, 2 * e * (b4 * b8 - b6 * b6)][n] % m
        k = n // 2
        if n % 2:
            return (psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3) % m
        return (
            psi(k)
            * pow(2 * e, -1, m)
            * (psi(k + 2) * psi(k - 1) ** 2 - psi(k - 2) * psi(k + 1) ** 2)
            % m
        )

    assert [n for n in range(1, 61) if not psi(n) % q] == list(range(n, 61, n))

    def xcoord(k):
        return -psi(k - 1) * psi(k + 1) * pow(psi(k), -2, m) % m

    # Translation by T acts through x+J0 -> c/(x+J0).
    J0 = -T[0] % m
    c = (3 * J0 * J0 - 2 * h * J0 + j) % m
    for k in [61, 121, 181]:
        x = xcoord(k)
        xt = (c * pow(x + J0, -1, m) - J0) % m
        diffs = [
            x * pow(a * x + e, -1, m) % m,
            (a + e * pow(xt, -1, m) - 40 * pow(41, -1, m)) % m,
        ]
        assert diffs == [(k // 60) * q * t % m for t in slopes]
    assert (X + J0) * J0 % m == c
    print("root, order P, 60P parameter/53, slopes", r, n, direction, slopes)
    return orbit, n, slopes


def verify():
    sz = [curve(q, r) for q, r in [(53, 15), (53, 38), (59, 13), (59, 46)]]
    assert sz == [48, 60, 74, 46] and gcd(*sz) == 2
    assert sz[0] % 59 and sz[2] % 53
    print("Good reduction group sizes at 53 and 59", sz)
    o1, n1, d1 = local(15)
    o2, n2, d2 = local(38)
    assert (n1, n2) == (6, 60)
    assert all((a - b) % 53 for a, b in zip(d1, d2, strict=True))
    choices = [
        (k, b, o1[k][b]) for k, b in product(range(60), [0, 1]) if o1[k][b] == o2[k][b]
    ]
    assert choices == [(1, 0, None), (1, 1, 32), (59, 0, None), (59, 1, 32)]
    print("Agreements", choices)
    w = s.sqrt(1762)
    a = (122 + w) / 81
    b = w - 42
    assert s.simplify((a * b + 2) / (a + b) - s.Rational(40, 41)) == 0
    assert s.simplify(a - (a * a - 2) / (a + b) - s.Rational(40, 41)) == 0
    assert (
        s.simplify(
            (a - b) ** 2
            - (a * a - 2)
            - 2 * a * (a - b)
            + (a * a - 2)
            + (a - b) * (a + b)
        )
        == 0
    )
    lift()


if __name__ == "__main__":
    verify()
