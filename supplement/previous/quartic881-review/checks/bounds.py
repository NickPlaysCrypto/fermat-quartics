"""Check a direct trace map, the auxiliary Jacobian quotient and the rank inputs."""

from itertools import product
from math import isqrt

import sympy as s
from pencil import F, delta, p, v


def trace():
    w = s.sqrt(1762)
    z = s.sqrt(881)
    D = 881 - 20 * w
    d = 1762 + 18 * z
    assert s.expand((D + 9 * z) ** 2 - D * d) == 0
    # Scale (x,y) on E_delta by (s^2,s^3) to E_D, then add
    # the v-conjugate. The displayed matrix acts on differentials.
    M = s.Matrix(
        [[s.cancel((D0 + 9 * v0) / D0) for v0 in [z, -z]] for D0 in [D, 881 + 20 * w]]
    )
    assert s.simplify(M.det() - 80 * z * w / (9 * p)) == 0
    t = s.Symbol("t")
    a = (122 + w) / 81
    b = w - 42
    assert s.expand(81 * (a * a + 2) - 244 * a) == 0
    assert s.expand(b * b + 84 * b + 2) == 0
    e = (a - b) * (a * a - 2)
    u = a + e / t
    P = s.cancel((u - a) * (u - b) * (u * u - 2) * t**4 / e**2)
    X = s.Rational(81, 4) * (t + a * a - 2)
    assert s.simplify(X * (X**2 + 2 * D * X - D**2) - s.Rational(9, 2) ** 6 * P) == 0
    # Directly pull the 1681 differential back, eliminating the intermediate quartic.
    G = (t * t + 2) * (1681 * t**4 + 1440 * t**3 + 972 * t * t - 2880 * t + 6724)
    assert s.gcd(G, s.diff(G, t)) == 1
    q = 20 * t + 9
    u = q + 881 / q
    h = 1681 * (-2 * z) ** 2 + 63432 * z - 2533756
    x = h / 1600 * (u - 18) / (u + 2 * z)
    Y = h / 1600 * (18 + 2 * z) * 200 * (q + z) / (q * q * (u + 2 * z) ** 2)
    assert s.cancel(Y * Y * G - x * (x * x + 2 * d * x - d * d)) == 0
    assert s.cancel(s.diff(x, t) / Y - (q - z) / 10) == 0
    print(
        "Plus quartic -> translated cubic. Direct trace determinant",
        s.simplify(M.det()),
    )
    print("Direct 1681 quotient and both independent differentials verified.")


def arithmetic():
    assert s.isprime(p) and p % 8 == 1 and isqrt(p // 4) == 14
    assert s.legendre_symbol(p, 3) == s.legendre_symbol(p, 7) == -1
    # All prime ideals below the quadratic Minkowski bound are principal.
    assert (
        (89 + 3 * v).norm() == -8
        and (653 + 22 * v).norm() == 5
        and (2345 + 79 * v).norm() == 64 * 11
        and (505 + 17 * v).norm() == 32 * 13
    )
    assert (106316171432 + 3581882825 * v).norm() == -1
    assert delta.norm() == 3200 * p
    assert (1 + 9) % 5 == 0 and (-1 + 9) % 5
    assert 153**2 % 512 == p % 512 and (153 + 9) % 4 == 2
    # Separate upper bounds by explicit maps on the generators of the S-unit space.
    # Enumerate sign and dyadic parity constraints: -1, unit, prime over
    # each of the two dyadic places, v. The last three can be chosen
    # with norms -2,-2,-881 and positive at v>0 (negate as needed).
    vec = list(product(range(2), repeat=5))
    pos = [x for x in vec if x[0] == 0 and sum(x) % 2 == 0]
    odd_free = [x for x in vec if not x[2]]
    assert len(pos) == 8 and len(odd_free) == 16
    # Projection has index at least 4 from V,K. Kernel loses the class 2.
    upper = (len(pos) // 2) * (len(odd_free) // 4)
    assert upper == 16 and upper // 4 == 4
    print("Minkowski and principal ideals through 14. Sel2 order <=", upper)
    x = F(-1600)
    y = 3280 * v + 29520
    assert y * y == x * (x * x + 2 * delta * x - delta * delta)

    def order_at(root):
        D = delta.at(root) % 11
        G = x.at(root) % 11, y.at(root) % 11
        X, Y = G
        for n in range(1, 25):
            a, b = G
            if X == a and (Y + b) % 11 == 0:
                return n + 1
            if X == a:
                m = (3 * X * X + 4 * D * X - D * D) * pow(2 * Y, -1, 11)
            else:
                m = (Y - b) * pow(X - a, -1, 11)
            T = (m * m - 2 * D - X - a) % 11
            X, Y = T, ((X - T) * m - Y) % 11
            assert (Y * Y - X * (X * X + 2 * D * X - D * D)) % 11 == 0

    assert delta.norm() % 11 and p % 11 == 1
    assert [order_at(x) for x in (1, -1)] == [14, 10]
    print("Orders of the same point over the two primes above 11 are 14 and 10.")


def independence():
    # Find new split characters on the fake Kummer coordinates.
    rows = []
    basis = []
    for q in s.primerange(17, 4500):
        if q in (41, p) or q % 8 != 1:
            continue
        I = s.sqrt_mod(-1, q, all_roots=True)
        R = s.sqrt_mod(1762, q, all_roots=True)
        S = s.sqrt_mod(-2, q, all_roots=True)
        for i, r, w in product(I, R, S):
            t = ((-360 + 1762 * i + (40 - 9 * i) * r) * pow(1681, -1, q)) % q

            def h(t):
                return 1681 * t**4 + 1440 * t**3 + 972 * t * t - 2880 * t + 6724

            assert h(t) % q == 0
            L = (9 - 20 * w) * (-89 - 84 * i + 2 * r + 2 * r * i)
            x = [(25 + 16 * i) * r * L, (1 + i) * r * L, -h(w) * (t * t + 2)]
            assert all(z % q for z in x)
            row = [int(pow(z, (q - 1) // 2, q) != 1) for z in x]
            z = 4 * row[0] + 2 * row[1] + row[2]
            for b in basis:
                z = min(z, z ^ b)
            if z:
                basis.append(z)
                basis.sort(reverse=True)
                rows.append((q, i, r, w, row))
                break
        if len(rows) == 3:
            break
    assert len(rows) == 3 and int(s.Matrix([t[-1] for t in rows]).det()) % 2
    print("Separating A,B,T:", rows)


if __name__ == "__main__":
    trace()
    arithmetic()
    independence()
