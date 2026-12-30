"""Independent evaluation on the two diagonal quartics for V and K."""

from itertools import product
from math import gcd

from local import Local, sqrt881
from pencil import F, delta, dot, factors, p, polar, v

classes = (v, 178 - 6 * v)
contacts = [(41 + v, v - 1, 2 * v), (31 + v, 27 + v, F(24))]


# Reflect the rational contact and change the choice of conic projection tangent.
def conic(j, reflect):
    a, b, c = contacts[j]
    if reflect:
        a, c = 2 * b - a, -c
    h = classes[j]
    L = polar((h, -h, -h, F(-1)), (a, b, c))
    assert not dot(L, (a, b, c))
    return L


def param(h, m, n):
    y = h * m * m
    z = -delta * n * n
    return y, z, h * (y * y - 2 * y * z - z * z)


def finite(j, reflect, l):
    H = [l.embed(x) for x in classes]
    h = H[j]
    L = list(map(l.embed, conic(j, reflect)))
    out = []
    for i in range(1, 4097):
        m, n = F(i), F(1)
        if l.q == p and i % 2 == 0:
            m, n = F(1), F(i // 2, 1)
        if l.q == 2:
            m, n = (F(1), F(i // 2)) if i % 2 == 0 else (F(i // 2 + 1), F(1))
        y, z, b = [l.embed(x) for x in param(classes[j], m, n)]
        assert l.order(h * y * z + l.embed(delta) * (h * m * n) ** 2) >= l.prec
        u = l.sqrt(b)
        if not u:
            continue
        for w in (u, -u):
            s = dot(L, (y, z, w))
            t = l.order(s)
            err = l.order(h * (y * y - 2 * y * z - z * z) - w * w)
            jac = l.order(2 * w)
            if min(err, l.prec) <= 2 * jac or min(err, l.prec) - jac < t + l.width:
                continue
            # Use z as tangent on q0, with its global constant removed.
            assert l.order(z) + l.width < l.prec
            out.append(tuple(l.hilbert(z * s, g) for g in H))
        if len(out) >= 4:
            break
    assert len(out) >= 4 and len(set(out)) == 1, (l.name, j, out)
    return out[0]


def signs(x, s):
    a, b = x.a, s * x.b
    if b < 0:
        return -signs(-x, s)
    if a >= 0:
        return int(a + b > 0)
    return 1 if a * a < p * b * b else -1


def arch(j, reflect, s):
    h = classes[j]
    A, B, C = conic(j, reflect)
    for m, n in product((1, 7, 30, 97), (1, 4, 29, 83)):
        y, z, b = param(h, m, n)
        if signs(b, s) <= 0:
            continue
        a = A * y + B * z
        if not a * a - C * C * b:
            continue
        # Choose u whose sign makes C*u and A*y+B*z agree.
        sig = signs(z, s) * (signs(a, s) or 1)
        return tuple(int(sig < 0 and signs(g, s) < 0) for g in classes)
    raise AssertionError("real point")


def check():
    S = {2, p} | factors(delta)
    for x in classes:
        S |= factors(x)
    for Y, Z, W in contacts:
        assert gcd(Y.norm(), Z.norm(), W.norm()) in (
            1,
            2,
            4,
            8,
            16,
            32,
            64,
            128,
            256,
            512,
            1024,
        )
    assert S == {2, 5, p}
    places = [Local(q, r) for q in sorted(S) for r in sqrt881(q)]
    for reflect in [True, False]:
        rows = []
        for j in (0, 1):
            pts = [arch(j, reflect, s) for s in [-1, 1]] + [
                finite(j, reflect, l) for l in places
            ]
            rows.append([sum(row) % 2 for row in zip(*pts)])
            print("lower", reflect, j, pts)
        assert rows == [[0, 1], [1, 0]]


if __name__ == "__main__":
    check()
