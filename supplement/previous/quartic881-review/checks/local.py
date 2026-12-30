"""Exact computations with integral representatives. No external local fields package."""

import itertools

from pencil import F, alpha, binary, blocks, dot, fields, mask9, p, planes, tw, v


def vp(n, q):
    if not n:
        return 100000
    if q == 2:
        return (n & -n).bit_length() - 1
    t = 0
    while n % q == 0:
        n //= q
        t += 1
    return t


def root_unit(n, q, N):
    # Lift a square root by one digit at a time.
    if q == 2:
        if n % 8 != 1:
            return None
        a = 1
        for j in range(3, N):
            if (n - a * a) >> j & 1:
                a += 1 << (j - 1)
    else:
        a = next((i for i in range(1, q) if (i * i - n) % q == 0), None)
        if a is None:
            return
        inv = pow(2 * a, -1, q)
        for j in range(1, N):
            base = q**j
            a += base * (((n - a * a) // base * inv) % q)
    assert (a * a - n) % q**N == 0
    return a


def sqrt881(q):
    if q == p:
        return [None]
    r = root_unit(p, q, 160 if q == 2 else 36)
    return [r, -r]


def norm2(a):
    # Exhibit every norm unit/valuation class using integral pairs.
    ret = set()
    for s, t in itertools.product(range(16), repeat=2):
        n = s * s - a * t * t
        if n:
            k = vp(n, 2)
            ret.add(((n >> k) % 8) * (2 ** (k % 2)))
    assert len(ret) == (8 if a == 1 else 4)
    return ret


dy = {a: norm2(a) for a in (1, 3, 5, 7, 2, 6, 10, 14)}


class Local:
    def __init__(self, q, r):
        self.q = q
        self.r = r
        self.N = 144 if q == 2 else 32
        self.mod = q**self.N
        self.prec = self.N * (2 if q == p else 1)
        self.pi = v if q == p else F(q)
        self.width = 3 if q == 2 else 1
        self.name = str(q) + "." + str(0 if r is None else r % (256 if q == 2 else q))
        self.fibers = []
        for k, d in enumerate(fields):
            d = self.embed(d)
            root = self.sqrt(d)
            if root is None:
                self.fibers.append((k, d, None))
            else:
                assert self.order(d) < 12
                self.fibers.extend([(k, d, root), (k, d, -root)])

    def embed(self, t):
        return (t if self.r is None else F(t.at(self.r))) % self.mod

    def order(self, t):
        if self.q != p:
            assert not t.b
            return vp(t.a, self.q)
        return vp(t.norm(), p)

    def strip(self, a, h):
        if self.q == p:
            if h % 2:
                a = F(a.b, a.a // p)
            h //= 2
        c = self.q**h
        return F(a.a // c, a.b // c)

    def symbol(self, t):
        n = self.order(t)
        assert n < 100000
        u = self.strip(t, n)
        if self.q == 2:
            return (u.a % 8) * (2 ** (n % 2))
        return (n % 2, int(pow(u.a, (self.q - 1) // 2, self.q) != 1))

    def square(self, t):
        if not t:
            return True
        return self.symbol(t) == (1 if self.q == 2 else (0, 0))

    def hilbert(self, a, b):
        A = self.symbol(a)
        B = self.symbol(b)
        if self.q == 2:
            return int(B not in dy[A])
        s, r = A
        t, u = B
        return (s * u + t * r + s * t * ((self.q - 1) // 2)) % 2

    def sqrt(self, t):
        if not t:
            return F(0)
        if not self.square(t):
            return None
        h = self.order(t) // 2
        a = self.strip(t, 2 * h)
        if self.q == p:
            # Lift x+y*v by the uniformizer v, not the rational prime.
            z = F(root_unit(a.a, p, 1))
            inv = pow(2 * z.a, -1, p)
            step = v
            for i in range(1, self.prec):
                z += step * ((self.strip(a - z * z, i).a * inv) % p)
                step *= v
        else:
            z = F(root_unit(a.a, self.q, self.N))
        assert self.order(z * z - a) >= self.prec
        return self.pi**h * z

    def ext_square(self, a, b, D):
        # Test x=a+b*rho via its trace and norm. D nonsquare.
        if not b:
            return self.square(a) or self.square(a * D)
        n = a * a - b * b * D
        if not self.square(n):
            return False
        # Normalize by an even base valuation before extracting roots.
        k = min(self.order(a), self.order(b)) // 2 * 2
        a, b = self.strip(a, k), self.strip(b, k)
        s = self.sqrt(a * a - b * b * D)
        x = min((2 * (a + s), 2 * (a - s)), key=self.order)
        assert self.order(x) + self.width < self.prec - 1
        # The other choice is in D*x modulo squares.
        return self.square(x) or self.square(x * D)

    def ext_bit(self, x, y, D):
        # If x=A+B*y use Steinberg on (x/A,-By/A).
        a, b = x
        c, d = y
        nx = a * a - D * b * b
        ny = c * c - D * d * d
        if not b:
            return self.hilbert(a, ny)
        if not d:
            return self.hilbert(nx, c)
        ad_bc = a * d - b * c
        if not ad_bc:
            return self.hilbert(-b * d, ny)
        return self.hilbert(nx, -b * ad_bc) ^ self.hilbert(ad_bc * d, ny)

    def primitive(self, P):
        h = min(self.order(x) for x in P)
        if h >= self.prec // 2:
            return
        return tuple(self.strip(z, h) % self.mod for z in P)

    def quadrics(self, P):
        a, b, c, d = P
        error = []
        grad = []
        for j in range(2):
            u, w, k = map(self.embed, blocks[0][j])
            l, m, n = [self.embed(-tw * x) for x in blocks[1][j]]
            error.append(
                u * a * a + w * a * b + k * b * b + l * c * c + m * c * d + n * d * d
            )
            grad.append(
                [
                    2 * u * a + w * b,
                    w * a + 2 * k * b,
                    2 * l * c + m * d,
                    m * c + 2 * n * d,
                ]
            )
        n = min(self.prec, *(self.order(x) for x in error))
        h = min(
            self.order(x * y1 - x1 * y)
            for (x, y), (x1, y1) in itertools.combinations(zip(*grad), 2)
        )
        return n - h if n > 2 * h else 0

    def search(self, bound=4096):
        # Choose a first block and solve for the second block by elimination.
        f, g = [[self.embed(a) for a in row] for row in blocks[0][:2]]
        h, k = [[self.embed(tw * a) for a in row] for row in blocks[1][:2]]
        for index in range(bound):
            i = 1 + index // 4
            x, y = F(i * (-1) ** index), F(1)
            if index % 4 >= 2:
                x, y = y, x
            if self.q == p:
                x, y = F([231, 299, 318, 327][index % 4], index // 4), F(1)
            a = binary(f, x, y) % self.mod
            b = binary(g, x, y) % self.mod
            L, M, N = [(b * u - a * w) % self.mod for u, w in zip(h, k)]
            if not L or not a:
                continue
            s = self.sqrt((M * M - 4 * L * N) % self.mod)
            if s is None:
                continue
            for t in (s, -s):
                z, w = (t - M) % self.mod, (2 * L) % self.mod
                c = binary(h, z, w) % self.mod
                if not c:
                    continue
                r = self.sqrt((a * c) % self.mod)
                if r is None:
                    continue
                for u in (r, -r):
                    P = self.primitive([x * c, y * c, u * z, u * w])
                    if not P:
                        continue
                    precision = self.quadrics(P)
                    if precision < self.width:
                        continue
                    values = self.evaluate(P, precision)
                    if values:
                        yield index, P, values

    def scalar(self, pair, root):
        a, b = pair
        if root is None:
            return a, b
        return a + b * root, F(0)

    def evaluate(self, P, prec):
        ans = []
        for i, D, root in self.fibers:
            a, b = [dot(P, list(map(self.embed, c))) for c in zip(*planes[i])]
            a, b = self.scalar((a, b), root)
            # Exact representatives in the completions. Bound the relative
            # precision using the norm, avoiding a choice of integral basis.
            m = min(prec, self.prec - 16)
            if root is None:
                n = self.order(a * a - D * b * b)
                if n + 2 * self.width > 2 * m:
                    return
            elif self.order(a) + self.width > m:
                return
            ans.append((a, b))
        return ans

    def classes(self, u):
        out = []
        for i, D, root in self.fibers:
            a, b = map(self.embed, alpha(u)[i])
            x, y = self.scalar((a, b), root)
            n = self.order(x * x - D * y * y)
            assert n + 2 * self.width < 2 * (self.prec - 16)
            if self.q not in (2, p):
                # In a split factor we measure x². In an unramified quadratic
                # field we measure the norm. Both double the component order.
                assert n % 4 == 0, f"odd component valuation at {self.name}"
            out.append((x, y))
        return out

    def bits(self, L, A):
        return [
            self.ext_bit(x, y, D) if r is None else self.hilbert(x[0], y[0])
            for (_, D, r), x, y in zip(self.fibers, L, A, strict=True)
        ]

    def matches(self, P, Q, A):
        # Set the diagonal scalar using a split component directly.
        def mul(x, y, D):
            return (x[0] * y[0] + D * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

        Z = [
            mul(a, mul(b, c, D), D)
            for (_, D, _), a, b, c in zip(self.fibers, P, Q, A, strict=True)
        ]
        u = next(z[0] for z, (_, _, r) in zip(Z, self.fibers) if r is not None)
        return all(
            self.ext_square(u * x, u * y, D) if r is None else self.square(u * x)
            for (x, y), (_, D, r) in zip(Z, self.fibers)
        )


def examine(q, r):
    l = Local(q, r)
    A = l.classes(mask9)
    local = q in (2, p)
    counts = []
    accepted = []
    matched = not local
    if q == 2:
        D = next(d for _, d, rho in l.fibers if rho is None)
        # Square with trace branches in opposite base classes.
        for a, b in [(F(1), F(1)), (F(16), F(1)), (F(1), F(8))]:
            assert l.ext_square(a * a + D * b * b, 2 * a * b, D)
        assert not l.ext_square(F(0), F(1), D)
    for i, P, L in l.search():
        # Distinguish the actual Hensel neighborhoods projectively.
        precision = l.quadrics(P)
        if any(
            all(
                l.order(P[a] * Q[b] - P[b] * Q[a]) >= min(precision, h)
                for a, b in itertools.combinations(range(4), 2)
            )
            for Q, h in accepted
        ):
            continue
        accepted.append((P, precision))
        if not counts:
            ref = L
            witness = None
        bits = l.bits(L, A)
        if local and not matched:
            matched = l.matches(ref, L, A)
            if matched:
                witness = len(counts)
        counts.append((i, sum(bits) % 2))
        if len(counts) >= 4 and matched:
            break
    assert len(counts) >= 4 and matched, l.name
    assert len({t for i, t in counts}) == 1
    return l.name, counts[0][1], len(counts), counts[-1][0], witness


if __name__ == "__main__":
    from pencil import support

    for q in support():
        for r in sqrt881(q):
            print(examine(q, r), flush=True)
