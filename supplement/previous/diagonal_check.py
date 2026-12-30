"""Direct tests of the three diagonal matches in Sections 11 and 12.2.
Use Python 3.13+ with assertions enabled. No imports or packet programs.

This checks the displayed gamma values up to a scalar, independently of the
choice of a point off the planes. Existence of such a point is a separate test.
"""
if not __debug__:
    raise RuntimeError("enable assertions")


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def gamma(v, j, rho):
    if j == 0:
        return -(89+3*v)*(7272+245*v)*(30+v)*(-6312-104*v+(18891+643*v)*rho)
    return (7272+245*v)*(653+22*v)*(-1578+138*v+(3679+121*v)*rho)


def at_two():
    # The derivative of x^2-881 has order one at v0. Hensel gives
    # an exact root v congruent to v0 mod 2^25.
    v0 = 1504409
    assert v0 % 256 == 153 and v2(v0*v0-881) == 26 and v2(2*v0) == 1
    b = 1217-41*v0
    assert v2(b) == 6
    # (1217-41v)/64 is determined mod 2^19. Its exact square root a
    # agrees with a0 mod 2^16, by Hensel again.
    a0 = 3791
    assert v2(a0*a0-b//64) == 17 and v2(2*a0) == 1
    # rho0 = +/- 8a and rho1 = 8a*sqrt(2). Substituted coefficients
    # are correct mod 2^19. Each split value times 6 is a Q2 square.
    for rho, n in ((8*a0, 9), (-8*a0, 7)):
        g = gamma(v0, 0, rho)
        assert v2(g) == n and (g >> n) % 8 == 3 and n+3 <= 19
        assert v2(6*g) % 2 == 0 and (6*g >> v2(6*g)) % 8 == 1
    # In Q2(pi) for pi^2=2, write 6*gamma1 = x+y*pi. Dividing by
    # 32 = pi^10 gives 1 mod pi^5. The derivative of z^2-1 at 1
    # has pi-order 2, so this unit has a square root by Hensel.
    x = 6*gamma(v0, 1, 0)
    y = 6*gamma(v0, 1, 8*a0)-x
    assert x % (32*8) == 32 and y % (32*4) == 0
    print("2.153: gamma times 6 is square in both split components and Q2(sqrt(2)).")


def at_881():
    # v is a uniformizer with v^2=881. Both quadratic factors split
    # by simple roots in the residue field. Units square mod 881 lift.
    residues = []
    for j in (0, 1):
        roots = [x for x in range(881) if (x*x-(j+1)*1217) % 881 == 0]
        assert len(roots) == 2 and all(roots)
        for root in roots:
            g = gamma(0, j, root) % 881
            assert pow(g, 440, 881) == 880 and pow(3*g, 440, 881) == 1
            residues.append(g)
    assert residues == [326, 404, 755, 3]
    print("881.0: gamma residues", residues, "all square after scaling by 3.")


def positive_real():
    # For v=+sqrt(881) both radicands are positive. The averages of
    # the pairs are positive. Verify the two relative norms directly
    # as a+b*v so that positivity of both conjugates follows.
    assert 29**2 < 881 < 30**2 and 1217**2 > 41**2*881
    assert 138*29 > 1578

    def mul(a, b):
        return a[0]*b[0]+881*a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    for j, (x, y, m) in enumerate([((-6312,-104),(18891,643),16),
                                    ((-1578,138),(3679,121),1)]):
        z = mul(mul(y, y), ((j+1)*1217, -(j+1)*41))
        u, w = (a-b for a,b in zip(mul(x,x),z))
        assert (u,w) == (-2155904*m,98944*m) and u+29*w > 0
    # The first pair has negative average before the negative
    # u_* factor, the second has positive average throughout.
    print("Positive real: both factors split and all gamma entries are positive.")


if __name__ == "__main__":
    at_two()
    at_881()
    positive_real()

