"""Independent geometric test of the packet's actual tangent vectors.

Only the contact coordinates, the binary model and the actual plane coefficients
are read from the packet. Use rank restriction instead of the auxiliary conic
construction in the certificate. Tests use exact arithmetic.
"""
import json
import subprocess
import sys
from itertools import combinations, permutations
from pathlib import Path

from sympy import Poly, QQ, symbols
from sympy.polys.agca.extensions import FiniteExtension

if not __debug__:
    raise SystemExit("Run without -O")
source = Path(__file__).resolve().parents[1]/'rank'
x = symbols('x')


def raw(a):
    code = ('import tangents as t,json;print(json.dumps(['
            't.T,t.tw,[t.binary_forms(i) for i in [0,1]],'
            '[c[:3] for c in t.cones]]))')
    return json.loads(subprocess.check_output(
        [sys.executable, '-B', '-c', code, str(a)], cwd=source))


def rank(M):
    M = [list(row) for row in M]
    n = 0
    for c in range(len(M[0])):
        r = next((i for i in range(n,len(M)) if M[i][c]),None)
        if r is None:
            continue
        M[n], M[r] = M[r], M[n]
        for i in range(n+1,len(M)):
            k = M[i][c] / M[n][c]
            M[i] = [b-k*a for a,b in zip(M[n],M[i])]
        n += 1
    return n


def restrict(M, B):
    def entry(u,w):
        return sum(a*u[i]*w[j] for i,row in enumerate(M) for j,a in enumerate(row))
    return [[entry(u,w) for w in B] for u in B]


def check(a, j, eps):
    T,tw,binaries,cones = raw_data[a]
    p = a**4 + 8**4
    A,B = cones[j][0]
    # Use one polynomial quotient, with x = rho_j. Recover v from x.
    pol = Poly((x**2-A)**2-p*B**2,x,domain=QQ)
    assert pol.is_irreducible
    K = FiniteExtension(pol)
    v = (K.generator**2-A)/B
    rho = eps*K.generator
    assert not (v*v-p)
    def f(z):
        return z[0]+z[1]*v
    def ext(z):
        return f(z[0])+rho*f(z[1])
    delta = 2*v*(v+64-a*a)
    d = (4482+14*v if a==3 else 5350+50*v)
    assert not (rho**2-(j+1)*d)
    D = (20885-173*v if a==3 else -23605+115*v)
    assert not (D-f(tw))
    r,s,k = (-2*(7+v),-32,-2) if a==3 else (25+v,2,1)
    assert not (r*r+s*s-d*k*k)
    # f_i(S,T) = b(S^2-T^2)+2hST.
    forms = [(K.convert(s),r,2*delta),(r-s,-(r+s),-d)]
    def q(i,S,T,W):
        b,h,u = forms[i]
        return b*(S*S-T*T)+2*h*S*T+u*W*W
    def param(i,S,t):
        Y,Z,W = map(f,T[i])
        assert W and not q(i,Y,Z,W)
        F = q(i,S,t,0)
        twoB = q(i,S+Y,t+Z,W)-F
        P = (F*Y-twoB*S,F*Z-twoB*t,F*W)
        assert not q(i,*P)
        return P[:2]
    for i in (0,1):
        for S,t in [(1,0),(0,1),(1,1)]:  # determine the binary quadratics
            for vec,coord in zip(binaries[i],param(i,S,t)):
                u,l,m = map(f,vec)
                assert not (coord-u*S*S-l*S*t-m*t*t)
    def member(lam):
        # Original 4-by-4 pencil by polarization of the quadratic maps.
        M = [[K.zero]*4 for _ in range(4)]
        for i in (0,1):
            def evalQ(S,t):
                y,z=param(i,S,t)
                return (1 if i==0 else -D)*(y-lam*z)
            A,C=evalQ(1,0),evalQ(0,1)
            H=(evalQ(1,1)-A-C)/2
            M[2*i][2*i],M[2*i+1][2*i+1]=A,C
            M[2*i][2*i+1]=M[2*i+1][2*i]=H
            u = forms[i][2]
            assert not (A*C-H*H-(1 if i==0 else D**2)*u*f(T[i][2])**2*q(i,lam,1,0))
        return M
    for z in range(3):  # coefficient check of the degree-two determinant identity
        member(K.convert(z))
    b,h,_=forms[j]
    lam=(-h+k*rho)/b
    assert not q(j,lam,1,0) and q(1-j,lam,1,0)
    M=member(lam)
    assert rank(M)==3
    L=[ext(z) for z in cones[j][1]]
    cut=next(i for i,t in enumerate(L) if t)
    basis=[]
    for i in range(4):
        if i==cut:
            continue
        u=[K.zero]*4
        u[i]=K.one
        u[cut]=-L[i]/L[cut]
        basis.append(u)
    R=restrict(M,basis)
    assert rank(R)==1  # twice a line on the plane
    # Negative control. Perturb one coefficient in the restriction basis.
    # A nontangent plane cuts the cone in rank 2 or 3.
    bad=[u[:] for u in basis]
    bad[0][cut]+=K.one
    assert rank(restrict(M,bad))>1
    row=next(u for u in R if any(u))
    k0=next(i for i,t in enumerate(row) if t)
    line=[[z-(row[i]/row[k0])*w for z,w in zip(u,basis[k0])]
          for i,u in enumerate(basis) if i!=k0]
    support=rank(restrict(member(lam+1),line))
    assert support>0
    alpha=ext(cones[j][2])
    conj=f(cones[j][2][0])-rho*f(cones[j][2][1])
    z={3:(37,79),5:(-43,-35)}[a][j]+v
    assert not (alpha*conj-v*z*z)
    print(f'{p} orbit {j} sign {eps:+}: cone rank 3, section rank 1, '
          f'residual binary rank {support}, relative norm OK, altered plane rejected')


def signs():
    # Identify the four geometric halves with the affine plane over F_2.
    # XOR is its addition, and e_2 is the alternating determinant.
    def diff(mask):
        t=0
        for i in range(4):
            if mask>>i&1:
                t ^= i
        return t
    def e2(u,w):
        return ((u&1)*(w>>1) ^ (u>>1)*(w&1))
    for m in range(16):
        if not m.bit_count()%2:
            assert diff(m)==diff(m^15)
            for i,j in combinations(range(4),2):
                assert e2(diff(m),i^j)==((m>>i ^ m>>j)&1)
        for perm in permutations(range(4)):
            def apply(a):
                return sum((a>>i&1)<<perm[i] for i in range(4))
            even=m^(m.bit_count()%2)
            assert diff(m^apply(m))==(diff(even^apply(even)) ^
                                     (perm[0] if m.bit_count()%2 else 0))
    print('All four-letter masks and permutations satisfy the Weil-pairing '
          'sign test and odd-change boundary identity.')


if __name__=='__main__':
    raw_data={a:raw(a) for a in (3,5)}
    for a in (3,5):
        for j in (0,1):
            for eps in (1,-1):
                check(a,j,eps)
    signs()
