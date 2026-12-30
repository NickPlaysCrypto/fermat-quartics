"""Exact checks for the two-cover descent. Work in rational polynomials and finite fields."""
if not __debug__:
    raise SystemExit("Assertions required. Use ordinary Python.")
from itertools import product
from math import gcd
import sympy as S
from liftsearch import coeff, prime, triple

def projective(a,b,q,twist):
    assert prime(q)
    residues={x*x%q for x in range(q)}
    return [(r,s) for r,s in [(1,0)]+[(x,1) for x in range(q)]
            if all(c*f%q in residues for c,f in zip(twist,triple(a,b,r,s),strict=True))]

def check(a,b,aux,root11):
    p,h,m,A,B,t,u=coeff(a,b)
    assert p in (4177,4721) and prime(p) and p%16==1
    assert gcd(A,B)==1 and A*B%p and h*h-2*m*m==p
    assert A==h+2*m and B==h-2*m and t*t-2*p==2*A*A and u*u-2*p==2*B*B
    X,Y,r,s,Z=S.symbols('X Y r s Z')
    V0=X*Y
    D0=X**2+Y**2
    U=(h*D0-2*m*V0)/p
    V=(m*D0-h*V0)/p
    assert S.expand(p*(U**2-2*V**2)-X**4-Y**4)==0
    assert S.expand(h*U-2*m*V-D0)==S.expand(m*U-h*V-V0)==0
    ratios={x*pow(y,-1,p)%p for x,y in [(a,b),(b,a)]}
    assert ratios|{(-z)%p for z in ratios}=={z for z in range(p) if pow(z,4,p)==p-1}
    assert len(ratios)==2
    for k in ratios:
        assert all(F.subs({X:k,Y:1}).is_integer for F in (U,V))
    assert S.expand(A*U-t*V-(X+Y)**2)==S.expand(B*U-u*V-(X-Y)**2)==0
    assert all((x**4+y**4-p*z**4)%16 or
               (z%2 and (x+y)%2 and (h*(x*x+y*y)-2*m*x*y)%4==1 and (m*(x*x+y*y)-h*x*y)%2==0)
               for x,y,z in product(range(16),repeat=3) if x%2 or y%2)
    assert S.expand((r*r+2*s*s)**2-2*(2*r*s)**2-(r*r-2*s*s)**2)==0
    f,g,l=triple(a,b,r,s)
    assert S.expand(f-A*(r*r+2*s*s)+t*2*r*s)==S.expand(g-B*(r*r+2*s*s)+u*2*r*s)==0
    assert S.expand(A*f-(A*r-t*s)**2+2*p*s*s)==S.expand(B*g-(B*r-u*s)**2+2*p*s*s)==0
    F,G,C=[z.subs(s,1) for z in (f,g,l)]
    assert [S.discriminant(z,r) for z in (F,G,C)]==[8*p,8*p,8]
    assert [S.resultant(y,z,r) for y,z in [(F,G),(F,C),(G,C)]]==[128*p*p,-16*p,-16*p]
    assert gcd(t,A)==gcd(u,B)==1 and (t*B-u*A)%p==0
    # 2-adic possibilities for primitive inputs on the genus-two curve.
    seen=set()
    for R,T in product(range(8),repeat=2):
        if R%2==T%2==0:continue
        vals=triple(a,b,R,T)
        if R%2==0:
            assert all(v%4==2 for v in vals)
        else:
            assert [v%8 for v in vals]==[7 if T%2 else 1]*3
        seen.add((R%2,T%2,tuple(v%8 for v in vals)))
    # p-adic valuations of A and B have the same parity.
    double=t*pow(A,-1,p)%p
    assert double==u*pow(B,-1,p)%p and double**2%p==2
    assert all((val%p==0 and val%(p*p)) for val in triple(a,b,double,1)[:2])
    print(p,'common double root at p',double)
    norms=[x for x in product((1,p),repeat=3) if x.count(p)%2==0 and x[0]==x[1]]
    assert norms==[(1,1,1),(p,p,1)]
    assert pow(p,(aux-1)//2,aux)==aux-1
    assert not projective(a,b,aux,(p,p,1))
    assert projective(a,b,aux,(1,1,1))
    print('  (p,p,1) rejected in P1 mod',aux,'over all',aux+1,'residues')
    # Choose the integral branch at 11, rationalizing alpha when 11 | A.
    q=11
    assert pow(root11,2,q)==2*p%q and pow(2,5,q)==q-1 and pow(p,5,q)==q-1
    al=2*A*pow(t-root11,-1,q)%q
    be=(u+root11)*pow(B,-1,q)%q
    assert (al,be)==({4177:(0,9),4721:(10,4)}[p])
    candidates=projective(a,b,q,(1,1,1))
    assert candidates==[(1,0),(6,1)]
    tests=[(R-al*T)*(R-be*T)%q for R,T in candidates]
    assert all(pow(d,5,q)==1 for d in tests)
    print('  mod 11',candidates,'roots',al,be,'products',tests)
    # Enumerate supported rational scalar representatives after removing squares.
    # Bits encode sign, 2 and p. At 11 the sign is common and the 2 and p bits
    # are both nonsquares. The diagonal acts simultaneously on all three.
    def sign(x):return x&1
    def tag(x):return ((x>>1)^(x>>2))&1
    def orbit(x,y,z):
        return min(((x^d)&1,tag(x^d),(y^d)&1,tag(y^d),(z^d)&1,(z^d)>>2)
                   for d in range(8))
    classes={(x,y,z) for x,y,z in product(range(8),repeat=3) if sign(x)==sign(y)==sign(z)}
    pre={orbit(*c) for c in classes}
    post={orbit(x,y,z) for x,y,z in classes if tag(x)==tag(y)}
    assert len(pre)==2 and post=={(0,0,0,0,0,0)}
    print('  scalar orbits before/after 11',len(pre),len(post))
    # Real branch ordering, the exact elliptic transformation, and finite exclusion.
    w=S.sqrt(2*p)
    al=(t+w)/A
    be=(u+w)/B
    d=al-be
    j=S.expand(al**2-2)
    e=S.expand(j*d)
    H=S.expand(j+2*al*d)
    J=S.expand(e*(2*al+d))
    assert t>0>u and 2*A*A<t*t and 2*B*B<u*u
    # Clear (r-alpha)^4 from the cubic identity for x=e/(r-alpha).
    assert S.expand(e**2*(r-be)*(r**2-2)-e**3-H*e**2*(r-al)-J*e*(r-al)**2-e**2*(r-al)**3)==0
    assert S.expand(4*(H**2*J**2-4*J**3-4*H**3*e**2-27*e**4+18*H*J*e**2))!=0
    assert S.expand(-j**3+H*j**2-J*j+e**2)==0
    xt=S.expand(d*d-H+j)
    assert xt==S.expand(-d*(al+be)) and xt!=0 and e!=0
    assert S.expand((2*m-h*al)*xt-h*e)==0
    assert triple(a,b,2*m,h)==(2*p*B,2*p*A,-2*p)
    ans={(i*x,k*y,1) for x,y in [(a,b),(b,a)] for i,k in product((-1,1),repeat=2)}
    assert len(ans)==8 and all(x**4+y**4==p*z**4 for x,y,z in ans)
    assert ans=={(i*(A0+B0)//2,k*(A0-B0)//2,1)
                 for A0,B0 in product([a+b,-a-b],[a-b,b-a]) for i,k in product([-1,1],repeat=2)}
    print('  finite image',str(S.Rational(2*m,h)), 'C at cleared image',-2*p,'chart points',sorted(ans))
if __name__=='__main__':
    check(3,8,5,4)
    check(5,8,13,2)
