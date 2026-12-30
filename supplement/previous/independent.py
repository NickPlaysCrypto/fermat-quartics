"""ZIP-only audit. No code or expected output imported from the packet."""
import json
from dataclasses import dataclass
from itertools import combinations, product
from functools import cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O, -OO or PYTHONOPTIMIZE.")

from sympy import sqrt_mod, I, sqrt, expand  # noqa: E402 - check the interpreter before loading SymPy

packet=Path("quartic881-review")
tex=(packet/"quartic881.tex").read_text()
# Extract the two planes directly from their typeset table.
tab=tex.split(r"\section{The four halves")[1].split(r"\midrule",1)[1].split(r"\bottomrule")[0]
data=[[int(i.replace("$","")) for i in line.split("&")[-4:]]
      for line in tab.replace(r"\\","").splitlines() if "&" in line]
assert len(data)==8
p=881
@dataclass(frozen=True)
class Z:
    a:int
    b:int=0
    def __add__(x,y):
        if isinstance(y,int):return Z(x.a+y,x.b)
        return Z(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return Z(-x.a,-x.b)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return y+(-x)
    def __mul__(x,y):
        if isinstance(y,int):return Z(x.a*y,x.b*y)
        return Z(x.a*y.a+p*x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def norm(x):return x.a*x.a-p*x.b*x.b
    def at(x,r):return x.a+x.b*r
    def mod(x,m):return Z(x.a%m,x.b%m)
v=Z(0,1)
delta=2*v*(v+9)
a=2*v*(v-71); b=64*v
d=6946-142*v; twist=8810-300*v
R=((5*v-155,Z(80),8*v-192),(103-37*v,342+38*v,38*v))
def f(j,y,z):
    return (b*(y*y-z*z)+2*a*y*z if not j else (a-b)*(y*y-z*z)-2*(a+b)*y*z)
def projection(j,s,t):
    y,z,h=R[j]
    c=f(j,s,t)
    bilinear=f(j,s+y,t+z)-f(j,y,z)-c
    return (c*y-bilinear*s,c*z-bilinear*t)
def Q(P):
    L=projection(0,*P[:2]); H=projection(1,*P[2:])
    return tuple(t-twist*u for t,u in zip(L,H))
def det(A,B):return A[0]*B[1]-A[1]*B[0]
def jac(P):
    a=Q(P)
    for i in range(4):
        U=[Z(int(j==i)) for j in range(4)]
        yield tuple(h-k-l for h,k,l in zip(Q([x+y for x,y in zip(P,U)]),Q(U),a))
def plane(j,P):
    A,B,C,D=(sum(x*k for x,k in zip(P,row)) for row in zip(*data[j*4:j*4+4]))
    return A+B*v,C+D*v
D=(1217-41*v,2434-82*v)
A=-(89+3*v)*(7272+245*v)*(30+v)
B=(7272+245*v)*(653+22*v)
G=[(A*(-6312-104*v),A*(18891+643*v)),(B*(-1578+138*v),B*(3679+121*v))]
H=-2155904+98944*v
for j,(g,h) in enumerate(G):
    c=(4*A,B)[j]
    assert g*g-D[j]*h*h==c*c*H
    y,z,w=R[j]
    assert f(j,y,z)+(2*delta,-d)[j]*w*w==Z(0)
assert d.norm()==2**13*61**2 and [t.norm() for t in D]==[128,512]

def ordq(n,q):
    if n==0:return 100000
    k=0
    while n%q==0:k+=1;n//=q
    return k
def root881(d):
    m=p**20
    x=Z(int(sqrt_mod(d.a,p)))
    for _ in range(8):
        inv=Z(x.a,-x.b)*pow(x.norm(),-1,m)
        x=((x+d*inv)*pow(2,-1,m)).mod(m)
    assert (x*x-d).mod(m)==Z(0)
    return x
# For Q2 and Q2(sqrt2) classify units by explicit residues modulo 8
# and (sqrt2)^5 respectively. Test aX^2+bY^2=Z^2 in these rings.
def times(x,y,t):
    a,b=x;c,d=y
    return a*c+t*b*d,a*d+b*c
def red(x,t):return x[0]%8,x[1]%(4 if t==2 else 1)
@cache
def squares(t):
    return {(red(times(x,x,t),t),x[0]%2) for x in product(range(8),range(4 if t==2 else 1))}
def strip2(x,t):
    a,b=x
    if t==2:
        m=min(2*ordq(a,2),2*ordq(b,2)+1)
        if m%2:a,b=b,a//2
        e=m//2
    else:
        assert b==0
        e=m=ordq(a,2)
    assert e<1000
    return m,red((a>>e,b>>e),t)
def square2(x,t):
    m,u=strip2(x,t)
    return m%2==0 and (u,1) in squares(t)
@cache
def conic(A,B,t):
    m,a=A;n,b=B
    if m and n:
        # (a,b)=(a,-ab), dropping the common uniformizer square
        b=red(tuple(-z for z in times(a,b,t)),t);n=0
    pi=(0,1) if t==2 else (2,0)
    X=times(a,pi,t) if m else a; Y=times(b,pi,t) if n else b
    for (x,i),(y,j) in product(squares(t),repeat=2):
        u=times(X,x,t);w=times(Y,y,t)
        h=red((u[0]+w[0],u[1]+w[1]),t)
        for k in [0,1]:
            if (h,k) in squares(t) and ((i and not m) or (j and not n) or k):
                return 0
    return 1
def hilbert2(x,y,t):
    def cls(w):
        m,a=strip2(w,t)
        return m%2,a
    return conic(cls(x),cls(y),t)

def evaluate(q,r,points,worked=False):
    name=(q,0 if r is None else r%(256 if q==2 else q))
    N=6 if worked else 80 if q==2 else 30
    if q!=p:assert ordq(r*r-p,q)>=N+(12 if q==2 else 0)
    def valuation(x):
        if q!=p:return ordq(x.at(r),q)
        return min(2*ordq(x.a,p),2*ordq(x.b,p)+1)
    # components ordered with split signs adjacent
    components=[]
    for j,h in enumerate(D):
        if q==p:
            z=root881(h)
            components.extend([(j,p,z),(j,p,-z)])
        elif q==2:
            d=h.at(r);k=ordq(d,2); assert k<=7 and (d>>k)%8==1
            z=int(sqrt_mod(d>>k,2**96))<<(k//2)
            assert (z*z*(1+k%2)-d)%2**90==0
            if k%2:components.append((j,2,z))
            else:components.extend([(j,0,z),(j,0,-z)])
        else:
            d=h.at(r);assert d%q
            if pow(d,(q-1)//2,q)==1:
                z=int(sqrt_mod(d,q**N))
                assert (z*z-d)%q**N==0
                components.extend([(j,0,z),(j,0,-z)])
            else:components.append((j,d,None))
    def specialize(i,x):
        j,t,z=components[i];a,b=x
        if q==p:
            u=a+b*z;return u.a,u.b
        c,e=a.at(r),b.at(r)
        if not t:return c+e*z,0
        if q==2:return c,e*z
        return c,e
    def odd(x,t):
        a,b=x
        if t==q:
            m=min(2*ordq(a,q),2*ordq(b,q)+1)
            assert m<N
            u=(b if m%2 else a)//q**(m//2)
        elif t:
            m=min(ordq(a,q),ordq(b,q))
            assert m<N
            u=(a*a-t*b*b)//q**(2*m)
        else:
            assert b==0
            m=ordq(a,q);assert m<N
            u=a//q**m
        assert u%q
        return m,int(pow(u,(q-1)//2,q)!=1)
    vals=[]; records=[]; precisions=[]
    for P in points:
        assert min(valuation(x) for x in P)==0
        n=min(N,*map(valuation,Q(P)))
        C=list(jac(P))
        h=min(valuation(det(a,b)) for a,b in combinations(C,2))
        assert n>2*h
        bound=n-h
        if worked:
            assert n==6 and valuation(det(*C[:2]))==2
            bound=4
        precisions.append(bound)
        bits=[];w=[]; orders=[]
        for i,(j,t,z) in enumerate(components):
            g=specialize(i,G[j]);u=specialize(i,plane(j,P))
            if q==2:
                e=2 if t==2 else 1
                mg=strip2(g,t)[0];mu=strip2(u,t)[0]
                assert mg+2*e+1<=e*N and mu+2*e+1<=e*bound
                bits.append(hilbert2(g,u,t))
            else:
                mg,sg=odd(g,t);mu,su=odd(u,t)
                assert mu<bound
                if q!=p:assert mg%2==0
                f=2 if t and t!=p else 1
                bits.append((mg*su+mu*sg+mg*mu*((q**f-1)//2))%2)
            orders.append((mg,mu))
            w.append((g,u))
        if worked:
            assert sorted((z%19,w[i][0][0]%19) for i,(_,t,z) in enumerate(components) if not t)==[(5,8),(14,17)]
            assert orders==[(0,1),(0,1),(0,2)] and sum(bits)==1
        vals.append(sum(bits)%2); records.append(w)
    assert len(set(vals))==1
    matches=[]
    if q in [2,p]:
        for b,W in enumerate(records):
            z=[times(g,times(u,y,t),t) for (_,t,_),(g,u),(_,y) in zip(components,records[0],W)]
            c=next(x for (_,t,_),x in zip(components,z) if t!=2)
            ok=True
            for (_,t,_),x in zip(components,z):
                y=times(x,c,t)
                if q==2:ok &= square2(y,t)
                else:
                    m,s=odd(y,t)
                    ok &= (m%2==0 and s==0)
            if ok:matches.append(b)
        assert matches
        assert (0 in matches)==(name in [(2,153),(881,0)])
    print(name,'tuples',len(points),'min Hensel precision',min(precisions),'value',vals[0],'matches',matches)
    return name,vals[0]

def pairing():
    rows=json.loads((packet/'alternate/witnesses.json').read_text())
    V=dict(evaluate(q,r,[[Z(*x) for x in P] for P in W]) for q,r,W in rows)
    assert len(V)==17 and sum(len(W) for q,r,W in rows)==53
    assert {k for k,t in V.items() if t}=={(2,153),(2,103),(5,4),(19,11),(881,0)}
    print('Worked example:')
    assert evaluate(19,46060856,[[Z(x) for x in (160474,2315625,1334869,149410)]],True)==((19,11),1)
    print('All higher finite bits agree. The diagonal test also passes at the two stated places.')

def appendix():
    H=lambda t:1681*t**4+1440*t**3+972*t**2-2880*t+6724
    T=[(-360+1762*i+(40-9*i)*r)/1681 for i,r in product((I,-I),(sqrt(1762),-sqrt(1762)))]
    assert all(expand(H(t))==0 for t in T) and len(set(map(expand,T)))==4
    for l,i,r,w,A,B,C in [(89,34,31,40,1,1,0),(97,22,4,17,0,1,1),(137,37,23,51,1,1,1)]:
        assert (i*i+1)%l==(r*r-1762)%l==(w*w+2)%l==0
        t=(-360+1762*i+(40-9*i)*r)*pow(1681,-1,l)%l
        z=(9-20*w)*r*(-89-84*i+2*r+2*i*r)
        assert [pow(x,(l-1)//2,l) for x in [(25+16*i)*z,(1+i)*z,-H(w)*(t*t+2)]]==[(-1)**k%l for k in [A,B,C]]
    print('Appendix branch polynomial and all 9 characters agree.')
if __name__=='__main__':
    pairing()
    appendix()
