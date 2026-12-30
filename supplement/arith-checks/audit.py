"""Independent local arithmetic referee. Input files are six data files only."""
from __future__ import annotations
from ast import literal_eval
from fractions import Fraction
from itertools import product,combinations
from math import gcd,isqrt,lcm
from pathlib import Path
from time import monotonic
import hashlib, json, platform, resource, sys
if not __debug__: raise RuntimeError("Assertions required")
root = Path(__file__).resolve().parents[1]/"rank"
files = {}
def read(name):
    content=(root/name).read_bytes()
    files[name]=hashlib.sha256(content).hexdigest()
    return content.decode()

def quad(d):
    """The formal ring R[T]/(T^2-d), including towers."""
    class X:
        __slots__ = ("a","b")
        def __init__(self,a=0,b=0): self.a,self.b=a,b
        def __iter__(self): return iter((self.a,self.b))
        def __repr__(self): return f"({self.a},{self.b})"
        def __eq__(self,y):
            if not isinstance(y,X): return self.b==0 and self.a==y
            return self.a==y.a and self.b==y.b
        def __neg__(self): return X(-self.a,-self.b)
        def __add__(self,y):
            if not isinstance(y,X): return X(self.a+y,self.b)
            return X(self.a+y.a,self.b+y.b)
        __radd__=__add__
        def __sub__(self,y): return self+(-y)
        def __rsub__(self,y): return -self+y
        def __mul__(self,y):
            if not isinstance(y,X): return X(self.a*y,self.b*y)
            return X(self.a*y.a+d*self.b*y.b, self.a*y.b+self.b*y.a)
        __rmul__=__mul__
        def __pow__(self,k):
            assert k>=0
            if not k: return 1
            if k==1: return self
            t=self**(k//2)
            return (t*t)*self if k%2 else t*t
        def norm(self): return self.a*self.a-d*self.b*self.b
        def inv(self): return X(self.a,-self.b)*inverse(self.norm())
        def __truediv__(self,y): return self*inverse(y)
        def __rtruediv__(self,y): return self.inv()*y
    return X

def inverse(x):
    return Fraction(1,x) if isinstance(x,(int,Fraction)) else x.inv()
def flatten(x):
    if type(x)==int or type(x)==Fraction: return [x]
    return flatten(x.a)+flatten(x.b)
def clear(xs):
    vs=[y for x in xs for y in flatten(x)]
    den=lcm(*(v.denominator for v in vs))
    scale=Fraction(den,gcd(*(int(v*den) for v in vs)))
    def integer(y):
        assert y.denominator==1
        return int(y)
    def primitive(x):
        return type(x)(*(F(*(integer(v*scale) for v in t)) for t in x))
    return [primitive(x) for x in xs]
def support(n):
    assert n and int(n)==n
    n=abs(int(n)); out=set()
    for q in range(2,10001):
        if n==1: break
        if n%q: continue
        out.add(q)
        while n%q==0: n//=q
    assert n==1,n
    return out

def transfer(a):
    w=quad(2*p)(0,1)
    c,m,h=64-a*a,8*a,64+a*a
    A=(w+2*(h+m))/(a+8)**2
    B=(w-2*(h-m))/(a-8)**2
    D=p-m*w; t=A*A-2; E=(A-B)*t; s=Fraction(-c,2)
    assert (A*A+2)*(a+8)**2==4*(h+m)*A
    assert (B*B+2)*(a-8)**2==-4*(h-m)*B
    for X in range(4):
        x=s*s*(X+t)
        old=X**3+(t+2*A*(A-B))*X**2+E*(3*A-B)*X+E**2
        assert old*s**6==x*(x*x+2*D*x-D*D)
    assert D.norm()==p*c*c and delta.norm()==8*p*m*m
    L=quad(2*p)
    u=L(F(p),F(-m))
    assert (u+c*v)**2==u*delta
    x,y=-4*m*m,4*m*h*(v+c)
    assert y*y==x*(x*x+2*delta*x-delta*delta)
    z=2*delta*(h+v)/(a*a)
    assert (z*delta/m)**2==z*(z*z-4*delta*z+8*delta*delta)
    assert (z*z-4*delta*z+8*delta*delta)/(4*z)==-delta*delta/x
    assert z.norm()==(8*64)**2*p
    unit=(F(4705982784845200596839958307656,72814537696742108814167666009) if a==3
          else F(31741837309872686688568,461971369504176567625))
    assert unit.norm()==-1
    return int(z.norm())

def coeffs(f):
    x=f(1,0); y=f(0,1)
    return (x,f(1,1)-x-y,y)
def data(a):
    if a==3:
        d,r,s,k=4482+14*v,-2*(7+v),-32,-2
        D=20885-173*v
        T=[(-3329-7*v,-100+4*v,F(96)),(F(9),F(4),F(1))]
        al=[(v*(605+5*v),6*v,37+v),(485+11*v,F(3),79+v)]
    else:
        d,r,s,k=5350+50*v,25+v,2,1
        D=-23605+115*v
        T=[(-2+2*v,-1486-114*v,49+v),(43735+35*v,F(18340),F(524))]
        al=[(v*(905+17*v),22*v,-43+v),(937+29*v,F(22),-35+v)]
    assert r*r+s*s==d*k*k and d.norm()==2*(3104 if a==3 else 2900)**2
    def f(j,y,z):
        return (r-s)*(y*y-z*z)-2*(r+s)*y*z if j else F(s)*(y*y-z*z)+2*r*y*z
    def P(j,x,y):
        Y,Z,W=T[j]
        g=f(j,x,y)
        h=f(j,x+Y,y+Z)-g-f(j,Y,Z)
        return g*Y-x*h,g*Z-y*h
    forms=[]
    for j in range(2):
        Y,Z,W=T[j]
        t=-d if j else 2*delta
        assert f(j,Y,Z)+t*(W*W)==0 and W!=0
        forms.append([coeffs(lambda x,y: P(j,x,y)[i]) for i in range(2)])
    # Quartic determinant via its two binary blocks.
    def det(j,l):
        a,b,c=(l*(-z)+y for y,z in zip(*forms[j]))
        return 4*a*c-b*b
    def pencil_coeff(j):
        b=det(j,0); a=det(j,1); c=det(j,-1)
        return ((a+c)/2-b,(a-c)/2,b)
    g0,g1=map(pencil_coeff,(0,1))
    # Omitting the unit factor D^2, included separately.
    aa,bb,cc,dd,ee=[sum(x*y for i,x in enumerate(g0) for j,y in enumerate(g1) if i+j==k)
                    for k in range(5)]
    I=12*aa*ee-3*bb*dd+cc**2
    J=72*aa*cc*ee+9*bb*cc*dd-27*aa*dd**2-27*bb**2*ee-2*cc**3
    disc=(4*I**3-J**2)/27
    S={"twist":support(D.norm()),"binary_discriminant":support(disc.norm()),
       "letters":support(2*d.norm()),"reduction":{2,p}}
    planes=[]
    for j in range(2):
        B=(1+j)*d; K=quad(B)
        alpha=K(*al[j][:2])
        assert alpha.norm()==v**(3-2*j)*al[j][2]**2
        S[f"alpha{j}"]=support(alpha.norm().norm())
        A,H,G=coeffs(lambda x,y:f(j,x,y))
        l=K(-H/2,F(k))/A
        assert l*l*A+l*H+G==0 and det(j,l)==0 and det(1-j,l)!=0
        blocks=[]
        for a0 in range(2):
            blocks.append([(l*(-z)+y) for y,z in zip(*forms[a0])])
        c,m,n=blocks[j]
        assert c!=0 and m==-2*l*c and n==l*l*c
        i=1-j
        C,M,N=blocks[i]
        assert C!=0
        raw=literal_eval(read(f"sol{p}_{j}.txt"))
        U,V,W=[K(F(*a1),F(*b1)) for a1,b1 in raw]
        assert any(u!=0 for u in [U,V,W])
        # Lift the submitted point to the actual quadric and polarize it directly.
        pt=[None]*4
        pt[2*j:2*j+2]=[W*(1 if j else D),K(F(),F())]
        t=V/T[i][2]
        pt[2*i:2*i+2]=[(U-M*t/2)/C,t]
        def cone(x):
            return sum((x[2*h]**2*aa +x[2*h]*x[2*h+1]*bb +x[2*h+1]**2*cc)*(-D if h else 1)
                       for h,(aa,bb,cc) in enumerate(blocks))
        assert cone(pt)==0
        scaling=C if j else -C/D
        polar=[]
        for h in range(4):
            unit=[int(r0==h) for r0 in range(4)]
            polar.append((cone([x+t for x,t in zip(pt,unit)])-cone(unit))*scaling/2)
        L=clear(polar)
        assert sum(u*x for u,x in zip(L,pt))==0 and any(t!=0 for t in L)
        S[f"content{j}"]=support(gcd(*(t.norm().norm() for t in L)))
        planes.append((B,alpha,L))
    return S,forms,D,planes

def setup(a):
    global p,v,delta,F
    p=a**4+8**4
    assert support(p)=={p} and p%8==1
    F=quad(p); v=F(0,1); delta=2*v*(v+64-a*a)
def val(n,q):
    if n==0: return 100000
    if q==2: return (n&-n).bit_length()-1
    t=0
    while n%q==0: t+=1; n//=q
    return t

def residue_root(n,q):
    return next((i for i in range(1,q) if (i*i-n)%q==0),None)
def lift(n,q,N):
    # An integer square root of a unit modulo q^N, one digit at a time.
    if q==2:
        if n%8!=1: return None
        y=1
        for k in range(3,N):
            if (y*y-n)>>k&1: y+=1<<(k-1)
    else:
        y=residue_root(n,q)
        if y is None: return None
        inv=pow(2*y,-1,q)
        for k in range(1,N):
            y+=q**k*((n-y*y)//q**k*inv%q)
    assert (y*y-n)%q**N==0
    return y
def place_roots(q):
    if q==p:return [None]
    y=lift(p,q,128 if q==2 else 32)
    assert y is not None and 2*y%(4 if q==2 else q)
    return [y,-y]
def name(q,r):return str(p) if r is None else f"{q}.{r%(256 if q==2 else q)}"
def oddbit(x,q):
    z=pow(x,(q-1)//2,q)
    assert z in (1,q-1)
    return int(z!=1)
def basis(classes,matrix):
    # Bilinearity in chosen square-class coordinates.
    x,y=classes
    return sum((x>>i&1)*(y>>j&1)*z for i,row in enumerate(matrix) for j,z in enumerate(row))%2

class Local:
    def __init__(self,q,r,d=0):
        self.q=q; self.r=r; self.d=d; self.K=quad(d)
        self.e=2 if d==q else 1
        self.f=2 if d!=q and d!=0 else 1
        self.pi=self.K(0,1) if self.e==2 else self.K(q)
        self.margin=10**6
        self.N=80 if q==2 else 24
        if q==2:
            # Unit squares modulo pi^(2e+1), from the full unit ring.
            self.mod=(8,4) if self.e==2 else (8,1)
            self.square_res={self.res(self.K(a,b)**2) for a in range(1,8,2)
                             for b in range(self.mod[1])}
            g=[self.K(-1), self.pi, self.K(5)]
            if d==2: g.insert(2,1+self.pi)
            self.generators=g
            self.masks=[self.K(1)]
            for u in g: self.masks+=[z*u for z in self.masks]
            for i,z in enumerate(self.masks):assert self.cls(z)==i
    def res(self,x):return (x.a%self.mod[0],x.b%self.mod[1])
    def base(self,x):
        if type(x)==int:return self.K(x)
        a,b=x
        return self.K(a,b) if self.r is None else self.K(a+b*self.r)
    def order(self,x):
        if self.d==0:assert x.b==0
        return min(val(x.a,self.q)*self.e,val(x.b,self.q)*self.e+(self.e-1))
    def unit(self,x):
        t=self.order(x)
        assert t<1000
        c=self.q**(t//self.e)
        y=self.K(x.a//c,x.b//c)
        if t%self.e: y=self.K(y.b,y.a//self.q)
        assert self.order(y)==0 and y*self.pi**t==x
        return y
    def sqrt_unit_ram(self,x):
        assert self.d==self.q==p and self.order(x)==0
        y=residue_root(x.a,p)
        if y is None:return None
        inv=pow(2*y,-1,p)
        y=self.K(y)
        for k in range(1,56):
            diff=x-y*y
            c=(diff.b if k%2 else diff.a)//p**(k//2)
            y+=self.pi**k*(c*inv%p)
        assert self.order(y*y-x)>=56
        return y
    def cls(self,x,prec=None):
        t=self.order(x)
        h=self.e*self.N if prec is None else min(prec,self.e*self.N)
        margin=h-t-(2*self.e+1 if self.q==2 else 1)
        assert margin>=0,(name(self.q,self.r),self.d,h,t)
        self.margin=min(self.margin,margin)
        if self.q==2:
            good=[i for i,u in enumerate(self.masks) if self.order(u*x)%2==0 and
                  self.res(self.unit(u*x)) in self.square_res]
            assert len(good)==1
            return good[0]
        u=self.unit(x)
        if self.f==1:bit=oddbit(u.a,self.q)
        else:
            # Residue exponentiation in F_(q^2), not a norm formula.
            z=self.K(1)
            for b in bin((self.q**2-1)//2)[2:]:
                z=z*z
                if b=="1": z=z*u
                z=self.K(z.a%self.q,z.b%self.q)
            assert z.b==0 and z.a in [1,self.q-1]
            bit=int(z.a!=1)
        return (t&1)+2*bit
    def symbol(self,x,y):
        if self.q==2:
            if self.d==0:mat=[[1,0,0],[0,0,1],[0,1,0]]
            else:mat=[[0,1,1,0],[1,1,1,1],[1,1,1,0],[0,1,0,0]]
        else:mat=[[(self.q**self.f-1)//2%2,1],[1,0]]
        return basis((x,y),mat)

def extensions(q,r,planes):
    # At odd nonsplit places use an independent nonsquare residue generator.
    out=[]
    for j,(B,alpha,L) in enumerate(planes):
        if q==p:
            loc=Local(q,r,q)
            u=loc.sqrt_unit_ram(loc.base(B))
            assert u is not None
            branches=[u,-u]
        else:
            n=B.a+B.b*r
            t=val(n,q)
            assert t<16 and (q==2 or t%2==0)
            unit=n//q**t
            if q==2 and t%2:
                loc=Local(q,r,2)
                y=lift(unit,2,115)
                assert y
                branches=[loc.pi*y*2**(t//2)]
            else:
                y=lift(unit,q,115 if q==2 else 32)
                if y is not None:
                    loc=Local(q,r)
                    u=loc.K(y*q**(t//2))
                    branches=[u,-u]
                else:
                    assert q!=2
                    d=next(i for i in range(2,q) if oddbit(i,q))
                    loc=Local(q,r,d)
                    h=lift(unit*pow(d,-1,q**32),q,32)
                    branches=[loc.K(0,h*q**(t//2))]
        for u in branches:
            assert loc.order(u*u-loc.base(B))>loc.N*loc.e+loc.order(2*u)
            def emb(x):return loc.base(x.a)+u*loc.base(x.b)
            val_a=loc.order(emb(alpha))
            out.append((loc,j,loc.cls(emb(alpha)),[emb(x) for x in L],val_a))
    return out
def finite(q,r,points,forms,D,planes):
    ls=extensions(q,r,planes); bc=Local(q,r,p if q==p else 0)
    assert len(set(repr(z) for z in points))==len(points)>0
    ac=[a for loc,j,a,L,h in ls]; av=[h for loc,j,a,L,h in ls]
    if q not in (2,p):assert len({h%2 for h in av})==1
    tangents=[]; results=[]
    # The smaller, packet-specific precision cap is also imposed.
    digits=bc.N
    if q not in (2,p):
        digits=min(24-val((B.a+B.b*r),q)//(2 if l.d==0 else 1)
                   for l,j,_,_,_ in ls for B in [planes[j][0]])
    min_jar=1000; min_n=1000; max_h=0
    for pt in points:
        P=[F(*t) for t in pt]
        def equation(Z):
            return [sum((aa*Z[2*j]**2+bb*Z[2*j]*Z[2*j+1]+cc*Z[2*j+1]**2)
                        *(-D if j else 1) for j in range(2)
                        for aa,bb,cc in [forms[j][i]]) for i in range(2)]
        def order(x):return bc.order(bc.base(x))
        assert min(map(order,P))==0
        Q=equation(P)
        n=min(digits,*map(order,Q))
        cols=[]
        for i in range(4):
            e=[int(k==i) for k in range(4)]
            shift=equation([x+t for x,t in zip(P,e)])
            cols.append([b-a-c for a,b,c in zip(Q,shift,equation(e))])
        h=min(order(a*d-b*c) for (a,b),(c,d) in combinations(cols,2))
        assert n>2*h
        min_jar=min(min_jar,n-2*h); min_n=min(min_n,n); max_h=max(max_h,h)
        tangent=[]; contributions=[]
        for loc,j,a,L,_ in ls:
            t=loc.cls(sum(x*loc.base(y) for x,y in zip(L,P)),(n-h)*loc.e//bc.e)
            tangent.append(t); contributions.append(loc.symbol(t,a))
        results.append(contributions);tangents.append(tangent)
    signs={sum(z)%2 for z in results}
    assert len(signs)==1
    hit=None
    G=[F(-1),F(2),F(5)] if q==2 else [v if q==p else F(q),F(next(k for k in range(2,q) if oddbit(k,q)))]
    scalars=[F(1)]
    for g in G:scalars.extend([u*g for u in scalars])
    for i,P in enumerate(tangents):
        for t in scalars:
            target=[a^x^l.cls(l.base(t)) for (l,j,a,L,h),x in zip(ls,P)]
            if target in tangents:
                idx=tangents.index(target)
                hit=dict(scalar=list(t),indices=[i,idx],L_first=P,L_second=target)
                break
        if hit:break
    if q in (2,p):assert hit
    return dict(count=len(points),minN=min_n,maxH=max_h,min_N_minus_2H=min_jar,
                margin=min(l.margin for l,j,a,L,h in ls),
                factors=[(j,l.e,l.f) for l,j,a,L,h in ls],orders=av,alpha=ac,
                match=hit,sample_bits=results[0],bit=signs.pop())

def all_finite(S,forms,D,planes):
    rows=json.loads(read(f"witnesses{p}.json"))
    evidence={}
    expected={name(q,r):r for q in sorted(set.union(*S.values())) for r in place_roots(q)}
    for q,r,pts in rows:
        label=name(q,r)
        assert label not in evidence
        y=expected[label]
        if q!=p:assert val(y-r,q)>=(105 if q==2 else 24)
        evidence[label]=finite(q,y,pts,forms,D,planes)
    assert set(evidence)==set(expected)
    return evidence
def sgn(x,s):
    a,b=x; b*=s
    if b<0:return -sgn(-x,s)
    if a>=0:return int(a>0 or b>0)
    return 1 if a*a<p*b*b else -1
def lower_row(H,J,T):
    Y,Z,W=T
    assert H*(Y*Y-2*Y*Z-Z*Z)==W*W
    def polar(M,N):
        y,z,t=H*M*M,-delta*N*N,H*M*N
        assert H*y*z+delta*t*t==0
        return H*(y*y-2*y*z-z*z),z,H*(Y*y-Y*z-Z*y-Z*z)
    S=support(H.norm()*J.norm()*delta.norm()*gcd(Y.norm(),Z.norm(),W.norm()))|{p,2}
    ans={}
    for s in [-1,1]:
        for m,n in product([3,13,97,1024,8192,65536,1],[2,3,1,17]):
            rad,z,L=polar(m,n)
            if sgn(rad,s)>0 and sgn(L,s):
                ans[f"R{s}"]=dict(M=m,N=n,bit=int(sgn(z*L,s)<0 and sgn(J,s)<0))
                break
        else:raise ValueError("No real solution")
    for q in sorted(S):
        for r in place_roots(q):
            loc=Local(q,r,q if q==p else 0)
            b=loc.cls(loc.base(J))
            if q not in (2,p):
                assert all(loc.order(loc.base(x))%2==0 for x in (H,J,delta))
            vals=[]
            for n,m in product(range(1,49),range(1,65)):
                if gcd(m,n)>1: continue
                rad,z,L=map(loc.base,polar(m,n))
                k=loc.order(rad)
                if k%2 or k>=loc.N-4: continue
                if q==p:
                    u=loc.sqrt_unit_ram(loc.unit(rad))
                    if u is None: continue
                else:
                    y=lift(loc.unit(rad).a,q,110 if q==2 else 30)
                    if y is None:continue
                    u=loc.K(y)
                u=u*loc.pi**(k//2)
                N=min(loc.N,loc.order(u*u-rad)); h=loc.order(2*u)
                assert N>2*h
                for sign in (-1,1):
                    f=z*(L-sign*loc.base(W)*u)
                    if loc.order(f)+(4 if q==2 else 1)>=N-h: continue
                    a=loc.cls(f,N-h)
                    vals.append(dict(M=m,N=n,sign=sign,h=h,n=N,ord=loc.order(f),classes=[a,b],
                                     bit=loc.symbol(a,b)))
                if len(vals)>=4:break
            assert len(vals)>=4 and len({t['bit'] for t in vals})==1,(p,q,r,H,J,vals)
            ans[name(q,r)]=dict(**vals[0],min_margin=loc.margin)
    assert sum(t['bit'] for t in ans.values())%2
    return ans
def first(a):
    U=v-64
    if a==3:
        J=1745-27*v
        contacts=[(89+v,F(36),-239+5*v),(3155-49*v,-71+v,-190658+2950*v)]
    else:
        J=481-7*v
        contacts=[(44+4*v,-89+v,-847+23*v),(63-v,-71+v,2886-42*v)]
    assert sorted(val(delta.a+delta.b*r,2) for r in place_roots(2))==[2,7]
    return [lower_row(U,J,contacts[0]),lower_row(J,U,contacts[1])]

# Real witnesses obtained directly from the two binary blocks using new
# rational directions. Fixed-point endpoints are rounded outwards.
scale=1<<220
class Interval:
    def __init__(self,l,h=None):
        self.l,self.h=(l*scale,l*scale) if h is None else (l,h)
        assert self.l<=self.h
    def __add__(self,y):
        if type(y)==int:y=Interval(y)
        return Interval(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __neg__(self):return Interval(-self.h,-self.l)
    def __sub__(self,y):return self+(-y)
    def __mul__(self,y):
        if type(y)==int:y=Interval(y)
        r=[a*b for a in (self.l,self.h) for b in (y.l,y.h)]
        return Interval(min(r)//scale,-(-max(r)//scale))
    __rmul__=__mul__
    def __truediv__(self,y):
        assert y.l*y.h>0
        return self*Interval(scale**2//y.h,-(-scale**2//y.l))
    def sqrt(self):
        assert self.l>0
        return Interval(isqrt(self.l*scale),1+isqrt(self.h*scale))
    def bit(self):
        assert self.l*self.h>0
        return int(self.l<0)

def real(s,forms,D,planes):
    w=s*Interval(p).sqrt()
    def R(x):return x.a+x.b*w
    def ext(u,x):return R(x.a)+R(x.b)*u
    def field_vals(L,alpha,B):
        for m in (1,-1):
            u=R(B).sqrt()*m
            yield ext(u,alpha).bit(),[ext(u,c) for c in L]
    LA=[row for B,alpha,L in planes for row in field_vals(L,alpha,B)]
    A=[x for x,L in LA]
    assert sum(A)%2==0
    for den in range(1,35):
        for num in range(-12*den,12*den+1):
            if gcd(num,den)!=1:continue
            blocks=[]
            for Y,Z in forms:
                a,b,c=(R(y*den-z*num) for y,z in zip(Y,Z))
                disc=b*b-4*a*c
                if disc.l<=0 or a.l*a.h<=0:break
                blocks.append([(-b+i*disc.sqrt())/(2*a) for i in [1,-1]])
            if len(blocks)!=2:continue
            def z(i,x):
                a,b,c=forms[i][1]
                return R(a)*x*x+R(b)*x+R(c)
            rows=[]
            for i,j in product(range(2),repeat=2):
                x,y=blocks[0][i],blocks[1][j]
                ratio=z(0,x)/(R(D)*z(1,y))
                if ratio.l<=0:continue
                for m in (1,-1):
                    t=m*ratio.sqrt(); P=[x,Interval(1),y*t,t]
                    vals=[sum(c*r for c,r in zip(P,L)) for _,L in LA]
                    if any(l.l*l.h<=0 for l in vals):continue
                    rows.append(([i,j,m],[l.bit() for l in vals]))
            if not rows:continue
            bits={sum(x*y for x,y in zip(A,T))%2 for _,T in rows}
            assert len(bits)==1
            for a,T in rows:
                for b,U in rows:
                    signs={x^y^z for x,y,z in zip(A,T,U)}
                    if len(signs)==1:
                        return dict(direction=[num,den],alpha=A,choices=[a,b],L=[T,U],
                                    common_sign=(-1)**signs.pop(),bit=bits.pop())
    raise ValueError("No certified real directions")
def run(a):
    setup(a)
    norm=transfer(a)
    S,forms,D,planes=data(a)
    lower=first(a)
    E=all_finite(S,forms,D,planes)
    R={f"R{s}":real(s,forms,D,planes) for s in [-1,1]}
    def nonzero(rows):return [k for k,t in rows.items() if t['bit']]
    summary=dict(lower=list(map(nonzero,lower)),mixed=nonzero(E|R),count=sum(x['count'] for x in E.values()),
                 min_hensel=min(t['min_N_minus_2H'] for t in E.values()),
                 min_margin=min(t['margin'] for t in E.values()))
    assert len(summary['mixed'])%2
    return dict(p=p,summary=summary,preimage_norm=norm,lower=lower,support={k:sorted(t) for k,t in S.items()},finite=E,real=R)
if __name__=="__main__":
    start=monotonic()
    runs=[run(a) for a in [3,5]]
    print(json.dumps(dict(results=runs,python=sys.version.split()[0],platform=platform.system(),
            machine=platform.machine(),files=files,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            seconds=round(monotonic()-start,4),maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))
