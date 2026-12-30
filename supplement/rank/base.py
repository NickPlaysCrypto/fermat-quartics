"""Check the chosen cover, field transfer, lower bound and the first pairing."""
from fractions import Fraction as Q
from math import gcd, isqrt
from itertools import product
import prep as g
import lower as l
from prep import at, add, sub, mul, div, sq, norm, val, sign, cl, sy, elt
if not __debug__:
    raise SystemExit("Run without -O")

def prime(p):
    return p>1 and all(p%j for j in range(2,isqrt(p)+1))

def transfer(a,b,sgn=1):
    p=a**4+b**4
    assert prime(p) and p%8==1
    c=b*b-a*a
    m=a*b
    # Biquadratic pairs of F-elements represent x+y*w, w^2=2p.
    def ext(x):
        return x if isinstance(x,tuple) and isinstance(x[0],tuple) else (elt(x),elt(0))
    def plus(*xs):
        return tuple(add(*col) for col in zip(*map(ext,xs)))
    def times(*xs):
        u,v=elt(1),elt(0)
        for x in xs:
            r,s=ext(x)
            u,v=add(mul(u,r),mul(2*p,v,s)),add(mul(u,s),mul(v,r))
        return u,v
    w=((0,0),(1,0))
    alpha=times(Q(1,(a+b)**2),plus(2*(a*a+m+b*b),w))
    beta=times(Q(1,(a-b)**2),plus(-2*(a*a-m+b*b),times(sgn,w)))
    d=plus(alpha,times(-1,beta))
    t=plus(times(alpha,alpha),-2)
    e=times(d,t)
    A=plus(t,times(2,alpha,d))
    B=times(e,plus(times(2,alpha),d))
    s=Q(-c,2)
    D=plus(p,times(-m,w))
    assert times(s*s,plus(A,times(-3,t)))==times(2,D)
    assert times(s**4,plus(B,times(-2,t,A),times(3,t,t)))==times(-1,D,D)
    assert plus(times(-1,t,t,t),times(A,t,t),times(-1,B,t),times(e,e))==ext(0)
    assert times(D,plus(p,times(m,w)))==ext(p*c*c)
    delta=mul(2,g.V,add(g.V,c))
    assert delta==g.D and norm(delta)==8*p*m*m
    z=plus(D,mul(c,g.V))
    assert times(z,z)==times(D,delta)
    # A point and an isogeny preimage after adding (0,0).
    x,y=-4*m*m,mul(4*m*(a*a+b*b),add(c,g.V))
    assert sq(y)==mul(x,add(sq(x),mul(2,delta,x),mul(-1,delta,delta)))
    X=div(sq(delta),4*m*m)
    t0=mul(Q(2,a*a),delta,add(a*a+b*b,g.V))
    assert norm(t0)==(8*b*b)**2*p
    assert add(sq(t0),mul(-4,delta,t0),mul(8,delta,delta))==mul(4,t0,X)
    assert sq(div(mul(t0,delta),m))==mul(4,t0,t0,X)
    print(p,'cover + and transfer OK, point',x,y,'preimage norm',norm(t0))

def dyadic_and_class_group():
    p=g.p
    unit={4177:(4705982784845200596839958307656,72814537696742108814167666009),
          4721:(31741837309872686688568,461971369504176567625)}[p]
    assert norm(unit)==-1
    assert len(g.rr)==2 and (g.rr[0]-g.rr[1])%4
    assert all((r*r-p)%2**110==0 for r in g.rr)
    assert sorted(val(at(g.D,r)) for r in g.rr)==[2,7]
    print(p,'negative unit and dyadic valuations OK')

def minor(h,b,contact):
    Y,Z,W=contact
    p,D=g.p,g.D
    assert mul(h,sub(sq(sub(Y,Z)),mul(2,Z,Z)))==sq(W)
    A,B=mul(h,sub(Y,Z)),mul(-1,h,add(Y,Z))
    def L(y,z):
        return add(mul(A,y),mul(B,z))
    def ordinate(y,z):
        return mul(h,sub(sq(sub(y,z)),mul(2,z,z)))
    bits={}
    for s in (-1,1):
        for m in [1,4096,65536]:
            y,z=mul(h,m*m),mul(-1,D)
            if sign(ordinate(y,z),s)>0 and sign(L(y,z),s):
                # Choose the sign of u so the two summands of the polar agree.
                bits['R'+str(s)]=int(sign(b,s)<0 and sign(mul(z,L(y,z)),s)<0)
                break
        else:raise AssertionError("real point")
    for r in g.rr:
        vals=[]
        for i in range(1,97):
            for m,n in [(i,1),(1,i)]:
                y,z=mul(h,m*m),mul(-1,D,n*n)
                t=at(ordinate(y,z),r)
                if val(t)>32 or cl(t)!=1:continue
                u=l.sqrt2(t)
                assert (u*u-t)%2**87==0
                # The true square root can be chosen congruent modulo 2^69.
                for s in (-1,1):
                    l0=at(z,r)*(at(L(y,z),r)+s*at(W,r)*u)
                    if val(l0)<60:
                        vals.append(l.hilb(l0,at(b,r),2))
            if len(vals)>=6:break
        assert len(vals)>=6 and len(set(vals))==1
        bits['2.'+str(r%256)]=vals[0]
    vals=[]
    for m in range(1,40):
        y,z=mul(h,m*m),mul(-1,D)
        t=ordinate(y,z)
        assert l.vp(t)==0
        u=l.sqrtp(t)
        if not u:continue
        assert l.vp(sub(sq(u),t))>=38
        for s in [-1,1]:
            f=mul(z,add(L(y,z),mul(s,W,u)))
            if l.vp(f)<18:
                vals.append(l.ph(f,b))
        if len(vals)>=6:break
    assert len(vals)>=6 and len(set(vals))==1
    bits[str(p)]=vals[0]
    # Away from 2 and p, include every possible source of nonprimitive content.
    support=abs(norm(h)*norm(b)*norm(D)*gcd(norm(Y),norm(Z),norm(W)))
    assert support
    primes=set(sy.factorint(support))-{2,p}
    for q in sorted(primes):
        roots=l.roots(q)
        assert len(roots)==2 and (roots[0]-roots[1])%q
        for r in roots:
            assert (r*r-p)%q**26==0
            k=val(at(h,r),q)
            assert all(val(at(a,r),q)%2==0 and val(at(a,r),q)<20 for a in [h,b,D])
            j=min(val(at(Y,r),q),val(at(Z,r),q),val(at(W,r),q)-k//2)
            assert 0<=j<15
            bits[f'{q}.{r%q}']=l.hilb(q**(j%2),at(b,r),q)
    print(g.p,'first pairing',h,b,bits)
    assert sum(bits.values())%2==1

def run(a):
    l.setup(a,8)
    transfer(a,8)
    try:transfer(a,8,-1)
    except AssertionError:pass
    else:raise AssertionError("wrong sign accepted")
    dyadic_and_class_group()
    U,K=g.U,g.K
    P={3:[((89,1),(36,0),(-239,5)),((3155,-49),(-71,1),(-190658,2950))],
       5:[((44,4),(-89,1),(-847,23)),((63,-1),(-71,1),(2886,-42))]}[a]
    minor(U,K,P[0])
    minor(K,U,P[1])

if __name__=='__main__':
    for a in [3,5]:run(a)

def rank_control():
    # The archived rank-three example already has two independent free classes.
    g.p=337
    g.D=(674,14)
    g.V=(0,1)
    transfer(3,4)
    x,y=(162,18),(2532,516)
    assert sq(y)==mul(x,add(sq(x),mul(2,g.D,x),mul(-1,g.D,g.D)))
    assert sign(x,1)==1 and sign(x,-1)==-1
    print('337 control has rank at least 2 from the extra mixed-sign x class')

if __name__=='__main__':rank_control()
