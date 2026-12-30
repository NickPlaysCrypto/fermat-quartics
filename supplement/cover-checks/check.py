"""Independent covering audit. Run with python3 -B check.py."""
import itertools
import math
import resource
import sys
import time
import sympy as S

if not __debug__:
    raise RuntimeError("Run without -O")

def local_forms(a, b):
    p, m, h = a**4+b**4, a*b, a*a+b*b
    def forms(r,s):
        U, V = r*r+2*s*s, 2*r*s
        D, F = h*U-2*m*V, m*U-h*V
        return D+2*F, D-2*F, r*r-2*s*s
    return forms

def preliminary(a,b,p,aux):
    assert p == a**4+b**4 and S.isprime(p) and p%16==1
    h,m,c=a*a+b*b,a*b,b*b-a*a
    A,B=(a+b)**2,(a-b)**2
    t,j=2*(h+m),-2*(h-m)
    r,s,X,Y,u,x=S.symbols("r s X Y u x")
    forms=local_forms(a,b)
    U,V=(h*(X*X+Y*Y)-2*m*X*Y)/p,(m*(X*X+Y*Y)-h*X*Y)/p
    assert S.expand((U*U-2*V*V)*p-X**4-Y**4)==0
    assert S.expand(A*U-t*V-(X+Y)**2)==0
    assert S.expand(B*U-j*V-(X-Y)**2)==0
    assert S.expand((r*r+2*s*s)**2-2*(2*r*s)**2-forms(r,s)[2]**2)==0
    roots={x for x in range(p) if (x**4+1)%p==0}
    good={x for x in roots if (h*(x*x+1)-2*m*x)%p==(m*(x*x+1)-h*x)%p==0}
    assert good=={a*pow(b,-1,p)%p,b*pow(a,-1,p)%p}
    assert len(roots)==4 and good|{-x%p for x in good}==roots
    for i,k,l in itertools.product(range(16),repeat=3):
        if math.gcd(i,k,l,2)==1 and (i**4+k**4-p*l**4)%16==0:
            assert l%2 and (i+k)%2 and (h*(i*i+k*k)-2*m*i*k)%4==1 and (m*(i*i+k*k)-h*i*k)%2==0
    G=forms(u,1)
    assert list(map(S.expand,G))==[A*u**2-2*t*u+2*A,B*u**2-2*j*u+2*B,u**2-2]
    assert [S.discriminant(F,u) for F in G]==[8*p,8*p,8]
    assert [S.resultant(U,V,u) for U,V in itertools.combinations(G,2)]==[128*p*p,-16*p,-16*p]
    assert t>0>j and t*t-2*p==2*A*A and j*j-2*p==2*B*B
    assert math.gcd(t,A)==math.gcd(j,B)==1
    # All primitive residues, not just one representative per projective residue.
    for i,k in itertools.product(range(8),repeat=2):
        if i%2:
            assert all(z%8==(7 if k%2 else 1) for z in forms(i,k))
        elif k%2:
            assert all(z%4==2 for z in forms(i,k))
    pr=[x for x in range(p) if any(z%p==0 for z in forms(x,1)[:2])]
    assert len(pr)==1 and pr[0]=={4177:4006,4721:3661}[p]
    assert all(z%p==0 and z%(p*p) for k in range(p) for z in forms(pr[0]+p*k,1)[:2])
    def square_pairs(q,weights):
        sq={i*i%q for i in range(q)}
        return {(i,k) for i,k in itertools.product(range(q),repeat=2) if (i or k)
                and all(f*w%q in sq for f,w in zip(forms(i,k),weights,strict=True))}
    assert not square_pairs(aux,(p,p,1)) and square_pairs(aux,(1,1,1))
    q=11
    ok=square_pairs(q,(1,1,1))
    assert len(ok)==20 and all(k==0 or (i-6*k)%q==0 for i,k in ok)
    # Test the integral embedding without dividing by A modulo 11.
    root={4177:4,4721:2}[p]
    assert (root*root-2*p)%q==0 and pow(p,5,q)==pow(2,5,q)==q-1
    al,be=2*A*pow(t-root,-1,q)%q,(j+root)*pow(B,-1,q)%q
    assert all(pow((i-al*k)*(i-be*k),5,q)==1 for i,k in ok)
    assert (al,be,(6-al)*(6-be)%q)=={4177:(0,9,4),4721:(10,4,3)}[p]
    # Diagonal rational scalar explicitly trivializes every passing tuple.
    reps=(1,2,p,2*p)
    def is_sq(n,D):
        return math.isqrt(n)**2==n or math.isqrt(n*D)**2==n*D
    passed=0
    for l,m1,n in itertools.product(reps,repeat=3):
        trivial=any(is_sq(l*d,2*p) and is_sq(m1*d,2*p) and is_sq(n*d,2) for d in reps)
        assert trivial==(pow(l*m1,5,q)==1)
        passed+=int(trivial)
    assert passed==32
    assert forms(2*m,h)==(2*p*B,2*p*A,-2*p)
    recovered=set()
    for a1,a2,j1 in itertools.product((-1,1),repeat=3):
        i,k=a1*(a+b),a2*(a-b)
        recovered.add(((i+k)//2,j1*((i-k)//2)))
    assert recovered=={(i*si,k*sk) for i,k in ((a,b),(b,a)) for si,sk in itertools.product((-1,1),repeat=2)}
    assert all(i**4+k**4==p for i,k in recovered)
    # Direct identity from the genus-one quartic to the shifted rank model.
    w=S.sqrt(2*p)
    al,be=(t+w)/A,(j+w)/B
    D=p-m*w
    scale=-S.Rational(c,2)
    z=al**2-2
    for bb,match in ((be,True),((j-w)/B,False)):
        e=(al-bb)*z
        xD=scale**2*(e/(u-al)+z)
        yy=scale**6*e**2*(u-bb)*(u**2-2)/(u-al)**3
        assert (S.cancel(yy-xD*((xD+D)**2-2*D**2))==0)==match
    e=(al-be)*z
    H=z+2*al*(al-be)
    J=e*(3*al-be)
    assert S.expand(scale**6*(x**3+H*x*x+J*x+e**2)-
                    scale**2*(x+z)*((scale**2*(x+z)+D)**2-2*D**2))==0
    assert S.expand((2*m-h*al)*(-D**2-scale**4*z*z)-h*scale**4*z*e)==0
    assert S.expand(e)!=0 and S.expand(D)!=0
    v=S.sqrt(p)
    delta=2*v*(v+c)
    assert S.expand((D+c*v)**2-D*delta)==0
    assert S.expand(D*(p+m*w))==p*c*c
    assert S.expand(delta*2*v*(v-c))==8*p*m*m
    print(f"p={p} sign choices {sorted(good)}, common p-root {pr[0]}, aux {aux} rejects twist, "
          f"11 leaves {passed}/64 positive tuples, all trivial. Opposite root fails. Points {sorted(recovered)}.")

# Montgomery-style x-only ladder for y^2=x(x^2+Ax+B), in projective x coordinates.
# x(U+V)x(U-V) = (x(U)x(V)-B)^2/(x(U)-x(V))^2.
def xmult(n,x,A,B,M,q):
    assert x%q and n>=0
    def dbl(P):
        X,Z=P
        return (X*X-B*Z*Z)**2%M,4*X*Z*(X*X+A*X*Z+B*Z*Z)%M
    def adjacent(P,Q):
        X,Z=P
        Y,W=Q
        return (X*Y-B*Z*W)**2%M,x*(X*W-Y*Z)**2%M
    L,R=(1,0),(x,1)
    for bit in bin(n)[2:]:
        F=adjacent(L,R)
        L,R=(dbl(L),F) if bit=='0' else (F,dbl(R))
        assert all(X%q or Z%q for X,Z in (L,R))
    return L

def row(a,b,p,q,w):
    M=q**5
    h,m,c=a*a+b*b,a*b,b*b-a*a
    w0=w
    for j in range(1,5):
        w=(w-(w*w-2*p)*pow(2*w,-1,M))%M
    assert (w*w-2*p)%M==0 and w%q==w0
    al=(2*(h+m)+w)*pow((a+b)**2,-1,M)%M
    be=(-2*(h-m)+w)*pow((a-b)**2,-1,M)%M
    e=(al-be)*(al**2-2)%M
    sc=-c*pow(2,-1,M)%M
    D=(p-m*w)%M
    A,B=2*D%M,-D**2%M
    xp,yp=sc**2*(al**2-2)%M,sc**3*e%M
    assert sc*e*D*(A*A-4*B)*B*xp%q and yp**2%M==xp*(xp*xp+A*xp+B)%M
    def mul(n):
        return xmult(abs(n),xp,A,B,M,q)
    def image(n,t):
        X,Z=mul(n)
        if t:
            X,Z=B*Z%M,X
        W=(X-xp*Z)%M
        U=(al*W+e*sc*sc*Z)%M
        assert W%q or U%q
        return U,W
    def pi(n,t):
        U,W=image(n,t)
        return U*pow(W,-1,q)%q if W%q else None
    # Each x with two rational y values has exactly one preimage of a chosen
    # target sign whenever that target is non-2-torsion and its x matches.
    roots=[x for x in range(q) if x*(x*x+A*x+B)%q==0]
    both=[x for x in range(q) if pow(x*(x*x+A*x+B),(q-1)//2,q)==1]
    size=1+len(roots)+2*len(both)
    order=next(n for n in range(1,size+1) if mul(n)[1]%q==0)
    assert size%order==0 and order>2
    Tplus=B*pow(xp,-1,q)%q
    assert xp%q in both and Tplus in both
    def fibres(ell,target):
        return sum((X-target*Z)%q==0 for X,Z in (xmult(ell,x,A,B,q,q) for x in both))
    halves=fibres(2,xp),fibres(2,Tplus)
    odd={ell:fibres(ell,xp) for ell in S.factorint(size) if ell%2}
    def higher(N):
        # Direct recovery of y(NP) from x(NP), x((N+1)P) via the secant.
        # y(NP)*Z^2 has valuation one, X/Z=x(NP), v_q(Z)=2.
        X,Z=mul(N)
        assert Z%(q*q)==0 and Z%(q**3)!=0
        U,W=mul(N+1)
        xn=U*pow(W,-1,M)%M
        yz2=((A*X**2+B*X*Z+yp**2*Z**2) - (xn+A+xp)*(X-xp*Z)**2
             + 2*xp*X**2-xp**2*X*Z)*pow(2*yp,-1,M)%M
        assert yz2%q==0 and yz2%(q*q)
        assert (yz2**2-Z*X*(X**2+A*X*Z+B*Z*Z))%M==0
        z=-sc*(X-xp*Z)*(Z//(q*q))*pow(yz2//q,-1,q)%q
        k=2*m*pow(h,-1,M)%M
        def target(n,t):
            U,W=image(n,t)
            return (U*pow(W,-1,M)-k)%M if t else W*pow(U,-1,M)%M
        changes=[]
        for t in (0,1):
            assert target(1,t)==0
            residue=target(N+1,t)//q%q
            assert residue
            changes.append(residue)
            for sign,j,l in itertools.product((-1,1),range(3),(-2,-1,1,2)):
                n=sign+l*q**j*N
                assert (target(n,t)-sign*l*q**(j+1)*residue)%q**(j+2)==0
        assert changes[0]==2*z%q
        return z,*changes
    return (w0,w%(q*q),size,order,*halves),odd,pi,higher

main_rows={
    (4177,41):[(20,471,36,18,0,4,26,11,13),(21,1210,36,9,4,0,27,13,34)],
    (4721,23):[(9,147,28,14,0,4,5,10,2),(14,382,28,14,0,0,1,2,5)]
}
alt_changes={(4177,113):[(21,47),(57,63)],(4721,31):[(17,8),(25,30)]}

def verify(a,b,p,aux,q1,q2,q3,w3,size3,gap3):
    preliminary(a,b,p,aux)
    sizes=[]
    for q in (q1,q2,q3):
        assert S.isprime(q)
        roots=[x for x in range(q) if (x*x-2*p)%q==0]
        assert len(roots)==2
        rows=[row(a,b,p,q,w) for w in roots]
        N=math.lcm(*(r[0][3] for r in rows))
        k=2*a*b*pow(a*a+b*b,-1,q)%q
        hits=[]
        for i,t in itertools.product(range(N),range(2)):
            v1,v2=[r[2](i,t) for r in rows]
            if v1==v2:
                hits.append((i,t,v1))
        if q==q3:
            assert len(hits)==gap3 and rows[roots.index(w3)][0][2]==size3
            assert all(math.gcd(size,size3)==2 and size%q3 and size3%qq for qq,size in sizes)
            print(f"  q={q} auxiliary torsion size {size3} at w={w3}, inconclusive with {len(hits)} hits.")
            continue
        sizes.append((q,rows[0][0][2]))
        assert hits==[(1,0,None),(1,1,k),(N-1,0,None),(N-1,1,k)]
        assert all(any(r[0][col]==0 for r in rows) for col in (4,5))
        assert all(any(r[1].get(ell)==0 for r in rows) for ell in rows[0][1].keys() | rows[1][1].keys())
        extended=[r[0]+r[3](N) for r in rows]
        assert all(v1!=v2 for v1,v2 in zip(extended[0][-2:],extended[1][-2:]))
        if q==q1:
            assert extended==main_rows[p,q]
        else:
            assert [r[-2:] for r in extended]==alt_changes[p,q]
        print(f"  q={q} N={N} hits {hits}, rows {extended}, odd fibres {[r[1] for r in rows]}")
    print(f"  p={p} passed")

if __name__=="__main__":
    start=time.perf_counter()
    print("Python",sys.version.split()[0],"SymPy",S.__version__,"OS",sys.platform)
    verify(3,8,4177,5,41,113,59,25,74,60)
    verify(5,8,4721,13,23,31,11,2,10,24)
    print("elapsed",round(time.perf_counter()-start,3),"s. ru_maxrss",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
