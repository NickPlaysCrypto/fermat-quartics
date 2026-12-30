"""Split-prime elliptic Chabauty arithmetic, with division-polynomial cross-checks."""
if not __debug__:
    raise SystemExit("Assertions required. Use ordinary Python.")
from functools import cache
from math import gcd, lcm
from scan import Red, good, hits, prime, support
from liftsearch import coeff

# p, q, simultaneous period, rational image mod q, two rows
# row = w mod q, w mod q^2, group size, order of P, numbers of halves of P and P+T,
#       z(NP)/q, change at P, change at P+T
cases=[
 (4177,41,18,22,[(20,471,36,18,0,4,26,11,13),(21,1210,36,9,4,0,27,13,34)]),
 (4721,23,14,4,[(9,147,28,14,0,4,5,10,2),(14,382,28,14,0,0,1,2,5)]),
 (4177,113,28,44,[(52,843,112,28,0,0,67,21,47),(61,11926,112,28,0,0,85,57,63)]),
 (4721,31,16,11,[(7,472,32,4,0,4,24,17,8),(24,489,32,16,0,0,28,25,30)]),
 (881,53,60,32,[(15,1658,48,6,2,2,33,13,36),(38,1151,60,60,0,0,49,45,39)])]
ab={4177:(3,8),4721:(5,8),881:(4,5)}
torsion={4177:(59,25,74),4721:(11,2,10),881:(59,13,74)}

def polynomial_check(R,N,slopes):
    # Compute kP afresh from the division polynomials at P. No addition chain.
    q=R.q; M=q*q
    p,h,m,A,B,t,u=coeff(R.a,R.b)
    w=R.w
    al=(t+w)*pow(A,-1,M)%M
    be=(u+w)*pow(B,-1,M)%M
    j=(al**2-2)%M
    e=(al-be)*j%M
    H=(j+2*al*(al-be))%M; J=e*(3*al-be)%M
    assert (al,e,H,J,(-j%M,0))==(R.alpha,R.e,R.H,R.J,R.T)
    b4,b6,b8=2*J,4*e**2,4*H*e**2-J**2
    @cache
    def psi(n):
        if n<=4:
            return [0,1,2*e,b8,2*e*(b4*b8-b6*b6)][n]%M
        k=n//2
        if n%2:
            return (psi(k+2)*psi(k)**3-psi(k-1)*psi(k+1)**3)%M
        return (psi(k)*pow(2*e,-1,M)*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2))%M
    assert [k for k in range(1,N+1) if psi(k)%q==0]==list(range(R.n,N+1,R.n))
    # Use projective x=(L:D); translation by T sends x+j to f'(-j)/(x+j).
    factor=(3*j*j-2*H*j+J)%M
    assert factor%q
    def image(k,b):
        L,D=-psi(k-1)*psi(k+1)%M,psi(k)**2%M
        if b:
            den=(L+j*D)%M
            L,D=(factor*D-j*den)%M,den
        assert L%q or D%q
        return (al*L+e*D)%M,L
    for k in range(1,N+1):
        for b in (0,1):
            L,D=image(k,b)
            u0=L*pow(D,-1,q)%q if D%q else None
            assert u0==R.img[k%R.n][b]
    target=2*m*pow(h,-1,M)%M
    for i in (1,2,3):
        for sign in (1,-1):
            k=i*N+sign
            u0,v0=image(k,0);u1,v1=image(k,1)
            change=(v0*pow(u0,-1,M)%M,(u1*pow(v1,-1,M)-target)%M)
            assert change==tuple(sign*i*q*s%M for s in slopes[1:])
    # Independent point count by a complete affine scan.
    assert 1+sum((y*y-x**3-H*x*x-J*x-e*e)%q==0 for x in range(q) for y in range(q))==R.size

def check(p,q,N,z,rows,verbose=True):
    a,b=ab[p]
    assert prime(q) and p==a**4+b**4
    roots=good(a,b,q)
    assert len(roots)==2 and roots==[row[0] for row in rows]
    A,B=[Red(a,b,q,r) for r in roots]
    q0,r0,t0=torsion[p]
    assert prime(q0) and q0!=q and r0 in good(a,b,q0)
    V=Red(a,b,q0,r0)
    assert V.size==t0 and V.size%q and A.size%q0 and gcd(A.size,V.size)==2
    assert A.n>2
    assert N==lcm(A.n,B.n) and N%q
    # For every prime dividing the simultaneous image size bound, rule out
    # divisibility of P modulo torsion in the full group.
    obstruction={}
    for ell in support(A.size*B.size):
        targets=(0,1) if ell==2 else (0,)
        for b0 in targets:
            witnesses=[]
            for R in [A,B]:
                t=R.add(R.p,R.t) if b0 else R.p
                if all(R.mult(ell,Q)!=t for Q in R.pts):
                    witnesses.append(R.r)
            assert witnesses
            obstruction[ell,b0]=witnesses
    assert all(len(set(R.orbit))==R.n for R in [A,B])
    assert any(R.t not in R.orbit for R in (A,B)) or p==881
    k0=(2*a*b)*pow(a*a+b*b,-1,q)%q
    assert z==k0
    _,agreed=hits(A,B)
    assert agreed==[(1,0,None),(1,1,z),(N-1,0,None),(N-1,1,z)]
    for R,row in zip((A,B),rows,strict=True):
        assert (R.r,R.w,R.size,R.n)==row[:4]
        assert R.e%q and R.p!=R.t
        assert tuple(sum(R.add(Q,Q)==S for Q in R.pts) for S in [R.p,R.add(R.p,R.t)])==row[4:6]
        s=R.slopes(N)
        assert s==row[6:] and s[0]!=0
        polynomial_check(R,N,s)
    assert all(s!=t for s,t in zip(rows[0][-2:],rows[1][-2:],strict=True))
    if verbose:
        print('p',p,'q',q,'torsion check',torsion[p],'index obstructions',obstruction)
        print('  N',N,'matches',agreed,'rows',rows)
        print('  all x-images and 6 positive/negative center shifts per root agree with division polynomials')

def rejected(args):
    try:check(*args,verbose=False)
    except AssertionError:return
    raise ValueError('Changed evidence accepted')

if __name__=='__main__':
    for p,q,N,z,rows in cases:
        check(p,q,N,z,rows)
        rejected((p,q,N,z+1,rows))
        wrong=rows.copy()
        wrong[0]=wrong[0][:-1]+((wrong[0][-1]+1)%q,)
        rejected((p,q,N,z,wrong))
    for p,q,n in [(4177,59,60),(4721,11,24)]:
        a,b=ab[p]
        A,B=[Red(a,b,q,r) for r in good(a,b,q)]
        assert len(hits(A,B)[1])==n and n>4
        print('Inconclusive single prime',p,q,'agreements',n)
    print('Reject controls passed. Two primes per target and the 881 control reproduced.')
