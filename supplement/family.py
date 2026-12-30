"""Common rank transfer, residue and sign inputs, including the earlier case."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'rank'))
import base, lower, prep
if not __debug__: raise SystemExit('Assertions required')
for a,b,root,eps in [
    (4,5,153,(106316171432,3581882825)),
    (3,8,247,(4705982784845200596839958307656,72814537696742108814167666009)),
    (5,8,231,(31741837309872686688568,461971369504176567625))]:
    lower.setup(a,b)
    base.transfer(a,b)
    assert prep.norm(eps)==-1 and len(prep.rr)==2
    assert [r%256 for r in prep.rr if prep.val(prep.at(prep.D,r))==2]==[root]
    h,m,A,B=a*a+b*b,a*b,(a+b)**2,(a-b)**2
    p=prep.p
    t,j=2*(h+m),-2*(h-m)
    assert (t*t-2*A*A,j*j-2*B*B)==(2*p,2*p)
    def forms(x,y):
        d=x*x+2*y*y
        return A*d-2*t*x*y, B*d-2*j*x*y, x*x-2*y*y
    assert forms(2*m,h)==(2*p*B,2*p*A,-2*p)
    q,w,points={881:(3,1,[(1,0)]),4177:(11,4,[(1,0),(6,1)]),
                4721:(11,2,[(1,0),(6,1)])}[p]
    assert (w*w-2*p)%q==0 and all(pow(x,(q-1)//2,q)==q-1 for x in (2,p))
    sq={i*i%q for i in range(q)}
    assert [(x,y) for x,y in [(1,0)]+[(s,1) for s in range(q)]
            if all(z%q in sq for z in forms(x,y))]==points
    def reduce(t,A):
        return ((t+w)*pow(A,-1,q) if A%q else 2*A*pow(t-w,-1,q))%q
    u,v=reduce(t,A),reduce(j,B)
    products=[(x-u*y)*(x-v*y)%q for x,y in points]
    assert all(t in sq-{0} for t in products)
    print('Lift test',p,q,w,u,v,products)
