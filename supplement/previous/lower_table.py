"""Replay the specific M, N and real signs in sections 7 and 12.
Uses the packet's finite square-root choice; recalculates the Hilbert symbols.
"""
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required. Run without -O, -OO or PYTHONOPTIMIZE.")

sys.path.insert(0,str(Path('quartic881-review/checks').resolve()))
from local import Local,sqrt881
from pencil import F,p,v,delta
from independent import hilbert2,ordq
H=(v,178-6*v)
def real_sign(x,s):
    a,b=x.a,x.b*s
    assert x
    return (1 if a>0 else -1) if a*a>p*b*b else (1 if b>0 else -1)
def finite_symbol(x,y,q):
    if q==2:return hilbert2((x.a,0),(y.a,0),0)
    def split(w):
        if q==p:
            k=min(2*ordq(w.a,p),1+2*ordq(w.b,p))
            assert k<64
            z=(w.b if k%2 else w.a)//q**(k//2)
        else:
            k=ordq(w.a,q)
            assert k<32
            z=w.a//q**k
        return k,pow(z,(q-1)//2,q)==q-1
    k,t=split(x);m,u=split(y)
    return (k*u+m*t+k*m*((q-1)//2))%2
W=[(1,7,1,8,1,5,495),(7,1,2,2,5,5,1)]
places=[Local(q,r) for q in [2,5,881] for r in sqrt881(q)]
for j,(a,b,c) in enumerate([(41+v,v-1,2*v),(31+v,27+v,F(24))]):
    h=H[j]
    assert h*(a*a-2*a*b-b*b)==c*c
    row=[]
    for i,m in enumerate(W[j]):
        y=h*m*m;z=-delta;t=h*m
        assert h*y*z+delta*t*t==F(0)
        u2=h*(y*y-2*y*z-z*z)
        w=h*((a-b)*y-(a+b)*z)
        if i<2:
            s=2*i-1
            U=(-1)**(j+i)
            assert real_sign(u2,s)==1
            su=real_sign(w,s) if real_sign(w*w-c*c*u2,s)>0 else -U*real_sign(c,s)
            row.append(''.join(str(int(real_sign(z,s)*su<0 and real_sign(x,s)<0)) for x in H))
        else:
            l=places[i-2]
            r=l.sqrt(l.embed(u2))
            assert r
            n=min(l.prec,l.order(l.embed(u2)-r*r));k=l.order(2*r)
            L=l.embed(w)-l.embed(c)*r
            assert n>2*k and n-k>=l.order(L)+l.width
            assert max(l.order(l.embed(x)) for x in (*H,z))+l.width<l.prec
            row.append(''.join(str(finite_symbol(l.embed(z)*L,l.embed(x),l.q)) for x in H))
    print('h'+str(j+1),*row)
    assert row==['10 01 01 11 00 00 00','10 00 00 10 00 00 10'][j].split()
