"""Fixed inputs for the two rank certificates. No search is used in verification."""
from prep import add, sub, mul, sq, norm
import prep

def start(a):
    global H,T,tw,p,B0,k,V
    assert __debug__ and a in (3,5)
    prep.init(a,8)
    p=prep.p
    V=prep.V
    if a==3:
        X,z,k=(7,1),16,-2
        T=[((-3329,-7),(-100,4),(96,0)),((9,0),(4,0),(1,0))]
        tw=(20885,-173)
    else:
        X,z,k=(25,1),2,1
        T=[((-2,2),(-1486,-114),(49,1)),((43735,35),(18340,0),(524,0))]
        tw=(-23605,115)
    B0=add(sq(X),sq(z))
    r,s=mul(k,X),mul(k,z)
    assert add(sq(r),sq(s))==mul(B0,k,k)
    H=[(s,mul(2,r),mul(-1,s),mul(2,prep.D)),
       (sub(r,s),mul(-2,add(r,s)),sub(s,r),mul(-1,B0))]
    assert norm(B0)==2*{4177:3104,4721:2900}[p]**2
    for (a,b,c,t),(Y,Z,W) in zip(H,T,strict=True):
        assert any(W) and add(mul(a,Y,Y),mul(b,Y,Z),mul(c,Z,Z),mul(t,W,W))==(0,0)
