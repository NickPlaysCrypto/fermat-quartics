"""Extra direct local membership comparison for 13.2 over 4177."""
from itertools import combinations, product
import audit

def new_points(r,forms,D):
    q=13
    def emb(x):return x.a+x.b*r
    coeffs = [[(emb(a)*d,emb(b)*d,emb(c)*d) for (a,b,c),d in zip(row,(1,-emb(D)))]
              for row in zip(*forms)]
    def values(t):
        return [sum((a*x+b*y)*x+c*y*y for (a,b,c),x,y in zip(row,t[::2],t[1::2]))
                for row in coeffs]
    def jac(t):
        return [[z for (a,b,c),x,y in zip(row,t[::2],t[1::2])
                 for z in [2*a*x+b*y,b*x+2*c*y]] for row in coeffs]
    for i in range(4):
        for rest in product(range(q),repeat=3-i):
            pt=[0]*i+[1]+list(rest)
            if any(v%q for v in values(pt)):continue
            A,B=jac(pt)
            for u,v in combinations(range(i+1,4),2):
                delta=A[u]*B[v]-A[v]*B[u]
                if delta%q:break
            else:
                # Use earlier zero coordinates if needed for a lift.
                for u,v in combinations([k for k in range(4) if k!=i],2):
                    delta=A[u]*B[v]-A[v]*B[u]
                    if delta%q:break
                else: raise AssertionError("singular")
            inv=pow(delta,-1,q)
            for h in range(1,24):
                x,y=[-z//q**h for z in values(pt)]
                pt[u]+=q**h*((B[v]*x-A[v]*y)*inv%q)
                pt[v]+=q**h*((A[u]*y-B[u]*x)*inv%q)
                assert all(z%q**(h+1)==0 for z in values(pt))
            yield [[c,0] for c in pt]

def extra():
    audit.setup(3)
    _,forms,D,planes=audit.data(3)
    r=next(x for x in audit.place_roots(13) if x%13==2)
    data=list(new_points(r,forms,D))
    old=next(w for q,y,w in audit.json.loads(audit.read("witnesses4177.json")) if q==13 and y%13==2)
    e=audit.finite(13,r,[old[0],*data],forms,D,planes)
    e['points']=[old[0],*data]
    return e

if __name__=="__main__":print(audit.json.dumps(extra(),indent=2))
