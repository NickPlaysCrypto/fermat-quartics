import prep as g
from prep import add,sub,mul,div,sq,at,cl,norm,val,sign,sy,it,math,elt
from functools import cache
def setup(a,b):
 global p,D,rows
 g.init(a,b)
 p,D=g.p,g.D
 rows=[g.U,g.V,g.K]
def roots(q):
 if q==2:return g.rr
 if q==p:return [None]
 return list(map(int,sy.sqrt_mod(p,q**26,all_roots=True)))
def hilb(m,n,q):
 a,b=val(m,q),val(n,q)
 x,y=m//q**a,n//q**b
 if q==2:return ((x-1)*(y-1)//4+a*((y*y-1)//8)+b*((x*x-1)//8))%2
 return (b*(pow(x%q,(q-1)//2,q)!=1)+a*(pow(y%q,(q-1)//2,q)!=1)+a*b*((q-1)//2))%2
def vp(x):
 a,b=elt(x)
 return min(val(a,p)*2,val(b,p)*2+1)
def psym(x):
 a,b=elt(x);j=vp(x)
 return (j%2,int(pow((b if j%2 else a)//p**(j//2),(p-1)//2,p)!=1))
def ph(x,h):
 a,b=psym(x);c,d=psym(h)
 return (a*d+b*c)%2
def sqrtp(x):
 j=vp(x)
 if j>18 or j%2:return
 k=j//2
 t,u=(i//p**k for i in x)
 y=sy.sqrt_mod(t,p)
 if y is None:return
 r=int(y);s=0
 M=p**20
 for i in range(21):
  r=((r*r+t-p*s*s)*pow(2*r,-1,M))%M
  s=(u*pow(2*r,-1,M))%M
 z=mul((r,s),(p**(k//2),0) if k%2==0 else (0,p**(k//2)))
 assert vp(sub(sq(z),x))>=38
 return z
def sqrt2(x):
 if not x or cl(x)!=1:return
 h=val(x)
 return int(sy.sqrt_mod(x>>h,2**87))<<(h//2)
def ans(h,pt,verbose=True):
 Y,Z,W=pt
 assert mul(h,sub(sq(sub(Y,Z)),mul(2,Z,Z)))==sq(W)
 A,B=mul(h,sub(Y,Z)),mul(-1,h,add(Y,Z))
 H=rows
 vals=[]
 def record(tag,S):
  assert len(S)==1,(tag,S)
  vals.append(next(iter(S)))
  if verbose:print(tag,*vals[-1])
 for s in [1,-1]:
  # take y=h*m^2 z=-D n^2 and choose u sign making tangent nonzero with chosen sign
  for m,n in [(1,0),(0,1),(1,1),(1,3),(2,1),(3,2)]:
   y,z=mul(h,m*m),mul(-1,D,n*n)
   t=mul(h,sub(sq(sub(y,z)),mul(2,z,z)))
   if sign(t,s)>0 and sign(add(mul(A,y),mul(B,z)),s):
    L=sign(add(mul(A,y),mul(B,z)),s)
    record('real'+str(s),{tuple(int(sign(a,s)<0 and L>0) for a in H)})
    break
  else:raise ValueError
 for r in roots(2):
  choices=set()
  hits=0
  for m,n in it.chain(((i,1) for i in range(1,97)),((1,i) for i in range(2,97))):
   y,z=at(h,r)*m*m,-at(D,r)*n*n
   u=sqrt2(at(h,r)*((y-z)**2-2*z*z))
   if not u:continue
   for s in (1,-1):
    L=z*(at(A,r)*y+at(B,r)*z-s*at(W,r)*u)
    if val(L)>55:continue
    hits+=1
    choices.add(tuple(hilb(L,at(a,r),2) for a in H))
   if hits>5:break
  record('dy'+str(r%256),choices)
 hits=0;choices=set()
 for m in range(1,p):
  y,z=mul(h,m*m),mul(-1,D)
  w=mul(h,sub(sq(sub(y,z)),mul(2,z,z)))
  u=sqrtp(w)
  if not u:continue
  for s in (1,-1):
   L=mul(z,add(mul(A,y),mul(B,z),mul(s,W,u)))
   if vp(L)>18:continue
   choices.add(tuple(ph(L,a) for a in H))
   hits+=1
  if hits>=4:break
 record('ram',choices)
 S=set()
 for x in [h,D,Y,Z,W]:S|=set(sy.factorint(abs(norm(x))))
 for q in sorted(S-{2,p,0}):
  if not roots(q):continue
  for r in roots(q):
   k=val(at(h,r),q)
   assert k%2==0
   n=min(val(at(Y,r),q),val(at(Z,r),q),val(at(W,r),q)-k//2)
   v=tuple(hilb(q**(n%2),at(a,r),q) for a in H)
   if n%2:record('extra'+str((q,r%q)),{v})
 return [sum(w)%2 for w in zip(*vals)]
if __name__=='__main__':
 for a,b in [(4,5),(3,8),(5,8)]:
  setup(a,b)
  for h in rows:
   pt=g.find(h,100)
   print(p,h,pt,flush=True)
   print('SUM',ans(h,pt),flush=True)
