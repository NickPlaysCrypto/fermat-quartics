from math import gcd,isqrt,lcm
from fractions import Fraction as Q
import sympy as sy,itertools as it,math
from functools import cache

def init(a0,b0):
 global a,b,p,D,V,U,K,rr,c
 a,b=a0,b0;p=a**4+b**4
 c=b*b-a*a; D=(2*p,2*c)
 V=(0,1);U=(-64,1) if b==8 else (-50,2)
 K={4177:(1745,-27),4721:(481,-7),881:(178,-6)}[p]
 rr=sorted(set(int(x)%2**110 for x in sy.sqrt_mod(p,2**114,all_roots=True)))
def elt(x):return x if type(x)==tuple else (x,0)
def mul(*args):
 x,y=1,0
 for t in args:
  m,n=elt(t)
  x,y=x*m+p*y*n,x*n+y*m
 return x,y
def add(*args):
 return tuple(map(sum,zip(*map(elt,args))))
def sub(x,y):
 return add(x,mul(-1,y))
def conj(x):
 a,b=elt(x);return a,-b
def norm(x):
 a,b=elt(x);return a*a-p*b*b
def div(x,y):
 return mul(x,conj(y),Q(1,norm(y)))
def sq(x):return mul(x,x)
def sqrtf(x):
 a,b=elt(x);n=norm(x)
 if n<0:return
 k=isqrt(n)
 if k*k!=n:return
 for r in (a+k,a-k):
  if r<0:continue
  t=isqrt(2*r)
  if t*t!=2*r:continue
  if t:w=(Q(t,2),Q(b,t))
  elif not b and a%p==0 and isqrt(a//p)**2==a//p:w=(0,isqrt(a//p))
  else:continue
  assert sq(w)==x
  return w
def primitive(*P):
 nums=[Q(z) for x in P for z in elt(x)]
 den=lcm(*(n.denominator for n in nums))
 n=gcd(*(int(z*den) for z in nums))
 return [tuple(int(z*den/n) for z in elt(x)) for x in P]
def at(t,r):
 a,b=elt(t);return a+b*r
def val(x,q=2):
 if not x:return 9999
 if q==2:return (x&-x).bit_length()-1
 j=0
 while x%q==0:x//=q;j+=1
 return j
def cl(x):
 h=val(x)
 return ((x>>h)%8)<<(h%2)
def sign(x,s):
 a,b=elt(x);b*=s
 if b<0:return -sign(mul(-1,x),s)
 if a>=0:return int(bool(a+b))
 return 1 if a*a<p*b*b else -1
def small(n,d=None):
 if d is None:d=max(2,n//30)
 return [(a,b) for b in range(d+1) for a in range(0 if b==0 else -n,n+1)]
def find(h,n=80):
 for z in small(n):
  A,B=mul(2,z,z)
  for w in small(n):
   if not any(w+z):continue
   x,y=mul(h,w,w)
   t=sqrtf((A+x,B+y))
   if t:return primitive(add(t,z),z,mul(w,h))
def beta(N=7):
 for y in range(1,N+1):
  for x in range(1,125*y):
   for z in range(1,160):
    h=x*x+p*y*y+z*z;k=2*x*y
    r=h*h-p*k*k
    if 2*isqrt(r//2)**2!=r or gcd(gcd(x,y),z)>1:continue
    t=gcd(h,k);t//=t&-t
    if isqrt(t)**2!=t:continue
    yield h,k,x,y,z,isqrt(r//2)
if __name__=='__main__':
 for a0,b0 in [(3,8),(5,8)]:
  init(a0,b0)
  for h in [U,V,K,conj(K),mul(2,K),D]:
   print(p,h,[cl(at(h,r)) for r in rr],[cl(at(D,r)) for r in rr],find(h),flush=True)
  print('possible beta',list(it.islice(beta(14),8)),flush=True)
