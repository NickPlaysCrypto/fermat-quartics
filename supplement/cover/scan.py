from liftsearch import coeff,prime
from math import gcd,lcm
from functools import cache
def support(n):
 assert n>0
 i=2
 while i*i<=n:
  if n%i==0:
   yield i
   while n%i==0:n//=i
  i+=1
 if n>1:yield n
def params(a,b,w,M):
 p,h,m,A,B,t,u=coeff(a,b)
 assert (w*w-2*p)%M==0
 al=(t+w)*pow(A,-1,M)%M
 be=(u+w)*pow(B,-1,M)%M
 d=(al-be)%M;j=(al*al-2)%M;e=d*j%M
 return al,e,(j+2*al*d)%M,e*(2*al+d)%M,(-j%M,0)
def good(a,b,q):
 p,h,m,A,B,t,u=coeff(a,b)
 if q==2 or 2*p*A*B*h%q==0:return []
 roots=[r for r in range(q) if (r*r-2*p)%q==0]
 for r in roots:
  al,e,H,J,T=params(a,b,r,q)
  if (e*(H**2*J**2-4*J**3-4*H**3*e**2-27*e**4+18*H*J*e**2))%q==0:return []
 return roots
class Red:
 def __init__(self,a,b,q,r):
  self.a,self.b,self.q,self.r=a,b,q,r
  self.M=M=q*q
  self.w=w=next(k for k in range(r,M,q) if (k*k-2*(a**4+b**4))%M==0)
  self.alpha,self.e,self.H,self.J,self.T=params(a,b,w,M)
  self.P=(0,self.e)
  self.p=(0,self.e%q);self.t=(self.T[0]%q,0)
  Y=[[] for x in range(q)]
  for y in range(q):Y[y*y%q].append(y)
  self.pts=[None]+[(x,y) for x in range(q) for y in Y[self.f(x,q)]]
  self.size=len(self.pts)
  assert self.t in self.pts and self.p in self.pts
  self.orbit=[]; R=None
  for i in range(self.size):
   self.orbit.append(R)
   R=self.add(R,self.p)
   if R is None:break
  self.n=len(self.orbit)
  assert R is None and self.size%self.n==0 and self.n>=3
  self.img=[(self.pi(R),self.pi(self.add(R,self.t))) for R in self.orbit]
 def f(self,x,M):return (x**3+self.H*x*x+self.J*x+self.e**2)%M
 def add(self,R,S,M=None):
  M=M or self.q
  if R is None:return S
  if S is None:return R
  x,y=R;u,z=S
  if R==S and y%M:t=(3*x*x+2*self.H*x+self.J)*pow(2*y,-1,M)%M
  elif (x-u)%M==0:
   assert (y+z)%M==0
   return None
  else:t=(y-z)*pow(x-u,-1,M)%M
  X=(t*t-self.H-x-u)%M;Y=(t*(x-X)-y)%M
  assert Y*Y%M==self.f(X,M)
  return X,Y
 def pi(self,R):
  if R is None:return self.alpha%self.q
  x=R[0]
  return None if x==0 else (self.alpha+self.e*pow(x,-1,self.q))%self.q
 def slopes(self,N):
  M=self.M;q=self.q
  R=self.P
  for i in range(2,self.n):
   R=self.add(R,self.P,M)
  x,y=R
  assert not x%q and not (y+self.e)%q
  t=(x*pow(y-self.e,-1,M)%M)//q*(N//self.n)%q
  X,Y=self.add(self.P,self.T,M)
  return t,2*t%q,-2*t*self.e*Y*pow(X*X,-1,q)%q
 def mult(self,n,R):
  U=None
  while n:
   if n%2:U=self.add(U,R)
   R=self.add(R,R);n//=2
  return U
 def cert(self,ell):
  if self.n%ell:return False
  if ell!=2 and self.size//self.n%ell:return True
  tar={self.p}
  if ell==2:tar.add(self.add(self.p,self.t))
  return not any(self.mult(ell,R) in tar for R in self.pts)
def hits(A,B):
 N=lcm(A.n,B.n)
 return N,[(k,j,A.img[k%A.n][j]) for k in range(N) for j in (0,1) if A.img[k%A.n][j]==B.img[k%B.n][j]]
def find(a,b,top=300):
 allR=[];OK=[]
 for q in range(3,top+1,2):
  if not prime(q):continue
  roots=good(a,b,q)
  if not roots:continue
  A,B=(Red(a,b,q,r) for r in roots)
  allR.extend((A,B))
  N,h=hits(A,B);s,t=A.slopes(N),B.slopes(N)
  if len(h)==4 and all(k in (1,N-1) for k,j,z in h) and s[1]!=t[1] and s[2]!=t[2]:
   OK.append((q,A,B,N,h,s,t))
  if q<=60: print('test',q,(A.size,B.size),(A.n,B.n),N,len(h),s,t)
 for q,A,B,N,h,s,t in OK[:10]:
  rs=sorted(set(support(A.size*B.size)))
  print('WIN?',q,(A.size,B.size),(A.n,B.n),N,h,s,t,{l:next(((R.q,R.r) for R in [A,B]+allR if R.cert(l)),None) for l in rs})
 print('torsion',[(R.q,R.r,R.size,R.n) for R in allR[:10]])
if __name__=='__main__':
 for a,b in [(4,5),(3,8),(5,8)]:
  print('case',a,b,flush=True);find(a,b)
