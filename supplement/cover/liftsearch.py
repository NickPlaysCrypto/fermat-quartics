from math import isqrt
def prime(n):return n>=2 and all(n%j for j in range(2,isqrt(n)+1))
def coeff(a,b):
 p=a**4+b**4;h=a*a+b*b;m=a*b
 return p,h,m,(a+b)**2,(a-b)**2,2*(h+m),-2*(h-m)
def triple(a,b,r,s):
 p,h,m,A,B,t,u=coeff(a,b)
 return A*(r*r+2*s*s)-2*t*r*s,B*(r*r+2*s*s)-2*u*r*s,r*r-2*s*s
def loc(a,b,q):
 p,h,m,A,B,t,u=coeff(a,b)
 roots=[w for w in range(q) if (w*w-2*p)%q==0]
 if len(roots)!=2:return
 squares={j*j%q for j in range(q)}
 cand=[(r,s) for r,s in [(1,0)]+[(i,1) for i in range(q)] if all(y%q in squares for y in triple(a,b,r,s))]
 # At a bad denominator, the embedding with t+w=0 mod q has (t+w)/A=0 mod q too
 ans=[]
 for r,s in cand:
  tests=[]
  for w in roots:
   if any(L%q==0 and (c+w)%q for L,c in [(A,t),(B,u)]):continue
   x,y=[(r if L%q==0 else L*r-(c+w)*s)%q for L,c in [(A,t),(B,u)]]
   if x*y%q:tests.append(int(x*y%q in squares))
  ans.append((r,s,tests))
 return ans
if __name__=='__main__':
 for a,b in [(4,5),(3,8),(5,8)]:
  print(coeff(a,b))
  for q in range(3,120,2):
   if not prime(q) or pow(2,(q-1)//2,q)!=q-1:continue
   L=loc(a,b,q)
   if not L:continue
   print(q,'good',sum(1 in t for r,s,t in L),'bad',sum(0 in t for r,s,t in L),'unknown',sum(not t for r,s,t in L),L if q<15 else '')
