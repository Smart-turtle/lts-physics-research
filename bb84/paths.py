from fractions import Fraction as Q
from math import comb
def times(a,b):
 c=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c

def check(k,m):
 # q_j(h) counts signed paths ending before level j.
 # Level sizes alternate between 1 and m.
 n=[1,m]*k
 p=[Q(1)]
 polys=[]
 for r in n:
  polys.append(p)
  p=times(p,[1,-r])
 for j,v in enumerate([*polys,p]):
  w=[Q(1)]+[Q(0)]*j
  for i in range(j):
   for d,a in enumerate(polys[i]):w[d+1]-=n[i]*a
  assert w==v
 f=times([0,1,-1],p)
 g=times(f,f)
 def avg(a):return sum(x/Q(j+1) for j,x in enumerate(a))
 mu=avg(times(g,[1,-4,4]))/avg(g)
 threshold=1/(2-mu)
 return mu,threshold
if __name__=='__main__':
 for k in [1,2,4,10,20,40]:
  m=100*k
  u,t=check(k,m)
  print(k,m,float(u),float(t))
 print('small sizes')
 for k in range(1,5):
  for m in range(2,60):
   u,t=check(k,m)
   if t<Q(535,1000):
    print(k,m,u,t);break
