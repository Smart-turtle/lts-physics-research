from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
import math
def polys(n,E,q):
 # coefficients of squarefree polynomials in site slots
 z=[{} for _ in range(4)]
 for i in range(1<<len(E)):
    par=[1<<j for j in range(n)]
    v=1
    for j,(a,b,w) in enumerate(E):
        if i>>j&1:
            v*=w
            mask=par[a]|par[b]
            par=[k if not k&mask else mask for k in par]
    parts=sorted(set(par))
    for pick in range(1<<len(parts)):
        R=[p for j,p in enumerate(parts) if pick>>j&1]
        for test in range(4):
            u=v
            for p in R:
                u*= -1 if ((test&1 and p&3==3) or (test&2 and p&12==12)) else q-1
            S=sum(R);z[test][S]=z[test].get(S,0)+u
 for zz in z:
    t=zz[0]; assert t>0
    for k in zz:zz[k]=F(zz[k],t)
 return z
def logratio(n,zs,M):
 # multi-index recursion for log derivative in pivot
 d={};signs=[]
 for a in product(range(M+1),repeat=n):
    if not any(a):continue
    m=max(a);k=a.index(m)
    r=[F(0) for _ in range(4)]
    mask=sum(1<<j for j,x in enumerate(a) if x)
    s=mask
    while s:
        b=tuple(t-(s>>j&1) for j,t in enumerate(a))
        for l,z in enumerate(zs):
            if not any(b):r[l]+=z.get(s,0)
            else:r[l]-=z.get(s,0)*b[k]*d[b][l]/m
        s=(s-1)&mask
    d[a]=r
    f=r[0]-r[1]-r[2]+r[3]
    if f:signs.append((a,f))
 return signs
def demo():
 for edges in [[(0,1),(1,2),(2,3)],[(0,2),(2,1),(1,3)],[(0,2),(0,3),(1,2),(1,3)],list(combinations(range(4),2)),[(0,4),(1,4),(2,4),(3,4)]]:
    n=max(map(max,edges))+1
    E=[(a,b,1) for a,b in edges];z=polys(n,E,F(1,2))
    f=logratio(n,z,2)
    print(edges,len(f),len([v for a,v in f if v<0]),min(f,key=lambda x:x[1],default='NONE'),f[:3],flush=True)
if __name__=='__main__':demo()
