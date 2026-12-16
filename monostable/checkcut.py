"""Independent actual tangency chains for cut19."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from random import Random
from audit19 import demand,ceil,positive
from auditarm import cross
from cut19 import L,P,B,E,angular,allowed,localrow,slack,stronger,upper_H
from math import isqrt
from collections import Counter

def project(u,t):
    x,y=u
    return ((x-t*y)/(1+t*t),(y+t*x)/(1+t*t))
def trial(A,R,m,n,crossing):
    # n pieces meet the positive region, m-n follow.  The cut is
    # either at the nth vertex or strictly inside the nth segment.
    last=[F(R.randrange(19,61),64) for _ in range(m-n)]
    tip=(F(1),F(0))
    u=tip
    for t in last:u=project(u,t)
    split=u
    s=F(R.randrange(1,17),64) if crossing else F(0)
    if s:
        a=F(R.randrange(7,22),64)
        tip2=project(u,(a+s)/(1-a*s))
        # Ray through the dividing point is rotated by atan(s)
        # from u. Intersect it directly with the current line.
        q=project(u,s)
        l=cross(q,u)/cross((tip2[0]-u[0],tip2[1]-u[1]),q)
        split=(u[0]+l*(tip2[0]-u[0]),u[1]+l*(tip2[1]-u[1]))
        demand(0<l<1)
    if split[1]<=0 or abs(split[0]/split[1])>F(21,100):return 0
    c=split[0]/split[1];extreme=1/split[1]
    if extreme>F(3) or m-n<2:return 0
    z=split
    positive_mass=F(0)
    for j in range(n):
        z1=tip2 if s and not j else project(z,F(R.randrange(9,18),64))
        a=c*z[1]-z[0];d=c*z1[1]-z1[0]
        demand(min(a,d)>=0)
        positive_mass+=8*cross(z,z1)*(a*a+a*d+d*d)/3
        z=z1
    b,k=last[:2]
    g=int(c*B//1);x=int(b*B);y=int(k*B)
    r=R.choice([E//8,E,E*8])
    t=R.choice([E//2,E,E*4])
    x-=R.randrange(r);y-=R.randrange(r);g-=R.randrange(t)
    K=isqrt(L*L+(min(abs(g),abs(g+t))*L//B)**2) if g*(g+t)>=0 else L
    low=int(positive_mass*L)
    demand(low>0 and F(K,L)**2<=1+c*c)
    lim=[0]+[allowed(m,g,t,h,low) for h in A[1:m]]
    demand(extreme<=F(lim[n],L))
    S=R.randrange(14*L//10,31*L//10)
    Q=min(31*L//10,lim[-1])
    v=R.randrange(L//18)
    j=R.randrange(7*L//10,12*L//10)
    q,qa,_,_=localrow(x,r,g,t,v,Q)
    W=stronger(q,qa,x,r,g,t,y,j,K,Q,S,m,lim)
    demand(W>=0)
    slope=b+c
    demand(extreme>slope)
    for D in (F(11,10),F(S,L)):
        demand(F(W,L)**3<= (1/extreme+1/D)*(1-max(slope/extreme,-slope/D))**3/(3*F(j,L)))
    return 1

def check_slack(R):
    x=R.randrange(B//20,3*B//2);r=R.randrange(1,B//32)
    c=R.randrange(-213*E,213*E);t=R.randrange(0,4*E)
    ub=R.randrange(0,L//12)
    v=F(R.randrange(0,L//6),L)
    b=F(R.randrange(x,x+r+1),B)
    g=F(R.randrange(c,c+t+1),B)
    h=(1-g*b)/(1+b*b)
    a=1-b*v
    penalty=F(ub,L)*(a**-4-1)+b*((a-a**4)+(a*a-a**4)*h+(a**3-a**4)*h*h)/(3*(1+b*b)*a**4)
    V=slack(x,x+r,c+t,ceil(L*penalty),ub)
    demand(v<=F(V,L))

def audit():
    R=Random(727241);seen=Counter()
    H=angular(P,8,True);A=[0]+[upper_H(row,0,1) for row in H[1:]]
    for i in range(1100):check_slack(R)
    for m in (6,7,8):
        for n in range(1,m-1):
            for v in (0,1):
                for _ in range(320):
                    if trial(A,R,m,n,v):
                        seen[m,n,v]+=1
                        if seen[m,n,v]>=16:break
    demand(sum(seen.values())>=240)
    print('exact chains, interior cuts, distinct cases, slack checks',sum(seen.values()),sum(c for (a,b,u),c in seen.items() if u),len(seen),1100)
if __name__=='__main__':audit()
