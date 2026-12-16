"""Recheck the angular enumeration, lift integrals and a known 15-face control.
Uses fractions for independent computations. See proof.md for provenance."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from angular19 import angular, upper_H, outer, B, L, P
from lift19 import bounds, gains, icbrt

def demand(ok):
    if not ok:raise ArithmeticError("audit discrepancy")
def ceil(z):return -(-z.numerator//z.denominator)
def positive(a,b):
    a,b=max(a,b),min(a,b)
    if a<=0:return Q(0)
    if b>=0:return a*a+a*b+b*b
    return a**3/(a-b)

def brute(p):
    rays=[(t,p) for t in range(0,p)]+[(p,u) for u in range(p,-1,-1)]
    rays=[(-t,u) for t,u in rays[:0:-1]]+rays
    cur=[0]*len(rays)
    for j in range(1,7):
        nxt=[]
        for i,(y,w) in enumerate(rays):
            q=y*y+w*w
            best=Q(0)
            for k,(x,v) in enumerate(rays[:i+1]):
                d=v*w+x*y
                if d<=0:continue
                r=v*v+x*x
                # Triangular integral with the positive and negative parts split.
                X,Y=Q(x*d,r),Q(y)
                mass=Q(d*(v*y-x*w),3*r*q*q)
                best=max(best,cur[k]*Q(d*d,r*q)**2+
                         L*mass*(8*positive(-X,-Y)-positive(X,Y)))
            nxt.append(ceil(best)+ceil(Q(440*L,8*p*p)))
        cur=nxt
        demand(cur==angular(p,j))
    return len(rays)

def I(x,y):
    return (x*x+x*y+y*y)/(3*x**3*y**3)
def exact(x,y,r,zone,pair,n=6):
    lo,hi,w=bounds(x,y,r,zone)
    b,k=Q(x,B),Q(y,B)
    h=Q(r,B)
    g,e=gains(x,y,r,hi,w,pair,n)
    for u,v in product((b,b+h),(k,k+h)):
        a,d=1-u*v,u+v
        D=a*a+d*d
        J=2*(u*I(Q(1),1+u*u)+1/(3*d*(1+u*u)**3))
        for q in ((6*d/5,3) if zone else (d,6*d/5)):
            if q<d or q>3:continue
            demand(Q(lo,L)<=J-2*(1/d-Q(1,q))*(a/D)**3/3)
            demand(Q(hi,L)>=J)
            demand(Q(w,L)**3<=2*(1-u/q)**3/(3*J*q))
        # Direct integration by splitting at intersections of affine functions.
        zmax=b*k if pair else 2*b*b*k/(2*b+k)
        oldL=Q(0);oldS=Q(0);G=Q(0)
        for j in range(1,n+1):
            z=zmax*j/n
            t=Q(0) if pair else z/(2*u)
            s=u-z/v
            demand(0<=t<=s<=u)
            ll=1+u*t-z
            rr=1+u*s-z
            gain=(t*I(Q(1),ll)+(s-t)*I(ll,rr)+(u-s)*I(rr,1+u*u)
                     -u*I(Q(1),1+u*u))*(1+int(pair))
            Li=Q(L-icbrt(int(L**3*J/(J+gain))),L)
            si=z*(Q(11,20) if pair else Q(1,2))*L/w
            G+=(Li-oldL)*(Q(1,(1+oldS)**2)-Q(1,(1+si)**2))/(2*(si-oldS))
            oldS,oldL=si,Li
        weight=Q(9,20) if pair else Q(1)
        demand(g<=L*weight*G and e<=L*weight*oldL)
    return 4

def sample():
    rng=Random(4319);count=0
    for _ in range(48):
        x=rng.randrange(B//3,B)
        y=rng.randrange(B//5,2*B//3)
        r=2**rng.randrange(3,14)
        for z,p in product((0,1),(True,False)):
            count+=exact(x,y,r,z,p)
    return count

def control():
    # Independent verification by integrating the transverse length over X>=0.
    # Data supplied by PR 300179, section "Sharpness and the thirteen-side case".
    sides=[(0,1,1),(20,25,41),(26,13,41),(273,39,410),(234,-39,370),
           (18,-12,37),(144,-216,481),(-1,0,0)]
    def intersect(a,b):
        x,y,c=a;u,v,d=b
        return Q(v*c-y*d,x*v-u*y),Q(x*d-u*c,x*v-u*y)
    V=[intersect(sides[i-1],s) for i,s in enumerate(sides)]
    for i,(x,z) in enumerate(V):
        for j,(u,v,t) in enumerate(sides):
            demand(u*x+v*z==t if i==j or (j+1)%len(V)==i else u*x+v*z<t)
    def thickness(x,z):return 481-144*x+216*z
    M=Z=Q(0)
    for l,h in zip(V,V[1:]+V[:1]):
        D=abs(l[0]*h[1]-h[0]*l[1])
        f,g=thickness(*l),thickness(*h)
        M+=D*(481+f+g)/6
        Z+=D*((l[1]+h[1])*(481+f+g)+l[1]*f+h[1]*g)/24
    z=Z/M
    demand(z==Q(2860638948009307,399396611826154800))
    def normal(row,c=0):
        x,y,h=row
        return tuple(Q(i,h-y*z) for i in (x,y,c))
    def dot(a,b):return sum(u*v for u,v in zip(a,b))
    for solid in (False,True):
        rows=[normal(sides[0])]
        for x,y,h in sides[1:-1]:
            for s in (-1,1):
                for c in ((-1,1) if solid and x==144 else (0,)):
                    rows.append(normal((s*x,y,h),c))
        for i,a in enumerate(rows):
            gap=max(dot(a,b)-dot(a,a) for j,b in enumerate(rows) if i!=j)
            demand(gap<0 if i==0 else gap>0)
        demand(len(rows)==(15 if solid else 13))
        demand(len(set(a[:2] for a in rows))==13)
    return str(z)
if __name__=="__main__":
    print("angular, all six tables verified by direct maximization",brute(12),brute(19))
    print("lift corner checks",sample())
    print("control centroid and projected multiplicities",control())
