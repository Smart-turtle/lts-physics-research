"""Cross-check selected geometry and all transitions of small restricted grids.
Independent fractions, no floating point. Does not replace the covering proof."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from random import Random
from math import isqrt
from cut19 import L,P,B,E,angular,upper_H,transfer,localrow,allowed,stronger
from audit19 import demand,positive,ceil
from auditarm import cross
from auditsplit import corner

def restricted(p,start,steps):
    # Build the eight octants by signed permutation of the first one.
    q=[(i,p) for i in range(p)]+[(p,i) for i in range(p,0,-1)]
    ray=([(-x,-y) for x,y in q]+[(-y,x) for x,y in q]+q
          +[(y,-x) for x,y in q]+[(0,-p)])
    beg=4*p-start
    rows=angular(p,steps,True,start)
    old=[0]*len(ray)
    for n in range(1,steps+1):
        row=[0]*len(ray)
        for j in range(beg,len(ray)):
            y,w=ray[j]; T=y*y+w*w
            best=F(0)
            for i in range(beg,j+1):
                x,v=ray[i]; S=x*x+v*v; dot=x*y+v*w;det=v*y-x*w
                if dot<=0 or det<0:continue
                a=F(x*dot,S);b=F(y)
                z=F(dot*det,3*S*T*T)*(8*positive(-a,-b)-positive(a,b))
                best=max(best,F(dot*dot,S*T)**2*old[i]+L*z)
            row[j]=ceil(best)+ceil(F(440*L,8*p*p))
            demand(upper_H(row,y,w,p)==row[j])
        demand(row==rows[n])
        old=row
    return len(ray)-beg

def prefix(H,c,steps,seed):
    # Starting at the dividing ray D, project successively towards the root.
    # All turns are clockwise or counterclockwise in one orientation.
    v=(c,F(1));D=v; mass=F(0)
    for i in range(steps):
        k=F(seed.randrange(6,23),128)
        den=1+k*k
        w=((v[0]-k*v[1])/den,(v[1]+k*v[0])/den)
        x=c*v[1]-v[0];y=c*w[1]-w[0]
        demand(x>=0 and y>=0)
        mass+=8*cross(v,w)*(x*x+x*y+y*y)/3
        v=w
    # Max total turn 7*22/128 is below the shortest permitted start.
    d=F(seed.randrange(24,80),128)
    mass*=d**4
    rho2=(D[0]**2+D[1]**2)*d*d
    sign=(1+c*c)
    R=1/d
    h=upper_H(H[steps],0,1)
    demand(mass*R**4<=F(h,L)*sign**3)
    u=int(L*mass);d0=c*B
    demand(d0.denominator==1 and u>0)
    top=allowed(steps+1,int(d0),0,h,u)
    demand(R<=F(top,L))
    demand(F(top-1,L)**4<=F(h,u)*sign**3<=F(top,L)**4)
    return 1

def lowroot(x):
    return F(isqrt(x.numerator*L**2//x.denominator),L)
def highroot(x):return lowroot(x)+F(1,L)

def sample(rng,i):
    m=rng.choice((6,7,8)); t=rng.choice((E//2,E,2*E,4*E))
    c=rng.randrange(-210,210)*E;r=rng.choice((E//4,E,4*E,B//32))
    x=rng.randrange(B//6,9*B//8)
    if i%4==0:
        c=-rng.randrange(36,212)*E
        x=-c-rng.randrange(1,min(-c-B//512,B//18))
    if i%4==1:c=-t//2
    y=rng.randrange(B//10,5*B//4)
    v=rng.randrange(0,L//13)
    K=int(L*lowroot(1+F(min(abs(c),abs(c+t)) if c*(c+t)>=0 else 0,B)**2))
    Q=rng.randrange(17*L//10,3*L)
    S=rng.randrange(17*L//10,3*L)
    J=rng.randrange(3*L//4,15*L//10)
    q,qa,_,_=localrow(x,r,c,t,v,Q)
    W=stronger(q,qa,x,r,c,t,y,J,K,Q,S,m,[0]+[Q]*(m-1))
    pos=neg=arc=both=0
    for a,d,z,bv in ((x,y,c,0),(x+r,y+r,c+t,v),(x,y+r,c+t,v),(x+r,y,c,0)):
        b,k,g,u=F(a,B),F(d,B),F(z,B),F(bv,L)
        f=(b+u)/(1-b*u)+g
        if abs(f)>F(qa,L) or f>F(q,L):raise ArithmeticError('terminal')
        lim=highroot(1+g*g)
        rmin=max(lim,(b+g+k*(1-b*g))/(1-b*u))
        rmax=F(Q,L);smax=F(S,L)
        h=1-b*k-g*(b+k)
        if h>=0:
            # Independent sine formula from the two orthogonal projections.
            dx,dy=1-b*k,b+k
            norm2=(1+g*g)*(dx*dx+dy*dy)
            si=(dx-dy*g)**2/norm2
            # 1-cos(s/k) >= (1-cos(s))/k^2 by concavity of sine.
            # Work with the smaller angle if the cosine is negative.
            parts=m-2
            z=1-lowroot(1-si)
            rmin=max(rmin,highroot(norm2)/(1-z/(parts*parts))**parts)
            arc+=1
        if rmin>rmax:continue
        demand(W>=0)
        if f>=0:pos+=1
        else:neg+=1
        for A in (rmin,(rmin+rmax)/2,rmax):
            for D in (lim,(lim+smax)/2,smax):
                width=(1/A+1/D)*(1-max(f/A,-f/D))**3/(3*F(J,L))
                demand(F(W,L)**3<=width)
                both+=1
    return pos,neg,arc,both

def audit():
    rng=Random(37590)
    cap=[(6,-154),(7,0),(8,154)]
    a=sum(restricted(p,2*p+d,m)*m for p in (8,13) for m,d in [(6,-2),(7,0),(8,2)])
    print('restricted grid maxima',a,flush=True)
    # Compare the two angular safety margins by rational bounds.
    demand(2*F(4,17)-F(214,1024)>F(154,P))
    n=0
    for m,d in cap:
        H=angular(P,m,True,2*P+d); box=transfer(H)
        for i in range(100):
            c=rng.randrange(-214*E,214*E)
            n+=prefix(H,F(c,B),rng.randrange(1,m),rng)
            corner(H,box.corner,m,rng.randrange(0,4*B+1),rng.randrange(0,4*B+1),c)
            corner(H,box.corner,m+1,rng.randrange(0,3*B+1),0,c)
    print('prefix tests and signed corners',n,2*n,flush=True)
    counts=[sum(r) for r in zip(*(sample(rng,i) for i in range(640)))]
    demand(min(counts)>0)
    print('nonnegative and negative slopes, s>=0, width tests',*counts)
if __name__=='__main__':audit()
