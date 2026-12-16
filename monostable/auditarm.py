"""Independent small full-grid maximization and rational checks for arm19."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from random import Random
from angular19 import angular,upper_H,P,L,B
from arm19 import gain,prepare,require
from audit19 import positive,ceil,I,demand

def all_rows(p):
    # Construct every octant of the ray grid by quarter turns.
    q=[(u,p) for u in range(p)]+[(p,v) for v in range(p,0,-1)]
    rays=([(-a,-b) for a,b in q]+[(-b,a) for a,b in q]
          +q+[(b,-a) for a,b in q]+[(0,-p)])
    U=angular(p,13,True)
    cur=[0]*len(rays)
    for l in range(1,14):
        nxt=[]
        for j,(y,w) in enumerate(rays):
            T=y*y+w*w
            optimum=F(0)
            for i in range(max(0,j-2*p+1),j+1):
                x,v=rays[i]
                r,d=x*x+v*v,x*y+v*w
                X,Y=F(x*d,r),F(y)
                m=F(d*(v*y-x*w),3*r*T**2)
                raw=cur[i]*F(d*d,r*T)**2+L*m*(8*positive(-X,-Y)-positive(X,Y))
                optimum=max(optimum,raw)
            nxt.append(ceil(optimum)+ceil(F(440*L,8*p*p)))
        demand(nxt==U[l])
        for i,(x,y) in enumerate(rays):
            if i:demand(upper_H(nxt,x,y,p)==nxt[i])
        cur=nxt
    return len(rays)

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]
def corner_check(F9,fn,x,y,z):
    b,k,g=F(x,B),F(y,B),F(z,B)
    # Obtain the vertices from successive orthogonal projections.
    def project(v,c):
        a,b=v
        return (a-c*b)/(1+c*c),(b+c*a)/(1+c*c)
    p=(F(1),F(0));q=project(p,b);r=project(q,k)
    def integral(u,v):
        alpha=u[0]+g*u[1];beta=v[0]+g*v[1]
        return cross(u,v)*(alpha**2+alpha*beta+beta**2)/(3*(1+g*g))
    h=r[0]+g*r[1];c=r[1]-g*r[0]
    D=h.denominator*c.denominator
    val=upper_H(F9,int(D*h),int(D*c))*(r[0]**2+r[1]**2)**2-L*(integral(p,q)+integral(q,r))
    demand(val<=fn(x,y,z)<=val+3)

def exact_piece(lines,Y):
    points={F(0),Y}
    for i,(u,v) in enumerate(lines):
        for a,b in lines[:i]:
            if b!=v:
                k=(u-a)/(b-v)
                if 0<k<Y:points.add(k)
    z=sorted(points)
    def H(t):return max(a+b*t for a,b in lines)
    return sum((j-i)*I(H(i),H(j)) for i,j in zip(z,z[1:]))

def gain_check(x,y,z,r,t,V):
    res=gain(x,y,z,r,t,V)
    if res is None:return 0
    j,G=res
    Y=F(x*B,B*B+x*(z+t))
    E=F(x*(y*L-B*V),L*B*B);A=F(x,B)+F(2,5)
    # Use the exact unrounded peak from the verifier's rounded triangle.
    Y=F(int(Y*L),L);E=F(int(E*L),L);A=F(int(A*L),L)
    cap=E*A*Y/(E+A*Y)
    count=0
    for i,o,m in ((x,y,z+t),(x+r,y,z),(x,y+r,z),(x+r,y+r,z+t)):
        b,k,g=F(i,B),F(o,B),F(m,B)
        for v in [F(0),F(V,L)]:
            q=(b+v)/(1-b*v)-g
            Y0=b/(1+b*g)
            U=b*(k-v)/(1-b*v)
            # Tail bound plus original terminal integral.
            M=1+q*Y0
            J=Y0*I(F(1),M)+F(4,45)*(1+1/M**3)
            demand(F(j,L)<=J)
            W=F(41,100)*(1-abs(q))
            old=[(F(1),q),(1-U,q+U/Y0),(F(1),-g-F(2,5))]
            new=[(1-cap,q)]+old[1:]
            gap=exact_piece(new,Y0)-exact_piece(old,Y0)
            u=F(11,20)*cap/W
            margin=F(9,20)*(F(1,8)+(2+u)/(2*(1+u)**2))*J*gap/(3*J+2*gap)
            demand(G<=L*margin)
            count+=1
    return count
def sample(num):
    H=angular(P,11,True);top=prepare(H)
    rnd=Random(32910)
    n=0
    for _ in range(num):
        x=rnd.randrange(B//4,B)
        y=rnd.randrange(B//7,3*B//5)
        z=rnd.randrange(20*B//32,23*B//32)
        t=2**rnd.randrange(3,12)
        r=4*t
        corner_check(H[9],top.corner,x,y,z)
        n+=gain_check(x,y,z,r,t,rnd.randrange(L//14))
    demand(n>5*num)
    return num,n
if __name__=='__main__':
    print('direct full-circle maxima, 13 rows per grid',all_rows(8),all_rows(14))
    print('corner and affine integrals',sample(160))
