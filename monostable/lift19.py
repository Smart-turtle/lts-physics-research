"""Strictly integral proof over mirror pairs. See proof.md for the target."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from angular19 import L,B,P,up,first_edge,angular,upper_H,outer,verify_short
from collections import Counter
from time import perf_counter
def icbrt(n):
    if n<0:raise ValueError(n)
    if n<8:return int(n>0)
    a=1<<((n.bit_length()+2)//3)
    while True:
        b=(2*a+n//(a*a))//3
        if b>=a:return a
        a=b

def width(j,x,y,r,l,h):
    # Q=(l/h)*d. The ratio 1-b/Q is bounded at b high and k low.
    u=(l-h)*(x+r)+l*y
    v=l*(x+r+y)
    return icbrt(2*B*h*u**3*L**4//(3*j*l*(x+y+2*r)*v**3))

def bounds(x,y,r,qi):
    X,Y=x+r,y+r
    d=x+y
    m,n=first_edge(x)
    M,N=first_edge(X)
    low=(2*L*x*M//(X*N)+2*L*B**7//(3*(X+Y)*(B*B+X*X)**3))
    high=(up(2*L*X*m,x*n)+up(2*L*B**7,3*d*(B*B+x*x)**3))
    a,D=B*B-x*y,(B*B+x*x)*(B*B+y*y)
    if qi==0:
        # Q/d in [1,6/5].
        low-=up(2*L*B**7*a**3,3*6*d*D**3)
        w=min(width(high,x,y,r,1,1),width(high,x,y,r,6,5))
    else:
        # Q/d>=6/5 and Q<=3.
        low-=up(2*L*(3*B-d)*B**6*a**3,9*d*D**3)
        w=min(width(high,x,y,r,6,5),
              icbrt(2*(3*B-X)**3*L**4//(9*high*(3*B)**3)))
    return low,high,w

def gains(x,y,r,j,w,pair,n):
    # e_i = (i/n) * max loss of an active height.
    M=(x+r)**2
    b=x*x
    V=B*B
    U=x*y
    if pair:
        E,F=U,n*V
        mu,nu=11,20
    else:
        E,F=U*2*x,n*V*(2*x+y)
        mu,nu=1,2
    l=G=s=0
    c=L*(V+M)//V
    for i in range(1,n+1):
        z=E*i
        u=(L-L*z//F if pair else L+up(L*(M-2*b)*z,F*2*b))
        v=c-up(L*(U+M)*z,F*U)
        if min(u,v)<=0:raise ArithmeticError((x,y,r))
        A=L**2*(L*L+L*u+u*u)//(3*u**3)
        C=up(L**5*(c*c+c*v+v*v),3*c**3*v**3)
        delta=max(0,(2 if pair else 1)*x*B*z*(A-C)//(M*F))
        zeta=max(l,L-1-icbrt(j*L**3//(j+delta)))
        t=up(mu*z*L*L,nu*F*w)
        G+=(zeta-l)*(2*L+s+t)*L**3//(2*(L+s)**2*(L+t)**2)
        l,s=zeta,t
    if pair:return 9*G//20,9*l//20
    return G,l

def exclude(x,y,r,S,qi,n):
    j0,j1,w=bounds(x,y,r,qi)
    if j0<=0 or w<=0:return False
    r3=up(L*(j0+S),8*j0)
    if 187**3*r3>100**3*L:return False
    r2=icbrt(r3*r3*L)+1
    def passes(g,h):
        return (3*L)**3*L > (3*L-2*g)**3*(3*r2+2*up(r3*(L-h),L))
    g,h=gains(x,y,r,j1,w,False,n)
    if not passes(g,h):return False
    a,b=gains(x,y,r,j1,w,True,n)
    return passes(min(g,a),min(h,b))

def run(n=6):
    t0=perf_counter()
    short=verify_short()
    H=angular()
    if H[4*P-P//4]*40>=L:
        raise ArithmeticError('small angles')
    bound=outer(H)
    print("angular",short,H[4*P-P//4],flush=True)
    count=Counter();minr=B
    cells=[(0,0,4*B)]
    while cells:
        x,y,r=cells.pop()
        minr=min(minr,r)
        if x+y>3*B or 8*(x+y+2*r)<=B:
            count["outside"]+=1
            continue
        S=2*bound(x,y,r)
        if S<0:
            count["section"]+=1
            continue
        if x and y and (x+r)*(y+r)<B**2 and x+r<3*B:
            if (exclude(x,y,r,S,0,n) and
                (6*(x+y)>15*B or exclude(x,y,r,S,1,n))):
                count["lift"]+=1
                continue
        if r<=1:
            raise ArithmeticError(("open",x,y,r,S,count))
        r//=2
        cells.extend([(x,y,r),(x+r,y,r),(x,y+r,r),(x+r,y+r,r)])
    if (sum(count.values())-1)%3:raise ArithmeticError("partition")
    print("verified",dict(count),"finest",minr,B,"seconds",round(perf_counter()-t0,2),flush=True)
    return count
if __name__=="__main__":
    run()
