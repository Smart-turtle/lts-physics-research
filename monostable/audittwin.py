"""Independent checks for the two-sign section calculation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from random import Random
from math import isqrt
from twin19 import budget,prices,radial,localrow,wlower,L,B,E
from audit19 import I,demand
from auditarm import exact_piece

def atan(z):
    # Rational upper and lower bounds, z in [0,1/2].
    demand(0<=z<=F(1,2))
    s=sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(20))
    return s,s+z**41/41
a,b=atan(F(1,5));c,d=atan(F(1,239))
p=16*a-4*d;P=16*b-4*c
demand(F(333,106)<p<P<F(355,113))

def theta(y,x):
    if x<0:
        l,h=theta(y,-x)
        return p-h,P-l
    if x<y:
        l,h=theta(x,y)
        return p/2-h,P/2-l
    if y*2<=x:return atan(F(y,x))
    l,h=atan(F(x-y,x+y))
    return p/4-h,P/4-l

def radial_audit(x,k):
    b,c=F(x,B),F(k,B)
    Y=b/(1-b*c)
    lo,hi=theta(1-b*c,b+c)
    s=(1+c*c)/(1+b*b)**2
    u=Y*I(F(1),1+Y*(b+c))
    upper=u+(hi-(1-b*c)*(b+c)/((1+b*b)*(1+c*c)))*s/2
    demand(upper<=F(radial(x,k),L))

def roots(J,U):
    w=F(J,J+2*U)
    def root(n):
        a=0;b=L*10**4
        while b-a>1:
            z=(a+b)//2
            if F(z,L*10**4)**n<w:a=z
            else:b=z
        return F(a,L*10**4),F(b,L*10**4)
    u,v=root(3)
    a,b=root(4)
    demand(J*((13+3*u)/8-2*b)<=budget(J,U))
    demand(budget(J,U)<=J*((13+3*v)/8-2*a)+10)

def independent(data,m,other,n):
    q,Y,e0,V,W,j=data
    ans=prices(*data,m,other,n)
    emax=min(3*L//4,e0 if other else e0*V*Y//(e0*L+V*Y))
    q,Y,e0,V,W,j,M=map(lambda a:F(a,L),(q,Y,e0,V,W,j,m*L//100))
    old=exact_piece([(F(1),q)],Y)
    D=prev=A=Z=F(0)
    for i in range(1,n+1):
        e=F(emax*i*i//(n*n),L)
        r=min(e,F(other[0],L),e*F(other[1],L)/W) if other else F(0)
        phi=exact_piece([(1-e,q),(1-r,q-V),(1-e0,q+e0/Y)],Y)-old
        d=max(D,j*phi/(3*j+2*phi))
        t=e/W
        if t>prev:
            def H(v):
                return (1+v/2)**-2
            # Antiderivative in the original t variable of the tangent.
            def primitive(v,z):
                u=1+v/2
                return -H(v)/2+(z-F(1,2))*(2/u**3-4/u**2)
            if other:
                def antider(v):
                    return -M/(2*(1-M)*(1+(1-M)*v)**2)
                A+=(d-D)*(antider(t)-antider(prev))/(t-prev)
            else:
                A+=(d-D)*(primitive(t,M)-primitive(prev,M))/(t-prev)
                Z+=(d-D)*(primitive(t,1-M)-primitive(prev,1-M))/(t-prev)
        D,prev=d,t
    demand(ans[0]<=L*(A+M*D/8))
    if not other:demand(ans[1]<=L*(Z+(1-M)*D/8))
    demand(min(ans)>=0)

def bounds(R):
    c=R.randrange(227,359)*E*R.choice((1,-1))
    x=R.randrange(B//5,6*B//5)
    t=E;r=R.randrange(1,8)*E
    k=R.randrange(B//6,B*2//3)
    v=R.randrange(L//15)
    K=isqrt(L*L+(min(abs(c),abs(c+t))*L//B)**2)
    Q=3*(1+isqrt(L*L+((max(abs(c),abs(c+t))*L+B-1)//B)**2))
    q,qa,Y,j=localrow(x,r,c,t,v,Q)
    J=R.randrange(8*L//10,15*L//10)
    W=wlower(q,qa,x,r,c,t,k,J,K,Q)
    for i,h in [(x,c),(x+r,c),(x,c+t),(x+r,c+t)]:
        g,l,b,s=F(h,B),F(k,B),F(i,B),F(v,L)
        a=(b+s)/(1-b*s)+g
        hmax=1+a*b/(1-b*g)
        lim=max(F(K,L), (b+g+l*(1-g*b))/(1-b*s)) if a>=0 else F(K,L)
        demand(F(K,L)**2<=1+g*g and F(Q,L)**2>=9*(1+g*g))
        demand(Y<=L*b/(1-b*g) and q>=L*a and qa>=L*abs(a))
        demand(F(j,L)<=b*I(F(1),hmax)/(1-b*g)+1/(3*F(Q,L)*hmax**3))
        for u in [lim,F(Q,L)]:
            if u>F(Q,L):continue
            demand(F(W,L)**3<=(1/u+F(L,Q))*(1-abs(a)/u)**3/(3*F(J,L)))
    radial_audit(x,c)
    roots(J,R.randrange(0,9*L//100))
    if W==0:return 0
    V=(x+R.randrange(B//4,B))*L//B
    e0=x*(k*L-B*v)//B**2
    mu=R.choice([45,46,47])
    n=R.choice([4,6,10])
    independent((q,Y,e0,V,W,J*2//3),mu,None,n)
    independent((q,Y,e0,V,W,j),mu,(R.randrange(L//2),R.randrange(L//2)),n)
    return 2

if __name__=='__main__':
    R=Random(15433)
    m=sum(bounds(R) for _ in range(240))
    demand(m>=400)
    print('angle and budget checks, local bound corners, sign integrals',240,960,m)
