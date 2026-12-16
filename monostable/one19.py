"""Exact single-facet exclusion, including nonsymmetric perturbations.
See one.md.  No scientific libraries needed."""
import json
from fractions import Fraction as F
from pathlib import Path

def require(test):
    if not test: raise ArithmeticError("certificate failed")

def ray(lines):
    # Integral on 0..infinity, via an upper envelope.
    stack=[]
    for v,u in sorted((v,u) for u,v in lines):
        while stack:
            a,b,t=stack[-1]
            if b==v:
                require(a<=u)
                stack.pop()
                continue
            z=(a-u)/(v-b)
            if z>t:break
            stack.pop()
        stack.append((u,v,z if stack else F(0)))
    I=F(0)
    for (u,v,t),(_,_,s) in zip(stack,stack[1:]):
        a=u+v*t
        b=u+v*s
        require(a>0 and b>0 and s>t)
        I+=(s-t)*(a*a+a*b+b*b)/(3*a**3*b**3)
    u,v,t=stack[-1]
    a=u+v*t
    require(a>0 and v>0)
    return I+1/(3*v*a**3)

def moment(data,sgn,e,cap=F(0),j=3,d=F(2,5)):
    return sum(ray([(sgn*p+e-(cap if i==j else 0),
                     h*(q+d*p)+e*(1+d))
                    for i,(p,q) in enumerate(data)]) for h in (-1,1))

def certificate(data,eps,log=False):
    d=F(2,5)
    u=eps*(1+d)
    slopes=[q+d*p for p,q in data]
    J0=moment(data,-1,eps)
    J1=moment(data,-1,-eps)
    K1=moment(data,1,-eps)
    r3=K1/J0
    hi,lo=max(slopes),-min(slopes)
    alpha=1-max((slopes[3]+u)/(hi-u),(-slopes[3]+u)/(lo-u))
    require(hi>u and lo>u and alpha>0)
    W3=(1/(hi+u)+1/(lo+u))*alpha**3/(3*J1)
    m=F(9,20)
    x=F(1,4)
    # Round W, D down and r^2 up on the grid of millionths.
    def floor_root(a):
        left,right=0,10**6
        require(0<=a<1)
        while right-left>1:
            t=(left+right)//2
            if F(t,10**6)**3<=a:left=t
            else:right=t
        return F(left,10**6)
    W=floor_root(W3)
    J2=moment(data,-1,eps,x*W)
    D=1-floor_root(J1/J2)-F(1,10**6)
    r2=floor_root(r3**2)+F(1,10**6)
    s=(1-m)*x
    g=m*D*(2+s)/(2*(1+s)**2)
    h=m*D
    gap=F(1,2)/(1-2*g/3)**3 - F(3,2)*r2-r3*(1-h)
    if log:
        print('epsilon and W,D,r2',eps,W,D,r2)
        print('J0,J1,K1,J2 max ratio, gap, scaled down by integer division')
        print([int(v*10**6) for v in (J0,J1,K1,J2,r3,gap)])
    require(0<r3<=F(100,187)**3 and 0<D<1)
    return gap
def read():
    return [(F(x,10**7),F(y,10**7)) for x,y in
            json.loads((Path(__file__).parent/'polar.json').read_bytes())]
if __name__=="__main__":
    A=read()
    require(certificate(A,F(1,1000),True)>0)
