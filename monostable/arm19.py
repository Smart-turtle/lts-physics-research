"""Unequal arcs. Exact integer bounds for the 3 and 11 piece split.
See arms.md. The main argument also allows repeated lifts away from
the final edge of the longer arm.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from angular19 import P,L,B,up,angular,upper_H
from functools import lru_cache
from collections import Counter
from time import perf_counter

def require(b,key):
    if not b:raise ArithmeticError(key)

def cutoff(H,j,a,b,c,d):
    # cot(t)=a/b > c/d = cot(Beta) implies t<Beta.
    M,N=(a*a,b*b) if abs(a*d)>=abs(b*c) else (c*c,d*d)
    require(a*d>b*c and b>0 and d>0,'cut order')
    require(upper_H(H[j],b,a)*(M+N)**2*b*d < L*(a*d-b*c)*N*N,(j,a,b,c,d))

def lower_bound(H):
    C=[0,1700,979,625,398,221,72,-68,-208,-352,-515,-710,-975,-1500]
    for j in range(1,14):
        cutoff(H,j,C[j]+(20 if j==13 else 3),1000,C[j],1000)
    # Up to twelve sides, and the two shortest splits on thirteen.
    for j in range(1,7):
        require(C[j]+C[13-j]>=0,('twelve',j))
    for j in (1,2):
        require(C[j]+C[14-j]>=0,('thirteen',j))
    return C

def initial(H):
    # Short cotangent g in (5/8,23/32).
    cutoff(H,3,627,1000,5,8)
    cutoff(H,11,-71,100,-23,32)
    # cot(beta-atan b) when g<23/32 and b<=1/8 is <216/233.
    cutoff(H,2,95,100,216,233)
    # cot(pi-beta-atan b) when g>5/8 and b<=1/16 is <-72/133.
    cutoff(H,10,-52,100,-72,133)
    for x in range(125,400):
        # short last tangent b in [x/1000,(x+1)/1000]
        y=x+1
        h=upper_H(H[2],32000-23*y,23000+32*y)
        # h / (1+b^2)^2 < b/(1+b^2) * sin^2 beta * (1+r+r^2)/3
        # with r=(1-g*b)/(1+b^2).
        R,T=(32000-23*y)*1000,32*(1000000+y*y)
        require(3*h*1000**3*(32**2+23**2)*T*T <
                 L*x*(1000000+x*x)*32**2*(T*T+R*T+R*R),('short arm',x))

def prepare(H):
    @lru_cache(maxsize=200000)
    def corner(x,y,g):
        d,f,r=B*B+x*x,B*B+y*y,B*B+g*g
        n=d*f
        D=B*B-x*y
        w=D+g*(x+y)
        z=B*B*(x+y)-g*D
        h=upper_H(H[9],B*w,z)
        u=(B*B+g*x)*f
        v=w*B*B
        return (up(B**8*h,n*n)
              -L*x*B**3*(n*n+u*n+u*u)//(3*d*r*n*n)
              -L*y*B**5*(u*u+u*v+v*v)//(3*r*n**3))

    @lru_cache(maxsize=4096)
    def short(g):
        return up(upper_H(H[3],B,g)*(B*B+g*g),B*B)

    def top(x,y,g,r,t):
        # x,y sides of length r, g side of length t.
        U=max(corner(i,j,k) for i in (x,x+r) for j in (y,y+r) for k in (g,g+t))
        val=U+up((106*r*r+27*t*t)*L,B*B)
        return up(val*(B*B+(g+t)**2),B*B),short(g+t)
    top.corner=corner
    return top

def integral(a,b):
    return L**5*(a*a+a*b+b*b)//(3*a**3*b**3)
def upper_int(a,b):
    return up(L**5*(a*a+a*b+b*b),3*a**3*b**3)

def gain(x,y,g,r,t,V):
    # V upper bound for v in units of L, b=x/B, k=y/B.
    X=x+r
    denom=B*L-X*V
    if denom<=0 or y*L<=B*V:return None
    q=up((X*L+B*V)*L,denom)-g*L//B
    qabs=max(q,up((g+t-x)*L,B))
    if qabs>=L:return None
    W=41*(L-qabs)//100
    # Move to a common subinterval 0..Y with gain at least
    # min(e,E*(1-u/Y),A*u).  Its final loss occurs at depth e.
    Y=x*B*L//(B*B+x*(g+t))
    E=x*(y*L-B*V)//(B*B)
    A=(5*x+2*B)*L//(5*B)
    if min(E,Y,W)<=0:return None
    # Chord with exact peak location m=Y*E/(E+A*Y).
    M=Y*E*L
    N=E*L+A*Y
    m=M//N
    n=up(M,N)
    h=up(Y*q,L)+L
    h0=Y*q//L+L
    d=L+up((q-A)*M,N*L)
    if min(h0,d)<=0 or q>=A:return None
    old=upper_int(L,h0)
    delta=(m*integral(L,d)+(Y-n)*integral(d,h)-Y*old)//L
    # The slope of each side is at most 15/4.
    j=Y*integral(L,h)//L+4*L//45+4*L**4//(45*h**3)
    e=up(A*M,N*L)
    if min(j,delta)<=0:return None
    # J D(e) >= J*delta/(3J+2*delta).
    JD=j*delta//(3*j+2*delta)
    u=up(11*L*e,20*W)
    weight=9*((2*L+u)*L**2//(2*(L+u)**2)+L//8)//20
    return j,weight*JD//L

def compare(x,y,g,r,t,F,S,n):
    # decreasing long-side budget as the terminal edge gains slack
    d=B*B+(x+r)**2
    H=(B*B+x*g)*L//d
    loss=x*x*(3*L**2+2*H*L+H*H)//(3*d*L)
    if not loss:return False
    vmax=up(L*F,loss)
    for i in range(n):
        U=min(S,F-i*F//n)
        R=gain(x,y,g,r,t,up((i+1)*vmax,n))
        if R is None:return False
        j,b=R
        if (j+2*U)*187**3>8*j*100**3 or 4*b<=3*U:
            return False
    return True

def run(H=None,n=5,detail=False):
    start=perf_counter()
    if H is None:H=angular(P,13,True)
    lower_bound(H)
    initial(H)
    print("angular tests passed",flush=True)
    bound=prepare(H)
    cells=[(0,0,i*B//32,4*B,B//32) for i in (20,21,22)]
    counts=Counter();depth=Counter();volume=0
    while cells:
        x,y,g,r,t=cells.pop()
        volume+=r*r*t
        if x+r<B//16 or (B*B+x*x)*(B*B+y*y)>9*B**4:
            counts['range']+=1;continue
        F,S=bound(x,y,g,r,t)
        if F<0:
            counts['angle']+=1;continue
        if x and y and compare(x,y,g,r,t,F,S,n):
            counts['lift']+=1;continue
        if min(r,t)<1 or r<=1:
            raise ArithmeticError(('unresolved',x,y,g,r,t,F,S,counts))
        volume-=r*r*t
        depth[r]+=1
        r//=2
        ts=[g]
        if r<=4*t and t>1:
            t//=2
            ts.append(g+t)
        cells.extend((i,j,k,r,t) for i in (x,x+r) for j in (y,y+r) for k in ts)
        if detail and sum(depth.values())%20000==0:
            print('status',x,y,g,r,t,counts,round(perf_counter()-start,2),flush=True)
    require(volume==3*(4*B)**2*(B//32),'volume')
    print('verified',counts,'smallest b,k step',min(depth)//2,'of',B,'seconds',round(perf_counter()-start,3),flush=True)
    return counts
if __name__=='__main__':run()
