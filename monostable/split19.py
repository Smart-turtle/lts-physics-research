"""Exact joint tests for two different chains. See split.md."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from angular19 import P,L,B,up,angular,upper_H
from lift19 import icbrt
from arm19 import cutoff,integral,upper_int,require
from functools import lru_cache
from collections import Counter
from time import perf_counter

Q=34*L//10
JTOP=2*L
Q0=107*L//100
E=B//1024
A0=B//32

def transfer(H):
    # Signed cotangent c. Tangents b=x/B (last), k=y/B (before last).
    @lru_cache(maxsize=400000)
    def corner(m,x,y,c):
        d,f,r=B*B+x*x,B*B+y*y,B*B+c*c
        n=d*f
        D=B*B-x*y
        w=D-c*(x+y)
        z=B*B*(x+y)+c*D
        h=upper_H(H[m-2],B*w,z)
        u=(B*B-c*x)*f
        v=w*B*B
        start=up(B**8*h,n*n)
        if u<0:
            require(y==0,'terminal crosses')
            start+=up(3*L*x*B**3*(-u)**3,d*r*n*n*(n-u))
        if v<0 and y:
            require(u>0,'both negative')
            start+=up(3*L*y*B**5*(-v)**3,r*n**3*(u-v))
        return (start-L*x*B**3*(n*n+u*n+u*u)//(3*d*r*n*n)
                -L*y*B**5*(u*u+u*v+v*v)//(3*r*n**3))
    def box(m,x,y,c,r,t):
        pts=(x,x+r)
        yy=(y,y+r) if y>=0 else (0,)
        j=m if y>=0 else m+1
        s=max(corner(j,i,k,h) for i in pts for k in yy for h in (c,c+t))
        extra=up(80*L*((2 if y>=0 else 1)*r*r+t*t),B*B)
        n=max(c*c,(c+t)**2)
        return up((s+extra)*(B*B+n),B*B)
    box.corner=corner
    return box

def slack(x,X,c,margin):
    d=B*B+X*X
    # 1-b*c bounded below on the cell.  c is an upper bound.
    h=(B*B-max(c*X,c*x))*L//d
    if h<0:return None
    cost=x*x*(3*L**2+2*h*L+h*h)//(3*d*L)
    if not cost:return None
    return up(L*margin,cost)

def rowfacts(x,X,c,t,v):
    C=c+t
    # h_*=tan(l+arctan v) <= sqrt(8) by support bound.
    den=B*L-X*v
    hmax=283*L//100
    if den>0:hmax=min(hmax,up((X*L+B*v)*L,den))
    q=hmax+up(L*C,B)
    qa=max(q,up(-(x+c)*L,B))
    Y=x*B*L//(B*B-c*x)
    h=L+up(q*Y,L)
    require(Y>0 and h>0,'heights')
    lower=Y*integral(L,h)//L+L**5//(3*Q*h**3)
    return q,qa,Y,lower

def pre(box,m,c,t):
    ans=[]
    for x in range(A0,3*B,E):
        val=box(m,x,-1,c,E,t)
        if val>=0:
            require((x+E)*(c+t)<B**2,('cross',m,x,c,t,val))
            ans.append((x,val))
    return ans

def stats(arm,c,t,low):
    bot=3*B;top=0;j=10*L;mx=0;ab=0
    for x,A in arm:
        if A<low:continue
        v=slack(x,x+E,c+t,A-low)
        require(v is not None,'pre slack')
        q,qa,Y,j0=rowfacts(x,x+E,c,t,v)
        bot=min(bot,x)
        top=max(top,x+E)
        j=min(j,j0)
        ab=max(ab,qa)
        mx=max(mx,A)
    if not top:return None
    return bot,top,j,mx,ab

def jupper(bot,c):
    # Integrate the maximum of the last line and the disk bound y.
    q=(bot+c)*L//B
    if q>=L:return up(L*L,3*q)
    return up(L**3+L**2*(L-q)+L*(L-q)**2+(L-q)**3,3*L**2)

def width(q,qa,x,X,c,t,y,J):
    # The actual penultimate slope is (b+c+D*(1-bc))/(1-b*v), D >= k.
    C=c+t
    p=max(Q0, ((x+c)*B*B+y*(B*B-max(C*x,C*X)))*L//B**3)
    # For a negative terminal slope use the other side's guaranteed 1.07.
    a=max(0,up(-(x+c)*L**2,B*Q0))
    b=max(0,up(q*L,p))
    def which(v,f):
        if f>=L:return 0
        return icbrt((L-f)**3*L**2*(Q+v)//(3*J*Q*v))
    return min(which(Q,up(qa*L,Q)),which(Q0,a),which(p,b))

def group_gain(q,Y,E0,V,W,j,n=6,weight=45):
    # Quantities in L units. Use the concave half of f(2 delta/J) for each row.
    if min(Y,E0,V,W,j)<=0:return 0
    h=up(Y*q,L)+L
    h0=Y*q//L+L
    if h0<=0:return 0
    old=Y*upper_int(L,h0)
    U=V*Y*E0//(V*Y+L*E0)
    U=min(U,75*L//100)
    D=G=s=0
    for i in range(1,n+1):
        # Chord lower bound at e. Central plateau between a=e/V
        # and b=Y*(1-e/E0).
        e=U*i*i//(n*n)
        a=L*e//V
        A=up(L*e,V)
        b=Y*(E0-e)//E0
        R=up(Y*(E0-e),E0)
        lo=L-e+up(q*(A if q>=0 else a),L)
        hi=L-e+up(q*(R if q>=0 else b),L)
        if min(lo,hi)<=0:break
        delta=(a*integral(L,lo)+max(b-A,0)*integral(lo,hi)+
                 (Y-R)*integral(hi,h)-old)//L
        d=max(D,delta*j//(3*j+4*delta)) if delta>0 else D
        u=up((100-weight)*L*e,100*W)
        G+=(d-D)*(2*L+s+u)*L**3//(2*(L+s)**2*(L+u)**2)
        D,s=d,u
    return weight*(G+D//8)//100

from heapq import heappop, heappush

class Side:
    def __init__(self,box,m,c,t,left):
        self.m=m;self.c=c;self.t=t;self.short=left
        self.box=box
        self.curves=pre(box,m,c,t)
        self.cache={}
        self.cnt=Counter()
    def bound(self,low):
        self.low=low
        self.facts=stats(self.curves,self.c,self.t,low)
        return self.facts
    def start(self,partner,j,mu,J):
        self.J=J
        self.mu=mu
        self.minh=partner[0]
        self.j=j
        self.heaps=[[]]
        self.active=set()
        # Subdivide first on a grid of step 1/16, dropping invalid sectors.
        self.queue(0,0,4*B)
    def queue(self,x,y,r):
        X=x+r
        bot,top,*_=self.facts
        if x>=top or X<=bot or (B*B+x*x)*(B*B+y*y)>9*B**4:return
        c,t=self.c,self.t
        C=c+t
        if r>B//16 or X*C>=B*B:
            self.divide(x,y,r)
            return
        if x==0:
            self.divide(x,y,r)
            return
        key=x,y,r
        if key not in self.cache:
            self.cache[key]=self.box(self.m,x,y,c,r,t)
        val=self.cache[key]
        if val<self.low:return
        v=slack(x,X,C,val-self.low)
        if v is None or y*L<=B*v:
            data=(0,0,0)
        else:
            q,qa,Y,_=rowfacts(x,X,c,t,v)
            W=width(q,qa,x,X,c,t,y,self.J)
            E0=x*(y*L-B*v)//(B*B)
            V=(x+self.minh)*L//B
            data=(q,Y,E0,V,W)
        self.active.add(key)
        for p in self.heaps:heappush(p,(0,-r,x,y,data))
    def divide(self,x,y,r):
        require(r>1,'grid')
        h=r//2
        for i in (x,x+h):
            for k in (y,y+h):self.queue(i,k,h)
    def least(self,idx):
        p=self.heaps[idx]
        while p:
            z,R,x,y,data=p[0]
            if (x,y,-R) not in self.active:
                heappop(p);continue
            if data is None:return z,-R,x,y
            heappop(p)
            if len(data)==3:price=0
            else:
                price=group_gain(*data,self.j,weight=self.mu)
                self.cnt['gain']+=1
            heappush(p,(price,R,x,y,None))
        return 2*L,0,0,0
    def expand(self,entry):
        z,r,x,y=entry
        self.active.remove((x,y,r))
        self.cnt['split']+=1
        self.divide(x,y,r)

def test(pair,lo,hi,stop=E,details=False):
    A,D=pair
    a=A.bound(lo);d=D.bound(lo)
    if not a or not d:return True
    hi=min(hi,a[3],d[3]);j=a[2]+d[2]
    if details:print('bounds',[(round(l/B,3),round(r/B,3),round(z/L,4),round(u/L,5),round(v/L,4)) for l,r,z,u,v in (a,d)],'target',round(.75*hi/L,6))
    if 187**3*(j+2*hi)>8*100**3*j:return False
    mu=45
    for X,M in ((190,46),(192,47)):
        if X**3*(j+2*hi)<=8*100**3*j:mu=M
    J=min(JTOP,jupper(a[0],A.c)+jupper(d[0],D.c))
    require(J>0,'upper')
    if J<j:return True
    A.start(d,j,mu,J);D.start(a,j,mu,J)
    for idx in (0,):
        while True:
            l=A.least(idx);h=D.least(idx)
            T=l[0]+h[0]
            # Section 5: the retained 2*(U/J)*(H/8) pays for the mixed term.
            ok=T*(12*J+16*T)>9*J*hi
            if ok or max(l[1],h[1])<=stop:
                if details:print(idx,ok,[(round(q/L,5),round(r/B,5),round(x/B,4),round(y/B,4)) for q,r,x,y in (l,h)],A.cnt,D.cnt)
                if not ok:return False
                break
            if l[1]>=h[1]:A.expand(l)
            else:D.expand(h)
    return True

def setup(box,m,g,t):
    return Side(box,m,g,t,True),Side(box,14-m,-g-t,t,False)
def run(H=None,verbose=False):
    start=perf_counter()
    if H is None:H=angular(P,10,True)
    cutoff(H,4,401,1000,398,1000)
    cutoff(H,10,-512,1000,-515,1000)
    cutoff(H,3,628,1000,625,1000)
    cutoff(H,9,-349,1000,-352,1000)
    # For b<=1/32 use monotonicity of (c+b)/(1-bc).
    require((528*32+1024)*1000<625*(1024*32-528),'short minimum')
    require((-407*32+1024)*1000<-352*(1024*32+407),'long minimum')
    require(407*1000<=398*1024 and 515*1024<=528*1000,'cot range')
    require(Q0**2*1024**2<=(1024**2+407**2)*L**2 and
            Q**2*1024**2>=9*(1024**2+528**2)*L**2,'slope')
    require((1024**2+528**2)*11*L<=7*1024**2*JTOP,'J upper')
    bt=transfer(H)
    # A stack of rectangles in (g,U).  Only portions unresolved
    # at a coarse level are passed to finer cotangent cells.
    nums=[0,15,26,34,39,42,44,46,48]
    bands=[(L*i//1000,L*j//1000) for i,j in zip(nums,nums[1:])]
    bands.append((L*nums[-1]//1000,20*L))
    cells=[(i*E,min(8,528-i)*E,bands) for i in range(407,528,8)]
    area=0;hist=Counter();tot=Counter()
    while cells:
        g,t,parts=cells.pop()
        pair=setup(bt,4,g,t)
        # The direct free-start bound also holds before local comparison.
        upper=min(up(upper_H(H[4],B,g+t)*(B*B+(g+t)**2),B*B),
                  up(upper_H(H[10],B,-g)*(B*B+(g+t)**2),B*B))
        require(upper<20*L,'initial bound')
        pending=[];todo=list(parts)
        while todo:
            lo,hi=todo.pop()
            stop=max(E//2,t//2)
            if lo>upper or test(pair,lo,min(hi,upper),stop):
                area+=t*(hi-lo);hist[t]+=1
            elif t>E:
                pending.append((lo,hi))
            elif hi-lo>L//1000:
                mid=(hi+lo)//2
                todo.extend(((lo,mid),(mid,hi)))
            elif t>E//4:
                pending.append((lo,hi))
            elif not test(pair,lo,min(hi,upper),E//8,True):
                raise ArithmeticError(('open',g,t,lo,hi))
            else:
                area+=t*(hi-lo);hist[t]+=1
        if pending:
            require(t%2==0,'cot step')
            cells.extend(((g,t//2,pending),(g+t//2,t//2,pending)))
        for a in pair:tot.update(a.cnt)
        if verbose:print('cell',g,t,len(parts),len(pending),tot,round(perf_counter()-start,2),flush=True)
    require(area==(528-407)*E*20*L,'domain')
    print('3+9 verified, cot step histogram',sorted(hist.items()),'tests',tot,'seconds',round(perf_counter()-start,2),flush=True)
    return hist
if __name__=='__main__':run()
