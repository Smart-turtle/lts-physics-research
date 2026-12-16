"""Two signs and the split at the terminal vertex. Integer bounds."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from split19 import *
from math import isqrt

def budget(J,U):
    # J times 13/8 + 3/(8(1+x)^(1/3)) - 2/(1+x)^(1/4), x=2U/J.
    a=icbrt(L**3*J//(J+2*U))+1
    b=isqrt(isqrt(L**4*J//(J+2*U)))
    return up(J*(13*L+3*a-16*b),8*L)

def radial(x,c):
    # b>=x/B, cot T>=c/B. Integrate the last tangent followed by
    # a constant radius. atan z <= z, after splitting off pi/4.
    d=B*B+x*x
    A=B*B-c*x
    if A<=0:return 2*L
    D=B*(c+x)
    z=up(x*B*L*(d*d+A*d+A*A),3*d**3)
    # u = atan2(A,D). Use the arctangent addition formula near 1.
    if D>=0:
        if A<=D:
            t=up(L*A,D)
            U=min(t,up(355*L,452)+up((t-L)*L,t+L)+up((L-t)**3*L,3*(L+t)**3))
        else:
            U=min(up(355*L,226),up(355*L,452)+up(L*(A-D),A+D))
    else:
        U=up(355*L,226)+up(-D*L,A)
    return z+up((U-A*D*L//(A*A+D*D))*(B*B+c*c)*B*B,2*d*d)

def localrow(x,r,c,t,v,Q):
    X=x+r;C=c+t
    den=B*L-X*v
    hm=283*L//100
    if den>0:hm=min(hm,up((X*L+B*v)*L,den))
    q=hm+up(L*C,B)
    qa=max(q,up(-(x+c)*L,B))
    Y=x*B*L//(B*B-c*x)
    h=L+up(q*Y,L)
    require(Y>0 and h>0,'heights')
    lower=Y*integral(L,h)//L+L**5//(3*Q*h**3)
    return q,qa,Y,lower

def wlower(q,qa,x,r,c,t,y,J,K,Q):
    X=x+r;C=c+t
    p=max(K, ((x+c)*B*B+y*(B*B-max(C*x,C*X)))*L//B**3)
    a=max(0,up(-(x+c)*L**2,B*K))
    b=max(0,up(q*L,p))
    def which(v,f):
        if f>=L:return 0
        return icbrt((L-f)**3*L**2*(Q+v)//(3*J*Q*v))
    return min(which(Q,up(qa*L,Q)),which(K,a),which(p,b))

def delta(Y,q,V,E0,e,pre,old,h):
    # Drop min(e, pre+Vy, E0*(1-y/Y)).
    e=min(e,(V*Y+L*pre)*E0//(V*Y+L*E0))
    a=L*(e-pre)//V
    A=up(L*(e-pre),V)
    b=Y*(E0-e)//E0
    R=up(Y*(E0-e),E0)
    lo=L-e+up(q*(A if q>=0 else a),L)
    hi=L-e+up(q*(R if q>=0 else b),L)
    if min(lo,hi)<=0:return 0
    return (a*integral(L-pre,lo)+max(b-A,0)*integral(lo,hi)+
            (Y-R)*integral(hi,h)-old)//L

def prices(q,Y,E0,V,W,j,mu,other=None,n=6):
    # d -> normalized norm loss at the knots.
    if min(Y,E0,V,W,j)<=0:return (0,0)
    h=up(Y*q,L)+L
    h0=Y*q//L+L
    if h0<=0:return (0,0)
    old=Y*upper_int(L,h0)
    U=E0 if other is not None else V*Y*E0//(V*Y+L*E0)
    U=min(U,75*L//100)
    D=G=P=0
    a=L
    for i in range(1,n+1):
        e=U*i*i//(n*n)
        v=0 if other is None else min(e,other[0],other[1]*e//W)
        de=delta(Y,q,V,E0,e,v,old,h)
        z=max(D,de*j//(3*j+2*de)) if de>0 else D
        if other is None:
            b=L+up(L*e,2*W)
            # tangent at z=1/2 for z/(1+(1-z)t)^3
            x=(z-D)*(a+b)
            y=(a*a+a*b+b*b)
            den=12*a**3*b**3
            f=3*x*L**3*a*b
            t=(50-mu)*(4*f-6*(z-D)*y*L**4)
            G+=(50*f-t)//(50*den)
            P+=(50*f+t)//(50*den)
        else:
            b=L+up((100-mu)*L*e,100*W)
            G+=(z-D)*(a+b)*L**3//(2*a*a*b*b)
        a,D=b,z
    if other is None:return G+mu*D//800,P+(100-mu)*D//800
    return (mu*(G+D//8)//100,0)


class Arm(Side):
    def __init__(self,box,m,c,t,left):
        super().__init__(box,m,c,t,left)
        self.K=isqrt(L*L+(min(abs(c),abs(c+t))*L//B)**2) if c*(c+t)>=0 else L
        self.Q=3+3*isqrt(L*L+up(max(abs(c),abs(c+t))*L,B)**2)
        for x in range(B//128,A0,E):
            val=box(m,x,-1,c,E,t)
            if val>=0:
                require((x+E)*(c+t)<B**2,'small terminal')
                self.curves.append((x,val))
        self.rad={}
    def bound(self,low):
        self.low=low
        bot=3*B;top=0;j=10*L;mx=0;ab=0
        for x,A in self.curves:
            if A<low:continue
            v=slack(x,x+E,self.c+self.t,A-low)
            require(v is not None,'pre slack')
            q,qa,Y,j0=localrow(x,E,self.c,self.t,v,self.Q)
            bot=min(bot,x)
            top=max(top,x+E)
            j=min(j,j0)
            ab=max(ab,qa)
            mx=max(mx,A)
        if not top:return None
        if bot not in self.rad:self.rad[bot]=min(radial(bot,self.c),jupper(bot,self.c))
        self.facts=(bot,top,j,mx,ab,self.rad[bot])
        return self.facts
    def start(self,partner,j,mu,J,n):
        self.J=J; self.mu=mu; self.n=n
        self.minh=partner[0]; self.j=j
        self.heaps=[[],[]]
        self.active={}
        self.queue(0,0,4*B)
    def queue(self,x,y,r):
        X=x+r
        bot,top,*_=self.facts
        if x>=top or X<=bot or (B*B+x*x)*(B*B+y*y)>9*B**4:return
        c,t=self.c,self.t
        C=c+t
        if r>B//16 or X*C>=B*B or not x:
            self.divide(x,y,r)
            return
        key=x,y,r
        if key not in self.cache:
            self.cache[key]=self.box(self.m,x,y,c,r,t)
        val=self.cache[key]
        if val<self.low:return
        v=slack(x,X,C,val-self.low)
        data=(0,0,0,0,0,0)
        if v is not None and y*L>B*v:
            q,qa,Y,j0=localrow(x,r,c,t,v,self.Q)
            W=wlower(q,qa,x,r,c,t,y,self.J,self.K,self.Q)
            E0=x*(y*L-B*v)//(B*B)
            V=(x+self.minh)*L//B
            data=(q,Y,E0,V,W,max(j0,self.facts[2]))
        self.active[key]=[data,None,None]
        for p in self.heaps:heappush(p,(0,-r,x,y,False))
    def least(self,idx):
        p=self.heaps[idx]
        while p:
            z,R,x,y,done=p[0]
            key=x,y,-R
            if key not in self.active:heappop(p);continue
            a=self.active[key]
            if done:return z,-R,x,y
            heappop(p)
            if a[1] is None:
                a[1]=prices(*a[0][:5],self.j,self.mu,n=self.n)
                self.cnt['opp']+=1
            heappush(p,(a[1][idx],R,x,y,True))
        return 2*L,0,0,0
    def expand(self,entry):
        z,r,x,y=entry
        del self.active[x,y,r]
        self.cnt['split']+=1
        self.divide(x,y,r)
    def minimum(self):
        return tuple(min((k[0][i] for k in self.active.values()),default=0) for i in (2,4))
    def common_start(self,other):
        self.partner=other
        self.heaps=self.heaps[:2]+[[(0,-r,x,y,False) for (x,y,r) in self.active]]
        from heapq import heapify
        heapify(self.heaps[2])
    def common(self):
        p=self.heaps[2]
        while p:
            z,R,x,y,done=p[0]
            key=x,y,-R
            if key not in self.active:heappop(p);continue
            a=self.active[key]
            if done:return z,-R,x,y
            heappop(p)
            z=prices(*a[0],self.mu,self.partner,self.n)[0]
            self.cnt['same']+=1
            heappush(p,(z,R,x,y,True))
        return 2*L,0,0,0


def arms(box,m,g,t):
    return Arm(box,m,g,t,True),Arm(box,14-m,-g-t,t,False)
def start(pair,lo,hi,n=6,details=False):
    A,D=pair
    a=A.bound(lo);d=D.bound(lo)
    if not a or not d:return True
    hi=min(hi,a[3],d[3]);j=a[2]+d[2];J=a[5]+d[5]
    if J<j:return True
    b=budget(J,hi)
    if 187**3*(j+2*hi)>8*100**3*j:return False
    mu=45
    for X,M in ((190,46),(192,47)):
        if X**3*(j+2*hi)<=8*100**3*j:mu=M
    if details:print('twins',[(round(l/B,3),round(r/B,3),round(z/L,4),round(u/L,5),round(w/L,4)) for l,r,z,u,v,w,*_ in (a,d)],'target',round(b/L,6),mu)
    A.start(d,j,mu,J,n);D.start(a,j,mu,J,n)
    return b
def opposite(pair,b,stop=E,details=False):
    A,D=pair
    for i in range(2):
        while True:
            l=A.least(i);h=D.least(1-i)
            ok=l[0]+h[0]>b
            if ok or max(l[1],h[1])<=stop:
                if details:print('opp',i,ok,[(round(q/L,6),round(r/B,5),round(x/B,4),round(y/B,4)) for q,r,x,y in (l,h)],len(A.active),len(D.active))
                if not ok:return False
                break
            if l[1]>=h[1]:A.expand(l)
            else:D.expand(h)
    return True

def together(pair,b,stop,details=False):
    A,D=pair
    if not A.active or not D.active:return True
    A.common_start(D.minimum())
    D.common_start(A.minimum())
    while True:
        l=A.common();h=D.common()
        ok=l[0]+h[0]>b
        if ok or max(l[1],h[1])<=stop:
            if details:print('same',ok,[(round(q/L,6),round(r/B,5),round(x/B,4),round(y/B,4)) for q,r,x,y in (l,h)],[(a.cnt['same'],len(a.active)) for a in pair])
            return ok
        if l[1]>=h[1]:A.expand(l)
        else:D.expand(h)

def both(pair,lo,hi,stop,n=6,details=False):
    b=start(pair,lo,hi,n,details)
    if type(b) is bool:return b
    return opposite(pair,b,stop,details) and together(pair,b,stop,details)


def verify_cells(H,m,left,right,nums,step=4,n=6,verbose=False):
    start_time=perf_counter()
    bt=transfer(H)
    bands=[(L*i//1000,L*j//1000) for i,j in zip(nums,nums[1:])]
    bands.append((L*nums[-1]//1000,20*L))
    cells=[(i*E,min(step,right-i)*E,bands) for i in range(left,right,step)]
    area=0;hist=Counter();tot=Counter()
    while cells:
        g,t,parts=cells.pop()
        pair=arms(bt,m,g,t)
        M=max(abs(g),abs(g+t))
        upper=up(min(upper_H(H[m],B,g+t),upper_H(H[14-m],B,-g))*(B*B+M*M),B*B)
        require(upper<20*L,'initial bound')
        pending=[];todo=list(parts)
        while todo:
            lo,hi=todo.pop()
            stop=max(E//2,t*3//4)
            if lo>upper or both(pair,lo,min(hi,upper),stop,n):
                area+=t*(hi-lo);hist[t]+=1
            elif t>2*E:
                pending.append((lo,hi))
            elif hi-lo>15*L//10000:
                mid=(hi+lo)//2
                todo.extend(((lo,mid),(mid,hi)))
            elif t>E//2:
                pending.append((lo,hi))
            elif hi-lo>L//3000:
                mid=(hi+lo)//2
                todo.extend(((lo,mid),(mid,hi)))
            elif not both(pair,lo,min(hi,upper),E//8,10,True):
                raise ArithmeticError(('open',g,t,lo,hi))
            else:
                area+=t*(hi-lo);hist[t]+=1
        if pending:
            require(t%2==0,'cot step')
            cells.extend(((g,t//2,pending),(g+t//2,t//2,pending)))
        for a in pair:tot.update(a.cnt)
        if verbose:print('cell',g,t,len(parts),len(pending),tot,round(perf_counter()-start_time,2),flush=True)
    require(area==(right-left)*E*20*L,'domain')
    print('%d+%d verified'%(m-1,13-m),'cot step histogram',sorted(hist.items()),'tests',tot,'seconds',round(perf_counter()-start_time,2),flush=True)
    return hist

def initial4(H):
    cutoff(H,5,224,1000,221,1000)
    cutoff(H,9,-349,1000,-352,1000)
    cutoff(H,4,401,1000,398,1000)
    cutoff(H,8,-205,1000,-208,1000)
    require((361*128+1024)*1000<398*(1024*128-361),'short minimum')
    require((-226*128+1024)*1000<-208*(1024*128+226),'long minimum')
    require(226*1000<=221*1024 and 352*1024<=361*1000,'cot range')

def run4(verbose=False):
    H=angular(P,9,True)
    initial4(H)
    return verify_cells(H,5,226,361,[0,14,24,32,38,42,45,48,50,52,54,56,58,60],4,6,verbose)
if __name__=='__main__':run4()
