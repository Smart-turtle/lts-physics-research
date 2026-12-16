"""Sharper constraints at the two rays z=0."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from twin19 import *


def allowed(m,g,t,H0,j):
    require(j>0 and H0>0,"positive integral")
    # Q^4 <= H0 * (1+c^2)^3/(U+j_arm).
    return isqrt(isqrt(H0*(B*B+max(g*g,(g+t)**2))**3*L**4//((B**6)*j)))+1

def stronger(q,qa,x,r,c,t,y,J,K,Q,S,m,limits):
    X=x+r;C=c+t
    p=max(K, ((x+c)*B*B+y*(B*B-max(C*x,C*X)))*L//B**3)
    # s >= 0 gives a better bound on R.
    h=B*B-X*(y+r)-max(C*x,C*X)-max(C*y,C*(y+r))
    if h>=0:
        n=(B*B+x*x)*(B*B+y*y)
        w=isqrt(K*K*n//B**4)
        p=max(p,w)
        # h is a lower bound on sin(s) times the denominator.
        den=(B*B+X*X)*(B*B+(y+r)**2)*(B*B+max(c*c,C*C))
        sn=min(L,L*h*h*B*B//den)
        # 1-cos(s) >= 1-sqrt(1-sn).  Negative cosine is harmless.
        z=max(0,L-1-isqrt((L-sn)*L))
        n=1
        Q=min(Q,limits[m-2])
        while n<m-2:
            k=m-1-n
            d=z//k
            p=max(p,w+w*d*(2*L+d)//(2*L**2))
            if p<=limits[n]:break
            n+=1
        if n==m-2:
            p=max(p,isqrt(w*w*L//max(1,L-sn)))
        if p>Q:
            # Inconsistent bounds for the same extreme slope.
            return -1
    a=max(0,up(-(x+c)*L,B))
    b=max(0,q)
    def which(v,u,f):
        if f>=v:return 0
        return icbrt((v-f)**3*L**5*(u+v)//(3*J*u*v**4))
    # For q<0 use the opposite extreme with the current side as partner.
    if x+c<0:
        l=min(which(K,Q,a),which(S,Q,a))
        if q<=0:return l
    else:l=2*L
    return min(l,which(p,S,b),which(Q,S,b))

def active(x,y,r,c,t,v,J,K,Q,S,m,other,limits):
    q,qa,Y,j0=localrow(x,r,c,t,v,Q)
    W=stronger(q,qa,x,r,c,t,y,J,K,Q,S,m,limits)
    E0=x*(y*L-B*v)//(B*B)
    V=(x+other)*L//B
    return q,Y,E0,V,W,j0

def slack(x,X,c,margin,low):
    d=B*B+X*X
    # 1-b*c bounded below on the cell.  c is an upper bound.
    h=(B*B-max(c*X,c*x))*L//d
    if h<0:return None
    cost=x*x*(3*L**2+2*h*L+h*h)//(3*d*L)
    cost+=4*x*low//B
    if not cost:return None
    return up(L*margin,cost)


class Curve(Arm):
    def __init__(self,box,m,c,t,left,H):
        super().__init__(box,m,c,t,left)
        self.ht=[0]+[upper_H(H[i],0,1) for i in range(1,m)]
        self.h0=self.ht[-1]
        self.Qbase=self.Q
        for x in range(B//512,B//128,E):
            val=box(m,x,-1,c,E,t)
            if val>=0:
                require((x+E)*(c+t)<B**2,'short close')
                self.curves.append((x,val))
    def prebound(self,low):
        self.low=low
        bot=3*B;top=0;j=10*L;mx=0;ab=0
        for x,A in self.curves:
            if A<low:continue
            v=slack(x,x+E,self.c+self.t,A-low,low)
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
    def bound(self,low):
        self.Q=self.Qbase
        res=self.prebound(low)
        if res is None:return None
        self.Q=min(self.Q,allowed(self.m,self.c,self.t,self.h0,res[2]+low))
        res=self.prebound(low)
        if self.Q<self.K:return None
        self.limits=[0]+[allowed(self.m,self.c,self.t,h,res[2]+low) for h in self.ht[1:]]
        self.facts=(*res,self.Q)
        return self.facts
    def start(self,partner,j,mu,J,n):
        self.S=partner[-1];self.otherj=partner[2]
        super().start(partner,j,mu,J,n)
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
                a[1]=prices(*a[0][:5],max(self.j,self.otherj+a[0][5]),self.mu,n=self.n)
                self.cnt['opp']+=1
            heappush(p,(a[1][idx],R,x,y,True))
        return 2*L,0,0,0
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
        v=slack(x,X,C,val-self.low,self.low)
        data=(0,0,0,0,0,0)
        if v is not None and y*L>B*v:
            if x not in self.rad:self.rad[x]=min(radial(x,c),jupper(x,c))
            J=self.J-self.facts[5]+min(self.rad[x],self.facts[5])
            q,Y,E0,V,W,j0=active(x,y,r,c,t,v,J,self.K,self.Q,self.S,self.m,self.minh,self.limits)
            if W<0 or j0+self.otherj>J:return
            data=(q,Y,E0,V,W,max(j0,self.facts[2]))
        self.active[key]=[data,None,None]
        for p in self.heaps:heappush(p,(0,-r,x,y,False))

def setup5(H,G,m=6):
    b=transfer(H)
    d=transfer(G) if H is not G else b
    def at(g,t):
        return Curve(b,m,g,t,True,H),Curve(d,14-m,-g-t,t,False,G)
    return at
