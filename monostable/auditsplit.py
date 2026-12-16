"""Check numerical components of the split proof by exact rational methods."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from random import Random
from split19 import transfer,group_gain,angular,upper_H,P,L,B,Q0,Q,E,width,rowfacts,slack,jupper,pre,stats,setup
from audit19 import demand,positive,I
from auditarm import exact_piece,cross

def corner(H,f,m,x,y,z):
    b,k,c=F(x,B),F(y,B),F(z,B)
    def project(v,d):
        a,b=v
        return (a-d*b)/(1+d*d),(b+d*a)/(1+d*d)
    p=F(1),F(0)
    q=project(p,b);r=project(q,k)
    def tr(s,t):
        a=s[0]-c*s[1];d=t[0]-c*t[1]
        return cross(s,t)*(8*positive(-a,-d)-positive(a,d))/(3*(1+c*c))
    t=r[0]-c*r[1];w=r[1]+c*r[0];D=t.denominator*w.denominator
    v=upper_H(H[m-2],int(t*D),int(w*D))*(r[0]**2+r[1]**2)**2+L*(tr(p,q)+tr(q,r))
    demand(v<=f(m,x,y,z)<=v+5)

def individual(q,Y,E0,V,W,j,w):
    z=group_gain(q,Y,E0,V,W,j,weight=w)
    if not W or not z:return 0
    u=F(min(V*Y*E0//(V*Y+L*E0),75*L//100),L)
    q,Y,E0,V,W,j,w=(F(t,L) for t in [q,Y,E0,V,W,j,w*L//100])
    prev=h=G=F(0)
    for i in range(1,7):
        e=F(int(L*u*i*i/36),L)
        lines=[(1-e,q),(1,q-V),(1-E0,q+E0/Y)]
        d=exact_piece(lines,Y)-exact_piece([(F(1),q)],Y)
        gain=j*d/(3*j+4*d)
        v=(1-w)*e/W
        if v>h:
            G+=(gain-prev)*((1+h)**-2-(1+v)**-2)/(2*(v-h))
        h=v;prev=gain
    demand(z<=L*w*(G+prev/8))
    return 1

def near(x,y,c,t,r,v,rand):
    q,qa,Y,j=rowfacts(x,x+r,c,t,v)
    J=rand.randrange(13*L//10,19*L//10)
    W=width(q,qa,x,x+r,c,t,y,J)
    E0=x*(y*L-B*v)//B**2
    V=(x+B//2)*L//B
    j0=rand.randrange(L//2,9*L//10)
    n=individual(q,Y,E0,V,W,j0,rand.choice([45,46,47]))
    for i,h in ((x,c),(x+r,c+t),(x,c+t),(x+r,c)):
        b,k,g,d=F(i,B),F(y,B),F(h,B),F(v,L)
        p=(b+d)/(1-b*d)+g
        u=b/(1-b*g)
        v1=(b+g+k*(1-b*g))/(1-b*d)
        demand(p<=F(q,L) and u>=F(Y,L) and abs(p)<=F(qa,L))
        demand(F(j,L)<=u*I(F(1),1+p*u)+1/(3*F(Q,L)*(1+p*u)**3))
        lo=max(v1,F(Q0,L)) if p>=0 else F(Q0,L)
        for R in (lo,F(Q,L)):
            if R>F(Q,L):continue
            demand(F(W,L)**3<=(1/R+F(L,Q))*(1-abs(p)/R)**3/(3*F(J,L)))
        m=F(x+c,B)
        J1=F(1,3*m) if m>=1 else (F(4,3) if not m else (1-(1-m)**4)/(3*m))
        demand(F(jupper(x,c),L)>=J1)
    return n

def audit():
    H=angular(P,10,True);box=transfer(H)
    rand=Random(14681);n=0
    for i in range(320):
        x=rand.randrange(3*B//8,5*B//4)
        y=rand.randrange(B//5,3*B//4)
        c=rand.randrange(407*E,526*E)*(-1 if i%2 else 1)
        k=10 if c<0 else 4
        t=E;r=E*rand.randrange(1,8);v=rand.randrange(L//12)
        corner(H,box.corner,k,x,y,c)
        corner(H,box.corner,k+1,rand.randrange(3*B),0,c)
        n+=near(x,y,c,t,r,v,rand)
    demand(n>=280)
    print('rational signed corners, gain profiles, slope endpoint checks',640,n,320*4)

def exact_pairs():
    # Construct the four actual lines. Neither chain is assumed symmetric.
    # Only a comparison of local integral increments is needed.
    for x,m in ((187,45),(190,46),(192,47)):
        X=F(x,100)
        d=(1+3*X/2)*(2-X)/(1+X)
        demand((1-d)/(2-d)>=F(m,100))
    R=Random(9137)
    n=miss=0
    for _ in range(160):
        g=F(R.randrange(407,528),1024)
        def rows(c):
            b=F(R.randrange(18,68),64)
            k=F(R.randrange(10,46),64)
            v=F(R.randrange(0,7),128)
            q=(b+v)/(1-b*v)+c
            E=b*(k-v)/(1-b*v)
            Y=b/(1-b*c)
            return q,E,Y
        a,d=rows(g),rows(-g)
        def side(x,y,e,f):
            q,E,Y=x
            p,K,Z=y
            one=(1-e,q)
            other=(1-f,-p)
            near=(1-E,q+E/Y)
            opposite=(1-K,-p-K/Z)
            baseline=Y*I(F(1),1+q*Y)
            direct=exact_piece([one,other,near,opposite],Y)
            short=exact_piece([one,(F(1),-p),near],Y)
            unsafe=exact_piece([one,other,near],Y)
            demand(baseline<=short<=direct<=unsafe)
            if not f:demand(direct==short)
            return direct-baseline,short-baseline,direct<unsafe
        for i in (1,2,3):
            e=F(i,4)*a[1]; f=F(4-i,4)*d[1]
            for u,v in ((e,f),(e,F(0)),(F(0),f),(F(1,2),F(1,2))):
                x,y,w=side(a,d,u,v)
                z,t,h=side(d,a,v,u)
                demand(x+z>=y+t)
                miss+=int(w or h)
                n+=1
    demand(miss>0)
    print('four-line comparisons, opposite penultimate row active',n,miss)


if __name__=='__main__':
    exact_pairs()
    audit()
