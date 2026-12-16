"""Four-site path. Direct coefficient extraction, no derivative recursion."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
import press
def independent():
    ans=[]
    for cx,cy in product((False,True),repeat=2):
        z=defaultdict(Q)
        for a,b,c in product((0,1),repeat=3):
            cuts=[0]+[i for i,e in enumerate([a,b,c],1) if not e]+[4]
            for bits in product((0,1),repeat=len(cuts)-1):
                exponent=[]
                mass=Q(1,8)
                for i,j,sel in zip(cuts,cuts[1:],bits):
                    exponent.extend([sel]*(j-i))
                    if sel:
                        mass*=-1 if (cx and i==0 and j>=2 or cy and i<=2 and j==4) else Q(-1,2)
                z[tuple(exponent)]+=mass
        ans.append(dict(z))
    return [ans[i] for i in [0,2,1,3]]
def direct(z,w):
    zero=(0,)*4
    assert z[zero]==1
    m={zero:Q(1)}
    res=Q(0)
    for k in range(1,sum(w)+1):
        h=defaultdict(Q)
        for x,t in m.items():
            for y,v in z.items():
                if y!=zero:
                    r=tuple(a+b for a,b in zip(x,y))
                    if all(a<=b for a,b in zip(r,w)): h[r]+=t*v
        res+=Q((-1)**(k-1),k)*h[w]
        m=h
    return res
def mixed(seq):
    a,b,c,d=seq
    return a-b-c+d
if __name__=="__main__":
    z=independent()
    totals=[sum(x.values()) for x in z]
    print('specialization',totals)
    assert totals==[Q(x,128) for x in (27,9,9,3)]
    assert totals[0]*totals[3]==totals[1]*totals[2]
    p=press.polys(4,[(0,1,1),(1,2,1),(2,3,1)],Q(1,2))
    for x,y in zip(z,p):
        assert x=={tuple((mask>>i)&1 for i in range(4)):v for mask,v in y.items()}
    d=dict(press.logratio(4,p,3))
    for w in product(range(1,4),repeat=4):
        r=mixed([direct(x,w) for x in z])
        assert r==d.get(w,0)
        if w in [(1,1,3,1),(1,2,3,1),(1,1,1,1)]:print(w,r)
    assert d[1,1,3,1]==-Q(1,4096) and d[1,2,3,1]==-Q(1,2048)
    print('81 direct coefficient tests OK')
