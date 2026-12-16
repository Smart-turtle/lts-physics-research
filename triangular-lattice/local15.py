"""Check the seven-spin marginal, stationarity and the local ground-state quadratic form.
Uses exact integers. The functions for the energy form evaluate XY-YX without
the commutator or group matrices used to generate the candidate.
"""
import check15 as c
from itertools import combinations,product
from functools import cache
from collections import Counter

def match(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for p in match(t[1:j]+t[j+1:]):yield ((t[0],t[j]),)+p
def marginal():
    sites=c.ball(1)
    assert len(sites)==7
    ops=[]
    for k in (0,2,4,6):
        for s in combinations(range(7),k):
            for e in match(s):
                z=c.get([(sites[i],sites[j]) for i,j in e])
                ops.append((z,e))
    assert len(ops)==232
    # 2^7 D times the density matrix. Apply (2 SWAP - I) to each basis mask.
    sizes=[]
    for k in range(8):
        masks=[i for i in range(128) if i.bit_count()==k]
        sizes.append(len(masks))
        A=[]
        for x in masks:
            row=Counter()
            for z,op in ops:
                items=[(x,z)]
                for i,j in op:
                    L=[]
                    for y,m in items:
                        t=((y>>i)^(y>>j))&1
                        L.extend(((y,-m),(y^(t<<i)^(t<<j),2*m)))
                    items=L
                for y,m in items:row[y]+=m
            A.append([(row[y],0) for y in masks])
        c.pd(A)
    print('7-site marginal positive in all sectors',sizes,flush=True)

tensor={**c.tens,'I':[(1,())]}
@cache
def inc(s):
    return tuple(sorted({c.order(x,c.add(x,d)) for x in s for d in c.ball(1) if d!=c.ZERO}))
@cache
def triple(l,m,ti,e):
    # Explicitly subtract both products. Compute X* [4H, Y].
    out=Counter()
    for a,s in tensor[l]:
        for b,t in tensor[m]:
            y=list(zip(ti,t))
            for f in (1,2,3):
                p=[(u,f) for u in e]
                for sign,w in [(1,p+y),(-1,y+p)]:
                    axes=dict(enumerate(s))
                    phase=len(t)%2-len(s)%2
                    for j,h in w:
                        if j not in axes:axes[j]=h
                        elif axes[j]==h:del axes[j]
                        else:
                            g=axes[j]
                            phase+=1 if (h-g)%3==1 else -1
                            axes[j]=6-g-h
                    if len(axes)%2:continue
                    assert phase%2==0
                    coeff=a*b*sign*(1 if phase%4==0 else -1)
                    for pairs in c.contracts(tuple(sorted(axes.items()))):out[pairs]+=coeff
    return [(p,z) for p,z in out.items() if z]

def h(x,y):
    l,s=x;m,t=y
    pts=list(dict.fromkeys(s+t))
    ti=tuple(pts.index(u) for u in t)
    val=0
    for e in inc(t):
        q=list(dict.fromkeys(tuple(pts)+e))
        ij=tuple(q.index(u) for u in e)
        for pairs,z in triple(l,m,ti,ij):
            val+=z*c.get([(q[a],q[b]) for a,b in pairs])
    return val
def steady():
    count=0
    for a,b in combinations([x for x in c.ball(3) if x!=c.ZERO],2):
        if c.dist(c.sub(a,b))>3:continue
        t=(c.ZERO,a,b)
        assert h(('I',()),('w',t))==0,t
        count+=1
    print('stationarity verified on',count,'anchored triples within diameter 3',flush=True)
def positive():
    allsites=c.ball(1)
    for k,ws in enumerate(c.shapes()):
        words=[]
        for l,t in ws:
            for v in allsites:
                s=tuple(c.add(u,v) for u in t)
                if all(u in allsites for u in s):words.append((l,s))
        assert len(set(words))==len(words)==[27,46,33,6][k]
        assert all(h(('I',()),w)==0 for w in words)
        A=[[(h(x,y),0) for y in words] for x in words]
        c.pd(A)
        print('ground-state form positive on spin rank',k,'multiplicity',len(words),flush=True)
def test():
    c.D,c.B,c.table=c.read()
    marginal()
    steady()
    positive()
    print('PASS seven-site and stationarity checks')
if __name__=='__main__':test()
