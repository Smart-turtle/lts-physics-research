"""Check an integer trial on the 27-point quotient independently of the search program."""
from pathlib import Path
import math,itertools
import numpy as np
from fractions import Fraction
def loc(x,y):return x%3*9+(x+2*y)%9
sites=[(i//9,(5*(i%9-i//9))%9) for i in range(27)]
assert [loc(*a) for a in sites]==list(range(27))
def dist(x,y):return max(abs(x),abs(y),abs(x+y))
def check():
    if not __debug__:raise RuntimeError("enable assertions")
    assert min(dist(x,y) for x in range(-6,7) for y in range(-6,7)
        if loc(x,y)==0 and (x or y))==6
    edges=[(i,loc(x+a,y+b)) for i,(x,y) in enumerate(sites) for a,b in [(0,1),(1,0),(-1,1)]]
    assert len({frozenset(e) for e in edges})==81
    z=np.load(Path(__file__).with_name('b100000.npz'),allow_pickle=False)
    r=z['r'];v=z['v']
    assert r.ndim==1 and r.shape==v.shape and r.dtype==v.dtype==np.int32
    assert np.min(r)>=0 and np.max(r)<(1<<27) and np.all(np.bitwise_count(r)==13)
    assert v.min()>=-100000 and v.max()<=100000
    # Use generators for permutations. Coefficients are read back from the full basis.
    gen=[tuple(loc(*f(x,y)) for x,y in sites) for f in (
         lambda x,y:(x+1,y+1),lambda x,y:(x+3,y),lambda x,y:(-y,x+y),lambda x,y:(y,x))]
    G={tuple(range(27))}
    todo=list(G)
    while todo:
        p=todo.pop()
        for f in gen:
            g=tuple(p[f[j]] for j in range(27))
            if g not in G:
                assert sorted(g)==list(range(27))
                todo.append(g)
                G.add(g)
    assert len(G)==108
    # Expand the trial vector. No orbit counts, signs or spectral data are taken as input.
    def moved(p):
        out=np.zeros_like(r)
        for i,t in enumerate(p):
            out|=((r>>i)&1)<<t
        return out
    a=np.zeros(1<<27,np.int32)
    for p in sorted(G):
        q=moved(p)
        a[q]=v
    for p in sorted(G):
        assert np.array_equal(a[moved(p)],v)
    # The preceding check proves invariance. Values vanish outside those orbits.
    bonds=set(map(frozenset,edges))
    orbits=[]
    while bonds:
        i,j=sorted(next(iter(bonds)))
        X={frozenset((p[i],p[j])) for p in G}
        assert X<=bonds
        orbits.append((i,j,len(X)))
        bonds-=X
    assert sum(k for i,j,k in orbits)==81
    # Generate all configurations of magnetization -1/2 afresh in disjoint slices.
    L=np.arange(1<<14,dtype=np.int32)
    T=np.arange(1<<13,dtype=np.int32)
    norm=N=0
    costs=[0]*len(orbits)
    assert math.comb(27,13)*(2*100000)**2<2**63
    for k in range(14):
        low=L[np.bitwise_count(L)==k]
        top=T[np.bitwise_count(T)==13-k]
        for l in range(0,len(top),400):
            x=((top[l:l+400,None]<<14)|low[None,:]).ravel()
            N+=len(x)
            amps=a[x].astype(np.int64)
            norm+=int(amps@amps)
            for h,(i,j,m) in enumerate(orbits):
                y=x[(x&((1<<i)|(1<<j)))==(1<<i)]
                y2=y^((1<<i)|(1<<j))
                d=a[y].astype(np.int64)-a[y2]
                costs[h]+=m*int(d@d)
    assert N==math.comb(27,13) and norm>0
    # For each unlike pair of configurations, <I-Swap> contributes (v1-v2)^2.
    energy=Fraction(81*norm-2*sum(costs),4*27*norm)
    assert energy==Fraction(-161418036384925,288132668711172)
    assert energy<Fraction(-5602212,10**7)
    print('states, norm, bond orbits',N,norm,orbits)
    print('sum costs',sum(costs),'energy',energy,float(energy))
    return energy
if __name__=='__main__':check()
