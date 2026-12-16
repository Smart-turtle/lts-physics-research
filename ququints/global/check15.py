"""Check the saved rational certificates directly against Weyl's definition. Numpy only."""
import itertools as it,math,sys
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from check14 import representatives,add,neg
D=10**8
T=7841000

def weyl(S):
    # Character orthogonality after expanding the fourth power.
    P=Counter();n=len(S);pos={a:i for i,a in enumerate(S)}
    for u in range(25):
        shift={a:add(a,u) for a in S if add(a,u) in pos}
        bysum=defaultdict(list)
        for a,b in it.product(shift,repeat=2):bysum[add(a,b)].append((a,b))
        for group in bysum.values():
            for (a,b),(c,d) in it.product(group,repeat=2):
                A=tuple(sorted((pos[a],pos[b],pos[shift[c]],pos[shift[d]])))
                B=tuple(sorted((pos[c],pos[d],pos[shift[a]],pos[shift[b]])))
                P[min(A,B),max(A,B)]+=1
    return P

def partitions(S,t):
    # Each pair (a,b) denotes the monomial z^a * conj(z^b).
    n=len(S);key=[]
    for p in S:
        x,y=divmod(p,5);key.append((x,y,x*x,y*y,x*y))
    parts=defaultdict(list)
    def chunks(t):
        for a in it.combinations_with_replacement(range(n),t):
            yield a,tuple(sum(key[i][j] for i in a) for j in range(5))
    B=list(chunks(4-t))
    for a,ma in chunks(t):
        for b,mb in B:
            code=sum(((x-y)%5)*k for x,y,k in zip(ma,mb,(1,5,25,125,625)))
            if t==2 and code>sum(((y-x)%5)*k for x,y,k in zip(ma,mb,(1,5,25,125,625))):continue
            parts[code].append((a,b))
    for c in sorted(parts):
        if len(parts[c])>1:yield parts[c]

def pair(x,y):
    a,b=x;c,d=y
    u=tuple(sorted(a+d));v=tuple(sorted(c+b))
    return (u,v) if u<=v else (v,u)

def blocks(S,ts,filtering,P):
    B=[]
    for t in ts:
        for G in partitions(S,t):
            if filtering and len(G)<len(S)*(len(S)+1)//2:
                if not any(u!=v and (u,v) in P for u,v in (pair(x,y) for x,y in it.combinations(G,2))):continue
            B.append(G)
    return sorted(B,key=len)

def pd(H):
    # The floating-point factor is only a proposal. Acceptance uses integers.
    r=H.shape[-1];s=1<<15
    assert H.dtype==np.int64 and np.max(np.abs(H))<2**31
    for gap in (1250,250,20):
        try:L=np.linalg.cholesky(H-gap*np.eye(r))
        except np.linalg.LinAlgError:continue
        F=np.rint(L*s)
        assert np.isfinite(F).all() and np.max(np.abs(F))<2**31
        A=F.astype(np.int64)
        # Cauchy bounds every partial dot product by the largest row square sum.
        assert r<=512 and np.max(np.sum((np.abs(A)//128+1)**2,axis=2))<2**48
        R=H*s**2-A@A.transpose(0,2,1)
        assert np.max(np.abs(R))<2**51
        if np.all(2*R.diagonal(axis1=1,axis2=2)>np.abs(R).sum(2)):return
    raise ValueError('uncertified matrix')

def check(S,C,extra=None):
    assert C.ndim==1 and C.dtype==np.int32 and 1<=C[0]<=4
    n=len(S);P=weyl(S);B=blocks(S,[2] if C[0]<=2 else [2,3,4],int(C[0])%2,P)
    R=Counter({k:D*v for k,v in P.items()})
    for a in it.combinations_with_replacement(range(n),4):
        R[a,a]-=T*(24//math.prod(math.factorial(t) for t in Counter(a).values()))
    j=1
    for r,groups in it.groupby(B,key=len):
        groups=list(groups);m=r*(r+1)//2;h=len(groups)
        U=C[j:j+m*h].reshape(h,m);j+=m*h
        i1,i2=np.triu_indices(r)
        H=np.empty((h,r,r),dtype=np.int64);H[:,i1,i2]=U;H[:,i2,i1]=U
        pd(H)
        for G,row in zip(groups,U):
            for v,(x,y) in zip(row,it.combinations_with_replacement(G,2)):
                R[pair(x,y)]-=int(v)*(1 if x==y else 2)
    assert j==len(C)
    if extra is not None:extra(R)
    assert all(v==0 or (x==y and v>0) for (x,y),v in R.items())
    return len(B)
