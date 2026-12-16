"""Build the small triangular quotient. Search uses SciPy only, audit is separate."""
from pathlib import Path
import numpy as np
from time import perf_counter
import itertools,math
from fractions import Fraction as F
n=27
steps=[(1,0),(0,1),(1,-1)]
def ind(x,y):
    return (x%3)*9+(x+2*y)%9
coords=sorted(itertools.product(range(3),range(9)),key=lambda x:ind(*x))
def rot(x,y):return (-y,x+y)
def ref(x,y):return (x+y,-y)
def group():
    g=[]
    for u,v in coords:
        if (u-v)%3:continue
        R=coords.copy()
        for _ in range(6):
            for L in [R,[ref(*q) for q in R]]:
                g.append([ind(x+u,y+v) for x,y in L])
            R=[rot(*q) for q in R]
    bonds=[(ind(x,y),ind(x+u,y+v)) for x,y in coords for u,v in steps]
    B={frozenset(e) for e in bonds}
    assert len(B)==81
    for p in g:
        assert sorted(p)==list(range(27))
        assert {frozenset((p[i],p[j])) for i,j in bonds}==B
    assert len(g)==len(set(map(tuple,g)))==108
    return np.array(g,dtype=np.int32),bonds

def build(g):
    w=np.arange(1<<9,dtype=np.int32)
    a=(w[:,None]>>np.arange(9,dtype=np.int32))&1
    return (a@(1<<g.reshape(-1,3,9)).transpose(2,0,1).reshape(9,-1)).T.copy().reshape(-1,3,len(w))

def parts():
    L=np.arange(1<<13,dtype=np.int32)
    R=np.arange(1<<14,dtype=np.int32)
    for i in range(14):
        v=L[np.bitwise_count(L)==i]
        w=R[np.bitwise_count(R)==13-i]
        for j in range(0,len(w),300):
            yield (v[None,:]+(w[j:j+300,None]<<13)).ravel()

def mul(p,x):return p[0][x&511]|p[1][(x>>9)&511]|p[2][x>>18]
def representatives(T):
    order=np.random.default_rng(351).permutation(len(T))
    o=[]
    # Compare only surviving canonical prefixes; final fill checks full coverage.
    for x in parts():
        for t in order:
            x=x[x<=mul(T[t],x)]
        o.append(x)
    return np.sort(np.concatenate(o))
def lookup(T,R):
    idx=np.zeros(1<<n,dtype=np.int32)
    code=np.arange(len(R),dtype=np.int32)+1
    for p in T:
        z=mul(p,R)
        idx[z]=code
    w=np.zeros(len(R)+1,dtype=np.int64)
    for x in parts():
        w+=np.bincount(idx[x],minlength=len(w))
    assert w[0]==0 and w.sum()==math.comb(n,n//2)
    assert np.all(len(T)%w[1:]==0)
    return idx,w[1:]

def perm(r,i,j):
    t=(r>>i ^ r>>j)&1
    return r^(t<<i)^(t<<j)
def search():
    from scipy.sparse import csr_matrix,diags
    from scipy.sparse.linalg import eigsh
    t=perf_counter()
    g,B=group()
    T=build(g)
    r=representatives(T)
    print('reps',len(r),perf_counter()-t,flush=True)
    idx,w=lookup(T,r)
    print('counts',np.unique(w,return_counts=True),perf_counter()-t,flush=True)
    s=len(r)
    A=np.empty((s,len(B)+1),np.int32)
    for k,(i,j) in enumerate(B):
        A[:,k]=idx[perm(r,i,j)]-1
    assert np.min(A[:,:-1])>=0
    del idx
    A[:,-1]=np.arange(s)
    data=np.full_like(A,2)
    data[:,-1]=-len(B)
    H=csr_matrix((data.ravel(),A.ravel(),np.arange(0,(s+1)*A.shape[1],A.shape[1],dtype=np.int32)),shape=(s,s))
    H.sum_duplicates()
    H.eliminate_zeros()
    W=diags(w)
    K=W@H
    assert (K-K.T).nnz==0
    del K,W,A,data
    V=diags(np.sqrt(w))@H@diags(1./np.sqrt(w))
    print('nnz',H.nnz,perf_counter()-t,flush=True)
    lam,x=eigsh(V,k=1,which='SA',v0=np.random.default_rng(19).normal(size=s),tol=1.e-7)
    print('e/spin',lam[0]/(4*n),perf_counter()-t,flush=True)
    z=x[:,0]/np.sqrt(w)
    for scale in [1000,10000,100000,1000000]:
        b=np.rint(z*scale/np.max(abs(z))).astype(np.int64)
        norm=int((w*b)@b)
        assert 3*len(B)*scale**2*math.comb(n,13)<2**63 or 3*len(B)*norm<2**63
        num=int((w*b)@(H@b))
        q=F(num,4*n*norm)
        print(scale,num,norm,q,float(q),flush=True)
        np.savez_compressed(f'b{scale}.npz',r=r,v=b.astype(np.int32))
if __name__=='__main__':search()
