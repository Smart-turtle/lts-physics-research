import numpy as np,itertools as it,sys,time
from features import U,labels,plus,minus
def mon(n,d):
 return np.array(list(it.combinations_with_replacement(range(n),d)),int)
def ordinals(A,n):
 return np.sort(A,axis=-1)@(n**np.arange(3,-1,-1))
def purity(S):
 # Sum ordered multiples of z[x+j]z[x-j]conj(z[x+k]z[x-k]) * conj(same at x')
 mask=np.full(25,-1,int);mask[S]=np.arange(len(S))
 hs=np.array([j for j in range(25) if j<=minus[0,j]])
 E=np.stack([mask[plus[:,hs]],mask[minus[:,hs]]],2)
 ok=(E>=0).all(2)
 A=[];B=[];w=[]
 for j in range(13):
    for k in range(j+1):
        X=np.flatnonzero(ok[:,j]&ok[:,k])
        if not len(X):continue
        Y=np.repeat(X,len(X));Z=np.tile(X,len(X))
        a=np.c_[E[Y,j],E[Z,k]];b=np.c_[E[Y,k],E[Z,j]]
        A.append(a);B.append(b);w.extend([(1 if j==k else 2)*(2 if j!=0 else 1)*(2 if k!=0 else 1)]*len(Z))
 return np.vstack(A),np.vstack(B),np.array(w)
def grp(S,t):
    n=len(S)
    p=U[S];x,y=p.T;V=np.c_[x,y,x*x,y*y,x*y]%5
    A=mon(n,t);B=mon(n,4-t)
    k=(V[A].sum(1)[:,None,:]-V[B].sum(1)[None,:,:])%5
    k=k.reshape(-1,5)
    c=k@(5**np.arange(5))
    if t==2:o=c<=((-k)%5)@(5**np.arange(5))
    else:o=np.ones(len(c),bool)
    d=np.flatnonzero(o)[np.argsort(c[o],kind='stable')]
    blocks=np.split(d,np.flatnonzero(np.diff(c[d]))+1)
    for r in blocks:
        if len(r)>1:
            yield A[r//len(B)],B[r%len(B)]
def gen(S,ts,filtering=1):
    n=len(S);a,b,mass=purity(S)
    table=ordinals(mon(n,4),n)
    L=len(table)
    def idx(a0,b0):
        u=np.searchsorted(table,ordinals(a0,n))
        v=np.searchsorted(table,ordinals(b0,n))
        return np.minimum(u,v)*L+np.maximum(u,v)
    tar=idx(a,b);id0=idx(mon(n,4),mon(n,4))
    nt,wt=np.unique(monfull(n),return_counts=True)
    assert np.array_equal(nt,table)
    gr={}
    for t in ts:
        for x,y in grp(S,t):
            u=np.concatenate([np.broadcast_to(x[:,None,:],(len(x),len(x),t)),np.broadcast_to(y[None,:,:],(len(x),len(x),4-t))],-1)
            ix=idx(u,u.transpose(1,0,2))
            gr.setdefault(len(x),[]).append(ix)
    data={r:np.array(g) for r,g in gr.items()}
    if filtering:
        for r,ix in data.items():
            if r<n*(n+1)//2:
                hit=np.isin(ix,tar[tar%L!=tar//L])
                data[r]=ix[hit.any((1,2))]
    ops=[data[r] for r in sorted(data) if data[r].size]
    keys=np.unique(np.concatenate([*map(np.ravel,ops),id0,tar]))
    isd=keys%L==keys//L
    b=np.bincount(np.searchsorted(keys,tar),weights=mass,minlength=len(keys))
    w=np.zeros(len(keys))
    w[isd]=wt
    op=[np.searchsorted(keys,d) for d in ops]
    c=np.bincount(np.concatenate([x.ravel() for x in op]),minlength=len(keys))
    assert np.all(c>0)
    return op,b,w,c
def monfull(n):
    return ordinals(np.indices((n,)*4).reshape(4,-1).T,n)
def solve(dat,target=.07841,N=600,tol=.0003,mu=1.6,show=0):
 op,b0,w,c=dat
 b=b0-target*w
 isd=w>0
 m=[x.size for x in op];sections=np.cumsum(m)[:-1]
 ix=np.concatenate([x.ravel() for x in op])
 A=np.zeros_like(ix,dtype=float); R=A.copy()
 def dual(G):return np.bincount(ix,weights=G,minlength=len(b))
 def unpack(G):return [x.reshape(o.shape) for x,o in zip(np.split(G,sections),op)]
 def gap(G):return min(np.linalg.eigvalsh(x).min() for x in unpack(G))
 for l in range(N):
    T=A+R
    d=(b-dual(T))/c
    d[isd]=np.minimum(0.,d[isd])
    G=T+d[ix]
    if l%50==49:
        if show:print(l,gap(G),np.max(abs(A-G)),np.linalg.norm(A-G),flush=True)
        if gap(G)>tol*.1:return l,unpack(G)
    V=G-R
    P=unpack(V)
    for r,X in enumerate(P):
        lam,Q=np.linalg.eigh(X)
        X+=(Q*np.maximum(tol-lam[:,None,:],0))@Q.transpose(0,2,1)
    A=V
    R+=mu*(A-G)
 return -1,unpack(G)
if __name__=='__main__':
 n=int(sys.argv[1]);j=int(sys.argv[2]);ts=list(map(int,sys.argv[3]))
 S=np.load(str(n)+'.npy')[j]
 t=time.time();dat=gen(S,ts)
 print(len(dat[1]),sum(x.size for x in dat[0]),[x.shape[:2] for x in dat[0]],flush=True)
 l,X=solve(dat,N=int(sys.argv[4]),show=1)
 print(l,time.time()-t,min(np.linalg.eigvalsh(x).min() for x in X))
