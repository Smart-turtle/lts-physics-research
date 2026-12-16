from complexsos import *
from pathlib import Path
import concurrent.futures as f
D=10**8
TARGET=7841000
def certificate(dat,X):
 op,b,w,c=dat
 n=len(b)
 vec=(np.rint(b*D).astype(np.int64)-w.astype(np.int64)*TARGET)
 Y=[np.rint((x+x.transpose(0,2,1))*(D/2)).astype(np.int64) for x in X]
 for x,a in zip(Y,op):
    np.subtract.at(vec,a,x)
 # all diagonal errors may be nonnegative
 vec[w>0]=2*(np.minimum(0,vec[w>0])//2)
 for x,a in zip(Y,op):

    # assign residual exactly once at a symmetric pair or diagonal
    i,j=np.triu_indices(a.shape[1])
    g=np.repeat(np.arange(len(a)),len(i))
    i=np.tile(i,len(a));j=np.tile(j,len(a))
    v,q=np.unique(a[g,i,j],return_index=True)
    scale=1+(i[q]!=j[q]).astype(np.int64)
    ok=vec[v]%scale==0
    q=q[ok];v=v[ok]
    x[g[q],i[q],j[q]]+=vec[v]//scale[ok]
    x[g[q],j[q],i[q]]=x[g[q],i[q],j[q]]
    vec[v]=0
 assert not vec.any()
 for x in Y:
    if np.linalg.eigvalsh(x).min()<300:return
    assert abs(x).max()<2**31
 return np.concatenate([x[:,np.triu_indices(x.shape[1])[0],np.triu_indices(x.shape[1])[1]].ravel() for x in Y]).astype(np.int32)
def work(i):
 f=Path('c15/%03d.npy'%i)
 if f.exists():return
 S=np.load('15.npy')[i];start=time.time()
 for ts,N,eps in [([2],1650,.0003),([2,3,4],2000,.00022)]:
    d=gen(S,ts)
    j,X=solve(d,N=N,tol=eps,target=TARGET/D)
    r=min(np.linalg.eigvalsh(x).min() for x in X)
    if r>1.5e-5:
        Z=certificate(d,X)
        if Z is not None:
            np.save(f,np.r_[np.int32(len(ts)),Z])
            return (i,len(ts),j,'ok',round(time.time()-start,2))
 return (i,0,j,round(r,7),round(time.time()-start,2))
if __name__=='__main__':
 Path('c15').mkdir(exist_ok=True)
 order=list(dict.fromkeys([282,268,109,159,194,128,26,0,46,314]+list(range(319))))
 with f.ProcessPoolExecutor(8) as ex:
    tasks=[ex.submit(work,i) for i in order]
    for t in f.as_completed(tasks):
        ans=t.result()
        if ans:print(*ans,flush=True)
