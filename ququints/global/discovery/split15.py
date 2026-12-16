from batch15 import *
import scipy.sparse as sp
from scipy.sparse.linalg import factorized

def solve2(S,branches,ts=[2],N=1800,tol=.00025,mu=1.6,scale=2.,show=0,fil=1):
    op,b0,w,c=gen(S,ts,fil);n=len(S)
    b=b0-(TARGET/D)*w
    id0=np.flatnonzero(w);t=ordinals(mon(n,4),n)
    m=[x.size for x in op];sections=np.cumsum(m)[:-1]
    ix=np.concatenate([x.ravel() for x in op]);A=np.zeros_like(ix,dtype=float);R=A.copy()
    def unpack(G):return [x.reshape(o.shape) for x,o in zip(np.split(G,sections),op)]
    def gap(G):return min(np.linalg.eigvalsh(x).min() for x in unpack(G))
    ids=np.indices((n,n,n)).reshape(3,-1).T
    def loc(k):return np.searchsorted(t,ordinals(np.c_[np.full(n**3,k),ids],n))
    plus=np.concatenate([loc(i) for i,j in branches]);minus=np.concatenate([loc(j) for i,j in branches])
    def apply(y):return np.bincount(plus,weights=y,minlength=len(t))-np.bincount(minus,weights=y,minlength=len(t))
    B=sp.csc_matrix((np.r_[np.full(len(plus),scale),np.full(len(plus),-scale)],(np.r_[plus,minus],np.tile(np.arange(len(plus)),2))),shape=(len(id0),len(plus)))
    ss=1.
    inv=factorized((sp.diags(c[id0]+ss**2)+B@B.T).tocsc())
    H=np.zeros(len(plus));J=H.copy();U=np.zeros(len(id0));V=U.copy()
    def make(G,Q):
        # transfer rounded localizers before fixing small coefficient errors
        Z=np.rint(Q*scale*D).astype(np.int64).reshape((-1,n,n));Z=(Z+Z.transpose(0,2,1))//2
        if np.linalg.eigvalsh(Z).min()<5:return
        vals=np.zeros(len(t),np.int64);np.add.at(vals,plus,Z.ravel());np.add.at(vals,minus,-Z.ravel())
        u=b0.copy();u[id0]-=vals/D
        try:cert=certificate((op,u,w,c),unpack(G))
        except AssertionError:return
        if cert is None:return
        return cert,Z
    for l in range(N):
        T=A+R;L=H+J;E=U+V
        r=b-np.bincount(ix,weights=T,minlength=len(b));d=r/c
        d[id0]=inv(r[id0]-scale*apply(L)-ss*E)
        G=T+d[ix];Q=L+scale*(d[id0][plus]-d[id0][minus]);K=E+ss*d[id0]
        if l%100==99:
            a=gap(G);h=np.linalg.eigvalsh(Q.reshape(-1,n,n)).min();k=K.min()
            if show:print(l,a,h,k,np.linalg.norm(G-A),flush=True)
            if min(a,scale*h)>1.1e-5 and k> -1.e-6:
                z=make(G,Q)
                if z is not None:return l,z
        F=G-R
        for X in unpack(F):
            lam,M=np.linalg.eigh(X);X+=(M*np.maximum(tol-lam[:,None,:],0))@M.transpose(0,2,1)
        A=F;R+=mu*(A-G)
        F=Q-J;X=F.reshape((-1,n,n));lam,M=np.linalg.eigh(X);X+=(M*np.maximum(tol/scale-lam[:,None,:],0))@M.transpose(0,2,1)
        H=F;J+=mu*(H-Q);U=np.maximum(tol,K-V);V+=mu*(U-K)
    return -1,(a,h,k)

def run(args):
 j,br,ts,sc,its=args
 S=np.load('15.npy')[j];t=time.time();file=Path('branch'+str(j)+'_'+''.join('%02d%02d'%a for a in br)+'_'+str(ts)+'_'+str(sc))
 import contextlib
 with open(str(file)+'.log','w') as out,contextlib.redirect_stdout(out):
    l,z=solve2(S,br,list(map(int,str(ts))),N=its,tol=.0002,mu=1.5,scale=sc,show=1)
 if l>=0:
    np.savez_compressed(str(file)+'.npz',gram=np.r_[np.int32(len(str(ts))),z[0]],local=z[1],branches=np.array(br))
 return j,br,ts,sc,l,round(time.time()-t,2)
if __name__=='__main__':
 tasks=[(j,[b],t,s,2200) for j,a in [(249,(6,9)),(282,(6,7))] for b in (a,a[::-1]) for t,s in [(2,1.),(2,4.)]]
 with f.ProcessPoolExecutor(8) as ex:
    for p in f.as_completed([ex.submit(run,t) for t in tasks]):print(p.result(),flush=True)
