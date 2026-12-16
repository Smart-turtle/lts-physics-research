"""Numerical consistency checks for the analytic proof. Works with NumPy only."""
import numpy as np
import itertools
from math import log
from audit20 import random_iso,close
names="acdbe"
coeff={'a':-1,'ab':-1,'c':-2,'d':-2,'ac':3,'ad':3,'cd':3,
       'acd':-4,'bc':1,'bd':1,'bcd':-1}
def mat(z,s):
    p=[names.index(j) for j in s]
    n=int(np.prod([z.shape[i] for i in p]))
    return z.transpose(p+[i for i in range(len(z.shape)) if i not in p]).reshape(n,-1)
def density(z,k):
    M=mat(z,k)
    return M@M.T.conj()
def herm_func(H,g):
    w,U=np.linalg.eigh(H)
    return (U*g(w))@U.T.conj()
def root(H):
    return herm_func(H,lambda w:np.sqrt(np.maximum(0,w)))
def s(M):
    w=np.linalg.eigvalsh(M)
    assert np.min(w)>-1e-11
    w=w[w>0]
    return -w@np.log(w)
def H(z,k):
    w=np.linalg.svd(mat(z,k),compute_uv=False)**2
    w=w[w>0]
    return -w@np.log(w)
def gap(z):
    return sum(f*H(z,k) for k,f in coeff.items())
def rand(rng,shape,scale=1):
    Y=rng.standard_normal(shape)+1j*rng.standard_normal(shape)
    return Y*scale/np.linalg.norm(Y)
def apply(M,z,i):
    return np.moveaxis(np.tensordot(M,z,axes=(1,i)),0,i)
def mask3(labels):
    a,c,d=[np.array(L).reshape((1,)*i+(len(L),)+(1,)*(2-i)) for i,L in enumerate(labels)]
    return [(c==d)&(a!=d),(a==d)&(c!=d),(a==c)&(d!=c),(a!=c)&(a!=d)&(c!=d)]
def base(rng,sizes,bdim,mode):
    labels=[np.repeat(np.arange(len(k)),k) for k in sizes]
    nz=[tuple(int(x) for x in i) for i in itertools.product(*[range(len(k)) for k in labels]) if len(set(l[j] for l,j in zip(labels,i)))==1]
    n=len(nz)
    edim=n if mode!=2 else 2*n
    z=np.zeros(tuple(map(len,labels))+(bdim,edim),complex)
    probs=[rng.uniform(.7,1.3,len(l)) for l in labels]
    if mode==0:Q=random_iso(rng,bdim*edim,n)
    if mode==1:
        Q=np.zeros((bdim,edim,n),complex)
        for i in range(n):Q[i%bdim,i,i]=1
    if mode==2:
        Q=np.zeros((bdim,edim,n),complex)
        for i in range(n):
            ix=labels[0][nz[i][0]]
            Q[ix%bdim,2*i,i]=np.sqrt(.68)
            Q[(ix+1)%bdim,2*i+1,i]=np.sqrt(.32)
    if mode==3:
        Q=np.zeros((bdim,edim,n),complex)
        for i in range(n):Q[0,i,i]=1
    for i,j in enumerate(nz):
        z[j]=Q.reshape(bdim,edim,n)[:,:,i]*np.sqrt(np.prod([p[t] for p,t in zip(probs,j)]))
    return z/np.linalg.norm(z),labels
def tangent(z,labels):
    columns=[]
    for i,l in enumerate(labels):
        for a,b in zip(*np.where(l[:,None]!=l[None,:])):
            M=np.zeros((len(l),len(l)))
            M[a,b]=1.
            columns.append(apply(M,z,i).ravel())
    q,r=np.linalg.qr(np.stack(columns,axis=1))
    assert np.min(abs(np.diag(r)))>1e-5
    return q
def coefficient(z,v,k):
    X=mat(z,k);N=mat(v,k)
    u,w,q=np.linalg.svd(X,full_matrices=False)
    p=w>1e-9
    N=N-u[:,p]@(u[:,p].T.conj()@N)
    b=np.linalg.norm(N@q[p].T.conj())**2
    return np.linalg.norm(N)**2-b,b
def randP(rng,l):
    P=rand(rng,(len(l),len(l)))
    P=(P+P.T.conj())*(l[:,None]!=l[None,:])
    return P/np.linalg.norm(P)
def filter_state(z,Ps,t):
    for i,P in enumerate(Ps):
        z=apply(root(np.eye(len(P))+t*P),z,i)
    return z
def check_case(rng,sz,b,mode):
    z,labels=base(rng,sz,b,mode)
    masks=[m[:,:,:,None,None] for m in mask3(labels)]
    mis=np.logical_or.reduce(masks)
    V=tangent(z,labels)
    v=rand(rng,z.shape)*mis
    v-= (V@(V.T.conj()@v.ravel())).reshape(z.shape)
    v/=np.linalg.norm(v)
    h=np.array([np.linalg.norm(v*m)**2 for m in masks])
    p={k:coefficient(z,v,k) for k in coeff}
    assert sum(p[k][1] for k in ['ac','ad','cd'])<=p['acd'][1]+1e-10
    T=sum(coeff[k]*p[k][0] for k in coeff)
    assert T>=1+2*h[-1]-1e-9,(T,h)
    L=sum(coeff[k]*p[k][0] for k in ('ac','ad','cd','acd'))
    assert L>=2+3*h[-1]-1e-9
    t1,t2=6e-4,5e-5
    g=gap(z)
    if mode in (2,3):assert abs(g)<1e-11
    # Remove the non-logarithmic second-order coefficient using two independent steps.
    def D(t):return (.5*(gap(z+t*v)+gap(z-t*v))-g)/(t*t)
    nT=(D(t2)-D(t1))/(2*log(t1/t2))
    assert abs(nT-T)<1e-3,(nT,T)
    P=[randP(rng,l) for l in labels]
    def central(P,t=.001):
        return (.5*(gap(filter_state(z,P,t))+gap(filter_state(z,P,-t)))-g)/(t*t)
    joint=central(P)
    single=0;lo=0
    for i in range(3):
        R=[q if j==i else np.zeros_like(q) for j,q in enumerate(P)]
        single+=central(R)
        key=names[i]
        lo+=(H(z,key)-H(filter_state(z,R,.001),key))*1e6
    assert abs(single-joint)<1e-4,(single,joint)
    assert joint>lo-1e-3 and lo>.001,(joint,lo)
    # Exact masking of singular B blocks is not used in the finite perturbation test.
    w=rand(rng,z.shape)*(~mis)
    for scale in [0.03,0.001]:
        r=z+scale*w
        g1=gap(filter_state(r+scale*v,P,scale))
        assert g1>0
    return T,abs(T-nT),joint,lo
def main():
    if not __debug__:raise RuntimeError("enable checks")
    rng=np.random.default_rng(256)
    res=[]
    for _ in range(3):
        for sym,b in [(((1,1),)*3,2),(((1,2),(2,2),(1,2)),3),(((1,1,1),)*3,3),(((2,1,1),(1,2,1),(1,1,2)),4)]:
            for mode in range(4):
                res.append(check_case(rng,sym,b,mode))
    a=np.array(res)
    print("cases, minimum log coefficient, max extrapolation error",len(a),a[:,0].min(),a[:,1].max())
    print("minimum filter gain, minimum single-site floor",a[:,2].min(),a[:,3].min())
if __name__=='__main__':main()
