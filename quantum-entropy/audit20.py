"""Independent replay by partial trace. No optimizing solver or local datasets are needed."""
from itertools import combinations
from fractions import Fraction as Q
import numpy as np

def trace_out(G,dims,keep):
    keep=list(keep)
    labels=list(range(len(dims)))
    m=G.reshape(tuple(dims)*2)
    for k in range(len(dims)-1,-1,-1):
        if k not in keep:
            m=np.trace(m,axis1=k,axis2=k+len(labels))
            labels.pop(k)
    size=int(np.prod([dims[j] for j in keep]))
    order=[labels.index(i) for i in keep]
    return m.transpose(order+[len(keep)+i for i in order]).reshape(size,size)

def ent(G):
    s=np.linalg.eigvalsh(G)
    assert min(s)>-1e-11 and abs(sum(s)-1)<1e-11
    t=s[s>0]
    return -t@np.log(t)

class Table:
    def __init__(self,z,names):
        self.names=names
        self.z=z
        v=z.flatten()
        self.M=np.outer(v,v.conj())
        self.t={'':0.}
    def H(self,s):
        key=''.join(sorted(set(s)))
        assert len(key)==len(s)
        if key not in self.t:
            keep=[self.names.index(i) for i in key]
            self.t[key]=ent(trace_out(self.M,self.z.shape,keep))
        return self.t[key]
    def I(self,r,s,t=''):
        H=self.H
        return H(r+t)+H(s+t)-H(t)-H(r+s+t)
def random_iso(rng,d_out,d_in):
    z=rng.normal(size=(d_out,d_in))+1j*rng.normal(size=(d_out,d_in))
    return np.linalg.qr(z)[0]
def close(a,b):
    assert abs(a-b)<2e-11,(a,b)
def check(rng,dims):
    a,c,d,b,e,x,y=dims
    f=b*e
    z=random_iso(rng,a*c*d*f,1).reshape(a,c,d,f)
    T=Table(z,'acdf')
    U=random_iso(rng,f,f).reshape(b,e,f)
    V=random_iso(rng,x*y,d).reshape(x,y,d)
    W=Table(np.einsum('acdf,bef->acdbe',z,U),'acdbe')
    R=Table(np.einsum('acdf,xyd->acxyf',z,V),'acxyf')
    Z=Table(np.einsum('acdf,xyd,bef->acxybe',z,V,U),'acxybe')
    I=W.I
    G=I('a','b')+I('a','cd')+3*I('c','d','a')+I('c','d','b')-2*I('c','d')
    j=I('a','b');w=I('c','d');a0=I('c','d','a');b0=I('c','d','b')
    p=I('a','c','d');q=I('a','d','c')
    close(G, j+b0-w+2*a0+p+q)
    close(I('a','cd'),T.I('a','cd'))
    close(a0,T.I('c','d','f'))
    close(p,T.I('a','c','f'))
    close(w,T.I('c','d'))
    bx=Z.I('c','x','b')
    L=R.I('c','x')-R.I('f','x','a')
    corrections=[Z.I('a','b','x'),Z.I('b','x','c'),b0-bx,R.I('f','x','a')-Z.I('b','x','a')]
    assert min(corrections)>-2e-11
    close(j+b0,L+sum(corrections))
    # The four-variable chain-rule identity, without assuming any classicality.
    close(j,w-a0-b0+I('c','d','ab')+I('a','b','c')+I('a','b','d')-I('a','b','cd'))
    # Reconstruct Schmidt purification by the positive square root of the reduced matrix.
    M=trace_out(W.M,W.z.shape,[0,1,2])
    lam,P=np.linalg.eigh(M)
    root=(P*np.sqrt(np.maximum(lam,0)))@P.T.conj()
    Y=W.z.reshape(len(M),-1)
    C=Y.T.conj()@P[:,lam>1e-11]/np.sqrt(lam[lam>1e-11])
    Y2=root@P[:,lam>1e-11]@C.T.conj()
    assert np.linalg.norm(Y2-Y)<1e-9

def erasure():
    e=Q(1,4096)
    T=(1-e)*(1-3*e)
    assert T==2*(1-e)**2-(1-e**2)
    assert 8*e==Q(1,2**9)
    assert Q(9,2)-1==Q(7,2)
    assert min((1-e)*Q(7,2),Q(7,2))>3*(1-e)+Q(1,4)
    # Direct probabilities for the erased flags and a fair binary A.
    p={}
    for a in (0,1):
        for c,w in ((a,1-e),(2,e)):
            for d,v in ((a,1-e),(2,e)):
                p[(a,c,d)]=w*v/2
    def H(k):
        probs={}
        for z,t in p.items():
            val=tuple(z[j] for j in k)
            probs[val]=probs.get(val,0)+t
        return -sum(float(v)*np.log2(float(v)) for v in probs.values())
    close(H([1])+H([2])-H([1,2]),float((1-e)**2))
    close(H([0])+H([1,2])-H([0,1,2]),float(1-e**2))
    close(H([0,1])+H([0,2])-H([0])-H([0,1,2]),0.)
    print('erasure, T and uniform loss in bits',e,T,e/4)
def main():
    if not __debug__:raise RuntimeError('enable checks')
    rng=np.random.default_rng(1237)
    configs=[(2,2,2,2,2,2,2),(2,3,2,3,1,2,2),(3,2,3,2,1,2,2),(2,2,2,2,3,3,1),(2,2,2,1,3,1,2),(2,2,4,2,2,2,2)]
    for conf in configs:
        for j in range(8):check(rng,conf)
    print('pure extensions, chain rules, complementary channel slack checks',len(configs)*8)
    erasure()
if __name__=='__main__':main()
