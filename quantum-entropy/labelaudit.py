"""Exact entropy identities (25) and (26), tested on coherent mixed states."""
import numpy as np
from nearaudit import rand,H,gap,coeff
from audit20 import close
def test(rng,pair,j):
    labels=np.array([0,0,1,2])
    dims=(4,4,4,2+(j%2),1+j%4)
    idx=np.indices(dims[:3])
    same=labels[idx[pair[0]]]==labels[idx[pair[1]]]
    z=rand(rng,dims)*same[...,None,None]
    z/=np.linalg.norm(z)
    r=[z*((labels[idx[pair[0]]]==k)[...,None,None]) for k in range(3)]
    p=np.array([np.linalg.norm(t)**2 for t in r])
    v=[t/np.sqrt(u) for t,u in zip(r,p)]
    pinched=np.concatenate(r,axis=-1)
    hL=-p@np.log(p)
    def cond(K):
        return hL+sum(w*H(t,K) for w,t in zip(p,v))-H(pinched,K)
    def shift(K):
        return H(pinched,K)-H(z,K)
    def condmut(X,Y):
        return cond(Y)-cond(X+Y)
    if pair==(1,2):
        inc=cond('a')+cond('ab')
        loss=4*shift('acd')+shift('bcd')-3*shift('cd')
    else:
        k='d' if pair==(0,1) else 'c'
        inc=cond(k)+condmut('b',k)
        loss=4*shift('acd')-3*shift('ac' if k=='d' else 'ad')
    assert inc>-1.e-10 and loss>=shift('acd')-1.e-10
    close(gap(pinched),sum(w*gap(t) for w,t in zip(p,v))+inc)
    close(gap(z),gap(pinched)+loss)
    return loss
def main():
    if not __debug__:raise RuntimeError("enable checks")
    rng=np.random.default_rng(2345)
    a=[test(rng,pair,j) for pair in [(0,1),(0,2),(1,2)] for j in range(12)]
    print('common-label identities, minimum coherence contribution',len(a),min(a))
if __name__=='__main__':main()
