"""The A-side test, loss terms and the common erasure obstruction."""
from fractions import Fraction as Q
import itertools
from math import log2
import numpy as np
from audit20 import Table,random_iso,close

def check(rng,dims):
    a,b,c,d,e,x,y=dims
    f=b*e
    z=random_iso(rng,a*c*d*f,1).reshape(a,c,d,f)
    V=random_iso(rng,f,f).reshape(b,e,f)
    U=random_iso(rng,x*y,a).reshape(x,y,a)
    R=Table(np.einsum('acdf,xya->xycdf',z,U),'xycdf')
    W=Table(np.einsum('acdf,bef->acdbe',z,V),'acdbe')
    Z=Table(np.einsum('acdf,bef,xya->xycdbe',z,V,U),'xycdbe')
    j=W.I('a','b')
    b0=W.I('c','d','b')
    L=R.I('x','c')+R.I('x','d')-R.I('x','cdf')
    slack=[j-Z.I('x','b'),R.I('x','cdf')-Z.I('x','bcd'),Z.I('c','d','bx'),
           Z.I('x','b','c'),Z.I('x','b','d')]
    close(j+b0,L+sum(slack))
    assert min(slack)>-2.e-11

def triple():
    e=Q(1,2**24)
    r=1-e
    m={}
    for bit in range(2):
        for flags in itertools.product(range(2),repeat=3):
            z=tuple(2 if x else bit for x in flags)
            p=r**(3-sum(flags))*e**sum(flags)/2
            m[z]=m.get(z,0)+p
    assert sum(m.values())==1 and len(m)==15
    def H(word):
        probs={}
        for z,p in m.items():
            v=tuple(z[i] for i in word)
            probs[v]=probs.get(v,0)+p
        return -sum(float(p)*log2(float(p)) for p in probs.values())
    w=H([1])+H([2])-H([1,2])
    a=H([0,1])+H([0,2])-H([0])-H([0,1,2])
    u=H([0])+H([1,2])-H([0,1,2])
    close(float(r*r),w)
    close(float(e*r*r),a)
    T=r*r*(1-4*e)
    close(float(T),2*w-3*a-u)
    assert 16*e==Q(1,2**20) and (-1+Q(20,2))==9
    assert (2*r-1)*7>=6 and r-6*e<=T-e
    print('triple erasure, T and common loss in bits',e,T,e)
def main():
    if not __debug__:raise RuntimeError("enable checks")
    rng=np.random.default_rng(195)
    for j in range(32):
        check(rng,[(2,2,2,2,2,2,2),(2,3,2,3,1,2,2),(3,1,2,3,2,2,2),(3,2,2,2,2,3,1)][j%4])
    print('A-channel and slack checks',32)
    triple()
if __name__=='__main__':main()
