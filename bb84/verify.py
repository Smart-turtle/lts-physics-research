"""Exact finite order certificate. Standard library only."""
from math import comb
from fractions import Fraction as Q
from pathlib import Path
import json

def test(data,verbose=False):
    scale=data['scale']
    C=data['coefficients']
    N=len(C)-1
    D=len(C[0])
    assert N>=1 and scale>0
    assert C[0]==[scale]+[0]*(D-1)
    for j,row in enumerate(C):
        assert len(row)==D
        assert all(isinstance(x,int) and (x==0 or (i+j)%2==0) for i,x in enumerate(row))
    polys=[]
    ratios=[]
    for m in range(N+1):
        A=[sum(comb(m,j)*C[j][i] for j in range(m+1)) for i in range(D)]
        polys.append(A)
        # A(-t) = exp(2z) A(t,-z) in exponential generating functions
        assert all((-1)**i*A[i]==sum(comb(m,j)*2**(m-j)*(-1)**j*polys[j][i] for j in range(m+1)) for i in range(D))
        I=sum(Q(a*b*(-1)**(i+j),i+j+1+(i+j)%2) for i,a in enumerate(A) for j,b in enumerate(A))/scale**2
        ratio=I*Q(4,3)**m
        ratios.append(ratio)
        if verbose: print(m,float(ratio))
    assert ratios[0]==1
    z=max(ratios[1:])
    print('degree',N,'worst order',ratios.index(z),'ratio',float(z))
    assert z<1
    return z
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('certificate.json').read_bytes())
    assert len(data['coefficients'])==38
    assert test(data)<Q(99999,100000)
