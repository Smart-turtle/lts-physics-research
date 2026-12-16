from pathlib import Path
import itertools as it
import math
import numpy as np

D=10**8
def representatives(n):
    points=np.array(list(it.product(range(5),repeat=2)),dtype=np.int64)
    matrices=np.array([[[a,b],[c,d]] for a,b,c,d in it.product(range(5),repeat=4) if (a*d-b*c)%5])
    p=((points@matrices)[:,None]+points[None,:,None])%5
    bit=(1<<(5*p[...,0]+p[...,1])).reshape(-1,25).T.copy()
    assert bit.shape==(25,12000)
    covered=np.zeros(1<<25,dtype=bool)
    for rest in it.combinations([k for k in range(25) if k not in (0,1,5)],n-3):
        S=sorted((0,1,5)+rest)
        if not covered[sum(1<<k for k in S)]:
            covered[bit[S].sum(axis=0)]=True
            yield S
    assert int(covered.sum())==math.comb(25,n)

def add(a,b):return 5*((a//5+b//5)%5)+(a%5+b%5)%5
def neg(a):return 5*((-(a//5))%5)+(-a)%5
