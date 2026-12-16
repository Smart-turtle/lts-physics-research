"""Exact dual obstruction to the order-38 coefficient ansatz."""
from math import comb
from pathlib import Path
from fractions import Fraction as Q
import json

w=[0]+json.loads(Path(__file__).with_name("weights.json").read_bytes())
n=len(w)-1
assert n==38 and all(isinstance(v,int) and v>0 for v in w[1:])
goal=sum(v*Q(3,4)**m for m,v in enumerate(w))
# Reverse variable order. Eliminate all except r_0 = 1.
idx=range(n,-1,-1)
M=[[sum(w[m]*comb(m,i)*comb(m,j) for m in range(max(i,j),n+1)) for j in idx] for i in idx]
def minimum(t):
    if t==1:return Q(0)
    a,b=t.numerator,t.denominator
    H=[[v*(b if (i+j)%2==0 else -a) for j,v in enumerate(row)] for i,row in enumerate(M)]
    prev=1
    for k in range(n):
        piv=H[k][k]
        assert piv>0
        for i in range(k+1,n+1):
            for j in range(i,n+1):
                z=piv*H[i][j]-H[k][i]*H[k][j]
                H[i][j],rem=divmod(z,prev)
                assert not rem
        prev=piv
    return Q(H[n][n],prev*b)
def integrate(N):
    t=[1-Q(i,N)**3 for i in range(N,-1,-1)]
    f=[minimum(x) for x in t]
    return sum((x-y)*(a+b)/2 for x,y,a,b in zip(t[1:],t,f[1:],f))/goal
if __name__=='__main__':
    r=integrate(40)
    print('lower ratio',float(r))
    assert r>Q(2501,2500)
