"""Integer-node interpolation and exact leading minors, independent mixed check."""
import json
from pathlib import Path
from fractions import Fraction as Q
from math import comb
def sample(c,x):
    v=0
    for a in reversed(c):
        v=x*v+a
    return v
def integrate(d):
    y=[1]
    s=0
    for k in range(len(d)):
        s+=d[0]*sum(Q(v,j+1) for j,v in enumerate(y))
        d=[Q(b-a,k+1) for a,b in zip(d,d[1:])]
        y=[b-k*a for a,b in zip(y+[0],[0]+y)]
    return s
def rows(c,t):
    x=[sample(z,t) for z in c]
    v=[]
    while x:
        v.append(x[0])
        x=[a+b for a,b in zip(x,x[1:])]
    return v
obj=json.loads(Path(__file__).with_name('mixed.json').read_bytes())
A,U=obj['rows']
s=obj['scale']
n=len(A)-1
assert n==38 and len(U)==39 and all(len(row)==9 for C in (A,U) for row in C)
for j,C in enumerate((A,U)):
    for t in range(9):
        y=rows(C,t)
        assert y[0]==(1-j)*s
        for v in rows(C,-t):
            assert y[0]==v
            y=[2*a-b for a,b in zip(y,y[1:])]
P=[rows(A,2*x-1) for x in range(18)]
V=[rows(U,2*x-1) for x in range(18)]
def moment(X,Y):
    return integrate([2*(1-t)*a*b for t,(a,b) in enumerate(zip(X,Y))])/s**2
R=Q(11547005384,10**10)
assert 3*R*R>4
prev,curr=0,1
off=0
last=[0]*18
for m in range(1,n+1):
    Y=[v[m] for v in V]
    X=[p[m]+m*y for p,y in zip(P,Y)]
    diag=R**(2*m)*moment(X,X)+R**(2*m-1)*m*(n+1-m)*moment(last,last)
    prev,curr=curr,(Q(99999,100000)-diag)*curr-off*prev
    assert curr>0
    off=R**(4*m+1)*(m+1)*(n-m)*moment(X,Y)**2
    last=Y
print('38 leading minors strictly positive, independent interpolation passed')
