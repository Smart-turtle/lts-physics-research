from fractions import Fraction as Q
from pathlib import Path
import json
p=Path(__file__).resolve().parent
A=[tuple(row) for row in json.loads((p/'polar.json').read_bytes())]
assert len(A)==13
def dot(u,v):return u[0]*v[0]+u[1]*v[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def vertex(a,b):
    d=det(a,b)
    assert d>0
    return (Q(b[1]-a[1],d),Q(a[0]-b[0],d))
V=[vertex(a,b) for a,b in zip(A,A[1:]+A[:1])]
for j,v in enumerate(V):
    assert all(dot(a,v)==1 if i in (j,(j+1)%13) else dot(a,v)<1 for i,a in enumerate(A))
    assert det(V[j-1],v)>0
for j,a in enumerate(A):
    if j==0:
        assert all(dot(a,b)<dot(a,a) for b in A[1:])
    else:
        b=A[j-1 if j<=2 else (j+1)%13]
        assert dot(a,b)>dot(a,a)
        c=A[(j+1)%13 if j<=2 else j-1]
        assert dot(a,c)<dot(a,a)
def pos(a,b):
    if a<b:a,b=b,a
    if a<=0:return Q(0)
    if b>=0:return a*a+a*b+b*b
    return a**3/(a-b)
def moment(H):
    return sum(det(V[j-1],V[j])*pos(H[j-1],H[j]) for j in range(13))
def check(n):
    rays=[(n,k) for k in range(-n,n)]+[(-k,n) for k in range(-n,n)]+[(-n,-k) for k in range(-n,n)]+[(k,-n) for k in range(-n,n)]
    prev=[dot(rays[-1],v) for v in V]
    worst=0
    for r in rays:
        H=[dot(r,v) for v in V]
        low=[min(a,b) for a,b in zip(prev,H)]
        plus=moment(low)
        minus=moment([-a for a in low])
        assert plus>0
        worst=max(worst,minus/plus)
        prev=H
    return worst
if __name__=='__main__':
    u=check(128)
    print('upper ratio',float(u))
    assert u<Q(7754,1000)
