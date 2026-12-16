"""Differentiate volumes by moving vertices. Compare to facet derivative.
All calculations use fractions. The example concerns differential identities only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from metric19 import dot,cross,solve3,det,require
from fractions import Fraction as F
from itertools import combinations
from random import Random

def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(c,a):return tuple(c*x for x in a)
def sub(a,b):return plus(a,scale(-1,b))
zero=(F(0),)*3
axes=[(1,0,0),(0,1,0),(0,0,1)]
def combine(v):return tuple(sum(t) for t in zip(*v))

def mesh(A):
    V=[]
    for i in combinations(range(len(A)),3):
        t=[A[j] for j in i]
        v=solve3(t,(1,1,1))
        if v is not None and all(dot(a,v)<=1 for a in A):
            require(sum(dot(a,v)==1 for a in A)==3)
            V.append((v,i))
    tri=[]
    for j in range(len(A)):
        edges=[k for k,(_,ids) in enumerate(V) if j in ids]
        require(len(edges)>=3)
        cycle=[edges[0]]
        while len(cycle)<len(edges):
            cycle.append(next(k for k in edges if k not in cycle and
                        len(set(V[k][1]) & set(V[cycle[-1]][1]))==2))
        require(len(set(V[cycle[0]][1]) & set(V[cycle[-1]][1]))==2)
        for i in range(1,len(edges)-1):
            tri.append((j, (cycle[0],cycle[i],cycle[i+1])))
    require(len(V)==2*len(A)-4)
    return V,tri
def centroid(V,tri):
    vol=F(0);m=zero
    for _,ids in tri:
        X=[V[k][0] for k in ids]
        mass=abs(det(*X))
        vol+=mass
        m=plus(m,scale(mass,combine(X)))
    return scale(1/(4*vol),m),vol

def by_vertices(A,B,V,tri,volume):
    dv=[]
    for v,idx in V:
        y=solve3([A[j] for j in idx],[-dot(v,B[j]) for j in idx])
        dv.append(y)
    m=zero
    for _,ids in tri:
        X=[V[k][0] for k in ids];Y=[dv[k] for k in ids]
        p=det(*X)
        dp=sum(det(*(X[:i]+[Y[i]]+X[i+1:])) for i in range(3))
        m=plus(m,scale(1 if p>0 else -1,plus(scale(dp,combine(X)),scale(p,combine(Y)))))
    return scale(1/(4*volume),m)

def by_faces(A,V,tri,volume):
    D=[[zero]*3 for _ in A]
    for j,ids in tri:
        X=[V[k][0] for k in ids]
        # Integral of xx^T on a face triangle, relative to the pyramid volume.
        Y=X+[combine(X)]; b=abs(det(*X))/(4*volume)
        for i in range(3):
            D[j][i]=plus(D[j][i],combine(scale(b*y[i],y) for y in Y))
    for d in D:require(d[0][0]>0 and d[0][0]*d[1][1]>d[0][1]**2 and det(*d)>0)
    return D
def apply(D,x):return tuple(dot(d,x) for d in D)
def audit():
    # Thirteen rational normals on a perturbed parabolic cap and the sides of a box.
    A=[tuple(F(x) for x in a) for a in
       [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,-1)]]
    for u,v in [(1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)]:
        A.append((F(u,5),F(v,5),1-F(3*(u*u+v*v),50)))
    # A small perturbation removes fourfold vertices.
    rng=Random(1234321)
    A=[tuple(q+F(rng.randrange(-17,18),1000) for q in a) for a in A]
    V,tri=mesh(A)
    g,v=centroid(V,tri)
    V=[(sub(p,g),I) for p,I in V]
    A=[scale(1/(1-dot(a,g)),a) for a in A]
    require(centroid(V,tri)==(zero,v))
    D=by_faces(A,V,tri,v)
    C=[apply(d,a) for d,a in zip(D,A)]
    require(combine(C)==zero)
    for e in axes:
        require(combine(scale(dot(q,e),a) for q,a in zip(C,A))==e)
        for u in axes:
            require(combine(scale(dot(u,apply(d,e)),a) for d,a in zip(D,A))==zero)
    for i in range(5):
        B=[tuple(rng.randrange(-4,5) for _ in axes) for a in A]
        d1=by_vertices(A,B,V,tri,v)
        d2=combine(apply(d,b) for d,b in zip(D,B))
        require(plus(d1,d2)==zero)
    print('exact facet matrices, vertices, independent differentiated centroid tests',len(D),len(V),5)
if __name__=='__main__':audit()
