"""No nonzero singular metric, even without imposing reflection symmetry.
The designated origin is not the volume centroid. Exact integers only."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from metric19 import S,chain,dot,det,require,metric,hull
from itertools import combinations
from fractions import Fraction as F

def determinant(rows):
    a=[list(t) for t in rows]
    n=len(a);d=1;sgn=1
    for k in range(n-1):
        i=next((p for p in range(k,n) if a[p][k]),None)
        if i is None:return 0
        if i!=k:
            a[k],a[i]=a[i],a[k]
            sgn=-sgn
        t=a[k][k]
        for y in range(k+1,n):
            for z in range(k+1,n):
                q,r=divmod(a[y][z]*t-a[y][k]*a[k][z],d)
                require(r==0)
                a[y][z]=q
        d=t
    return sgn*a[-1][-1]

def vec(a,b):
    x,y,z=a
    u,v,w=tuple(p-q for p,q in zip(b,a))
    return (x*u,y*v,z*w,x*v+y*u,x*w+z*u,y*w+z*v)

def verify():
    normals=chain+[(x,-y,z) for x,y,z in chain[1:]]
    parent=(0,1,2,3,4,5,0,7,8,9,10,11)
    rows=[]
    for i,p in enumerate(parent,1):
        a=normals[i]
        require([j for j,b in enumerate(normals) if dot(a,b)>dot(a,a)]==[p])
        rows.append(vec(a,normals[p]))
    h=(1,1,1,0,0,0)
    require(all(dot(h,v)>0 for v in rows))
    # Check all five-fold active sets at trace one.
    vertices=set();trials=0;full=False;feasible=0
    for which in combinations(rows,5):
        trials+=1
        cofactor=tuple((-1)**(5+j)*determinant([a[:j]+a[j+1:] for a in which])
                       for j in range(6))
        require(all(dot(cofactor,v)==0 for v in which))
        den=dot(cofactor,h)
        if not den:continue
        full |= any(dot(cofactor,v)!=0 for v in rows)
        if den<0:cofactor=tuple(-m for m in cofactor);den=-den
        if any(dot(cofactor,v)<0 for v in rows):continue
        x,y,z,u,v,w=cofactor
        require(x>0 and x*y>u*u and det((x,u,v),(u,y,w),(v,w,z))>0)
        for q in (x-abs(u)-abs(v),y-abs(u)-abs(w),z-abs(v)-abs(w)):
            require(100*q>32*den)
        feasible+=1
        vertices.add(tuple(F(q,den) for q in cofactor))
    require(trials==792 and full and feasible==84 and len(vertices)==54)
    print('trace-one bases, feasible bases, vertices, strict lower eigenvalue bound',trials,feasible,len(vertices),'8/25')
if __name__=='__main__':
    metric()
    verify()
