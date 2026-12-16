"""A strictly blocked symmetric configuration with no singular invariant metric.
The specified origin is not assumed to be a centroid."""
from itertools import combinations
from fractions import Fraction as Q
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
def det(x,y,z):return dot(x,cross(y,z))
def require(t):
    if not t:raise ArithmeticError("metric certificate")
def solve3(M,g):
    d=det(*M)
    if not d:return None
    x,y,z=[cross(M[i-2],M[i-1]) for i in range(3)]
    return tuple(Q(a*g[0]+b*g[1]+c*g[2],d) for a,b,c in zip(x,y,z))
S=10**10
chain=[(S,0,0),(6965644612,4597325444,-11977253),
       (3926016215,6431426969,-376403313),
       (961565364,6727722465,756293797),
       (-1588055929,6075575884,141873005),
       (-3544074259,4549917273,189449210),
       (-4621653253,2698776274,-61176728)]
def metric():
    rows=[];rhs=[]
    for parent,(x,y,z) in zip(chain,chain[1:]):
        u,v,w=(a-b for a,b in zip(parent,(x,y,z)))
        rows.append((x*u,x*w+z*u,z*w))
        rhs.append(-y*v)
    require(all(r[0]+r[2]>b for r,b in zip(rows,rhs)))
    require(any(det(*T) for T in combinations(rows,3)))
    pairs=0
    for r,s in combinations(rows,2):
        d=cross(r,s)
        vals=[dot(d,v) for v in rows]
        require(min(vals)<0<max(vals))
        pairs+=1
    vertices=set()
    for I in combinations(range(6),3):
        a=solve3([rows[i] for i in I],[rhs[i] for i in I])
        if a and all(dot(a,r)>=v for r,v in zip(rows,rhs)):
            vertices.add(a)
    require(vertices and all(x>0 and x*z>y*y for x,y,z in vertices))
    print("metric rays checked, vertices",pairs,len(vertices))

def hull(A):
    # Intersect triples. The cyclic order in a given facet is its 2D convex hull.
    for x,y in combinations(A,2):
        u=cross(x,y)
        if not any(u):continue
        w=[dot(u,a) for a in A]
        require(min(w)<0<max(w))
    V=set()
    for T in combinations(A,3):
        z=solve3(T,[S]*3)
        if z and all(dot(a,z)<=S for a in A):V.add(z)
    mass=0;m=[0]*3
    for a in A:
        points=[v for v in V if dot(v,a)==S]
        require(len(points)>=3)
        k=max(range(3),key=lambda t:abs(a[t]))
        points.sort(key=lambda v:(v[k-2],v[k-1]))
        def path(v):
            L=[]
            for p in v:
                while len(L)>=2:
                    s,t=L[-2:]
                    if ((t[k-2]-s[k-2])*(p[k-1]-s[k-1])>
                        (p[k-2]-s[k-2])*(t[k-1]-s[k-1])):break
                    L.pop()
                L.append(p)
            return L[:-1]
        cycle=path(points)+path(points[::-1])
        require(len(cycle)==len(points))
        for i in range(2,len(cycle)):
            tri=[cycle[0],cycle[i-1],cycle[i]]
            w=abs(det(*tri));require(w>0)
            mass+=w
            m=[b+w*sum(coords) for b,coords in zip(m,zip(*tri))]
    G=tuple(q/(4*mass) for q in m)
    normals=[tuple(Q(v,S-dot(a,G)) for v in a) for a in A]
    stable=[i for i,a in enumerate(normals) if all(dot(a,c)<dot(a,a)
                             for j,c in enumerate(normals) if j!=i)]
    require(G[1]==0 and G[0]!=0 and len(stable)>1)
    print("geometry facets, vertices, centroid x < 0, stable at true centroid",len(A),len(V),G[0]<0,stable)
if __name__=="__main__":
    metric()
    hull(chain+[(x,-y,z) for x,y,z in chain[1:]])
