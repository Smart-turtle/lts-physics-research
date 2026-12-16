"""An exact false positive for the origin test. Standard library only."""
from itertools import combinations
from fractions import Fraction as F
from collections import Counter

if not __debug__:raise RuntimeError("enable assertions")
# Coordinates (z,x,y). The half-turn fixes the z-axis.
side=((620,485,0),(326,635,137),(42,653,28),(-199,568,587),(-372,410,-640),(-461,226,1000))
P=((1000,0,0),)+side+tuple((z,-x,-y) for z,x,y in side)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    u,v,w=b
    return (y*w-z*v,z*u-x*w,x*v-y*u)
def hull():
    facets=[];edges=Counter()
    for i,j,k in combinations(range(len(P)),3):
        a,b,c=P[i],P[j],P[k]
        N=cross(sub(b,a),sub(c,a))
        if not any(N):continue
        v=[dot(N,sub(x,a)) for x in P]
        if min(v)<0<max(v):continue
        assert v.count(0)==3
        if max(v)>0:N=tuple(-x for x in N)
        assert dot(N,a)>0  # origin interior
        facets.append((i,j,k))
        edges.update(combinations((i,j,k),2))
    assert len(facets)==22 and len(edges)==33 and set(edges.values())=={2}
    assert set().union(*map(set,facets))==set(range(13))
    return facets,edges
def mass(facets,o):
    # Cone triangulation from any of the vertices or the origin.
    total=0
    h=[0]*3
    for i,j,k in facets:
        a,b,c=P[i],P[j],P[k]
        d=abs(dot(sub(a,o),cross(sub(b,o),sub(c,o))))
        total+=d
        for u in range(3):h[u]+=d*(a[u]+b[u]+c[u]+o[u])
    return total,tuple(F(x,4*total) for x in h)
def geometry():
    facets,edges=hull()
    V,G=mass(facets,(0,0,0))
    assert all(mass(facets,x)==(V,G) for x in P)
    assert V==6356326406 and G[1]==G[2]==0 and 7<G[0]<8
    return V,G,edges
def score(i,j,z):
    a,b=P[i],P[j]
    return (a[0]-z)*(b[0]-a[0])+a[1]*(b[1]-a[1]),a[2]*(b[2]-a[2])
def test():
    V,G,E=geometry()
    # The transverse scale is sqrt(t). Each derivative is affine in t.
    for t in (F(0),F(1,3600)):
        for i,j in E:
            for u,v in ((i,j),(j,i)):
                x,y=score(u,v,G[0])
                assert x+t*y<0
                if u==0:
                    x,y=score(u,v,0)
                    assert x+t*y<0
        for i in range(1,13):
            j=i-1 if i!=7 else 0
            assert (j,i) in E
            x,y=score(i,j,0)
            assert x+t*y>0
    # For every positive scale, the two bottom vertices stay unstable.
    for i in (6,12):
        for j in range(13):
            if i!=j:
                x,y=score(i,j,G[0])
                assert x<0 and y<0
    print('vertices, edges, facets',13,len(E),22)
    print('unscaled six-volume',V,'centroid z',G[0])
    print('0 < t <= 1/3600: 1 strict maximum from the origin, 13 from the centroid')
    print('all t > 0: bottom pair both strict maxima from the true centroid')
if __name__=='__main__':test()
