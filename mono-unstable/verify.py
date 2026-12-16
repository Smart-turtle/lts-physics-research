"""Verify the fixed affine-orbit exclusion without any optimizer or cone algorithm."""
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
import json
import centroid

if not __debug__:raise RuntimeError("assertions required")

# Coefficients of zz, xx, yy, zx, zy, xy in a symmetric quadratic metric.
def bilinear(u,v):
    return [u[i]*v[j]+(u[j]*v[i] if j!=i else 0)
            for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]]
def primitive(row):
    k=lcm(*(Fraction(x).denominator for x in row))
    a=[int(x*k) for x in row]
    g=gcd(*a)
    assert g>0
    return [x//g for x in a]

trace=[1,1,1,0,0,0]
def common(root,p,edges):
    forms={}
    for k in range(3):
        forms['d'+str(k)]=[int(i==k) for i in range(6)]
        for name,sgn in [('plus',2),('minus',-2)]:
            a=trace.copy()
            a[3+k]=sgn
            forms[name+str(k)]=a
    for u in product([-1,0,1],repeat=3):
        if any(u):
            forms['dir'+''.join(str(i+1) for i in u)]=bilinear(u,u)
    for i,j in edges:
        v=centroid.sub(p[i],p[j])
        forms[f'arc{i}_{j}']=primitive(bilinear(v,v))
    m=bilinear(p[root],p[root])
    for i,x in enumerate(p):
        if i!=root:forms['root'+str(i)]=primitive(centroid.sub(m,bilinear(x,x)))
    return forms

def proof(data):
    V,G,edges=centroid.geometry()
    p=[centroid.sub(v,G) for v in centroid.P]
    vertices=set(range(len(p)))
    assert len(data)==7 and len(p)==13
    assert all(p[i+6]==(p[i][0],-p[i][1],-p[i][2]) for i in range(1,7))
    graph=set(edges)|{(j,i) for i,j in edges}
    blocks={(i,j):primitive(bilinear(p[i],centroid.sub(p[j],p[i]))) for i,j in graph}
    counts=[0,0,0]
    for r,tree in enumerate(data):
        def check(node,parents,forms):
            S=set(node['cut'])
            assert S and S<=vertices and r not in S
            assert all(parents[i] in S for i in S if i in parents)
            required={(i,j) for i,j in graph if i in S and j not in S and i not in parents}
            children=0
            for i,j,entry in node['edges']:
                assert (i,j) in required
                required.remove((i,j))
                q=blocks[i,j]
                if type(entry)==dict:
                    check(entry,{**parents,i:j},{**forms,f'parent{i}_{j}':q})
                    children+=1
                else:
                    a,t,terms=entry
                    assert type(a)==type(t)==int and min(a,t)>0
                    h=[a*u+t*v for u,v in zip(q,trace)]
                    for key,c in terms:
                        assert type(c)==int and c>0
                        row=forms[key]
                        h=[u+c*v for u,v in zip(h,row)]
                    assert h==[0]*6,(r,i,j,h)
                    counts[2]+=1
            assert not required
            counts[int(children==0)]+=1
        check(tree,{},common(r,p,edges))
    return counts

if __name__=='__main__':
    centroid.test()
    data=json.loads(Path(__file__).with_name('affine.json').read_bytes())
    counts=proof(data)
    assert counts==[39,96,837]
    print('7 root representatives, 39 branches, 96 leaves, 837 exact linear identities')
    print('No invertible affine image of this specific solid is mono-unstable.')
