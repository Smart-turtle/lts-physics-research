"""Perturbation check independent of the affine-map condition number."""
from fractions import Fraction as F
from pathlib import Path
import centroid as c
import verify
import json
if not __debug__:raise RuntimeError('assertions required')

def scale(form,row):
    for x,y in zip(form,row):
        if y:
            s=F(x,y)
            assert s>0 and all(u==s*v for u,v in zip(form,row))
            return s
    raise ArithmeticError('zero row')
def compare(data):
    V,G,edges=c.geometry()
    p=[c.sub(v,G) for v in c.P]
    graph=set(edges)|{(j,i) for i,j in edges}
    row={(i,j):verify.bilinear(p[i],c.sub(p[j],p[i])) for i,j in graph}
    sense={ij:scale(verify.primitive(v),v) for ij,v in row.items()}
    square=[verify.bilinear(u,u) for u in p]
    bounds=[]
    for r,tree in enumerate(data):
        d=verify.common(r,p,edges)
        factors={f'root{i}':scale(d[f'root{i}'],c.sub(square[r],square[i])) for i in range(len(p)) if i!=r}
        def check(node,weights):
            for i,j,z in node['edges']:
                if type(z)==dict:check(z,{**weights,f'parent{i}_{j}':sense[i,j]})
                else:
                    a,t,terms=z
                    T=a*sense[i,j]+sum(b*weights.get(k,0) for k,b in terms)
                    bounds.append(t/T)
        check(tree,factors)
    assert len(bounds)==837
    print('minimum unscaled linear slack',min(bounds))
    return min(bounds)
def l1(x):return sum(abs(a) for a in x)
def movement(h):
    V,G,E=c.geometry()
    faces,_=c.hull()
    H=max(abs(t) for v in c.P for t in v)
    assert H==1000
    assert max(abs(t) for v in c.P for t in c.sub(v,G))<=1008
    n=len(c.P)
    # Form gradients of total six-volume and of 4V' (G'-G).
    grad=[F(0)]*(3*n)
    first=[[F(0)]*(3*n) for j in range(3)]
    err=[F(0)]*3
    vertex_remainder=18*H*h*h+6*h**3
    signs=[]
    for face in faces:
        u,v,w=(c.P[k] for k in face)
        if c.dot(c.cross(u,v),w)<0:
            face=face[::-1]
            u,v,w=w,v,u
        d=c.dot(c.cross(u,v),w)
        assert d>0
        a,b=c.sub(v,u),c.sub(w,u)
        for j,t in enumerate(c.P):
            if j in face:continue
            q=c.sub(t,u)
            normal=c.cross(a,b)
            size=-c.dot(normal,q)
            assert size>0
            nabla=(c.cross(b,q),c.cross(q,a),normal)
            lip=sum(map(l1,nabla))+l1(map(sum,zip(*nabla)))
            signs.append((size,lip*h+18*(2*H)*(2*h)**2+6*(2*h)**3))
        L=0
        for k,j in enumerate(face):
            N=c.cross(c.P[face[(k+1)%3]],c.P[face[(k+2)%3]])
            L+=l1(N)
            for m in range(3):
                idx=3*j+m
                grad[idx]+=N[m]
                for r in range(3):
                    first[r][idx]+=N[m]*(u[r]+v[r]+w[r]-4*G[r])+d*int(m==r)
        signs.append((d,L*h+vertex_remainder))
        for r in range(3):
            err[r]+=abs(u[r]+v[r]+w[r]-4*G[r])*vertex_remainder+3*h*(L*h+vertex_remainder)
    Vmin=V-l1(grad)*h-len(faces)*vertex_remainder
    assert Vmin>0
    cent=max((h*l1(row)+e)/(4*Vmin) for row,e in zip(first,err))
    return min(a-b for a,b in signs),cent
def test():
    data=json.loads(Path(__file__).with_name('affine.json').read_bytes())
    assert verify.proof(data)==[39,96,837]
    margin=compare(data)
    h=F(1,1000)
    face,g=movement(h)
    assert face>77000 and g<F(18,10000)
    delta=h+g
    assert 12*1008*delta+6*delta**2<34<36<margin
    print('All face signs and 837 linear obstructions survive a coordinate error of 1/1000.')
if __name__=='__main__':test()
