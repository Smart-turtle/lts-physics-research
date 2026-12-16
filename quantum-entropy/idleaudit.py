"""Check the support and kernel projectors in (22)-(24), with genuine quantum memory."""
import numpy as np
from nearaudit import random_iso,rand,mat,names,coeff,gap,apply,coefficient

def example(rng,kind):
    # For every tag i use an A x E1 pair, a C x B1 x E2 state and
    # an independent D x B2 x E3 state. Embed B1 x B2 isometrically in B.
    ext=1 if kind==0 else 2
    dims=[4,4,4,5,3*ext*ext+1]
    z=np.zeros(dims,complex)
    offset=0
    for i,n in enumerate([2,1]):
        A=rand(rng,(n,n))
        C=rand(rng,(n,2,ext))
        D=rand(rng,(n,2,ext))
        B=random_iso(rng,5,4).reshape((5,2,2))
        p=.29 if i==0 else .71
        if kind==2:
            # tag one has a singular B state
            if i==1:B=random_iso(rng,5,1).reshape(5,1,1);C=rand(rng,(n,1,ext));D=rand(rng,(n,1,ext))
        w=np.einsum('ax,ciy,djz,bij->acdbxyz',A,C,D,B).reshape((n,n,n,5,-1))
        tag=slice(0,2) if i==0 else slice(2,3)
        z[tag,tag,tag,:,offset:offset+w.shape[-1]]=np.sqrt(p)*w
        offset+=w.shape[-1]
    assert abs(gap(z))<1.e-11
    return apply(random_iso(rng,dims[-1],dims[-1]),z,4)

def projections(z):
    out={}
    for J in coeff:
        u,d,vh=np.linalg.svd(mat(z,J),full_matrices=False)
        r=d>1.e-10
        out[J]=(u[:,r],vh[r].conj().T)
    return out

def run(z,rng):
    stats=projections(z)
    total=0
    full=0*z
    hk=[]
    sel=np.indices(z.shape[:3])
    for k in range(8):
        L=set(j for i,j in enumerate('acd') if (k>>i)&1)
        mask=np.all((sel==3)==np.array([j in L for j in 'acd'])[:,None,None,None],axis=0)
        v=rand(rng,z.shape)*mask[...,None,None]
        v/=np.linalg.norm(v)
        full+=v/np.sqrt(8)
        direct=0
        q={};b={}
        for J,(left,right) in stats.items():
            Y=mat(v,J)
            T=(Y@right)@right.conj().T
            Q=Y-left@(left.conj().T@Y)
            q[J]=np.linalg.norm(Q)**2
            b[J]=np.linalg.norm(T)**2
            direct+=coeff[J]*np.linalg.norm(Q-(Q@right)@right.conj().T)**2
        assert direct>=-1.e-10
        total+=direct/8
        if not k:continue
        U=sum(g*(1. if L.intersection(J) else q[J]) for J,g in coeff.items())
        V=-sum(g*b[J] for J,g in coeff.items() if L.issubset(J))
        assert abs(direct-U-V)<1.e-10
        assert min(U,V)>-1.e-10
        key=''.join(sorted(L))
        for j,p,r in [('a','ac','ad'),('c','ac','cd'),('d','ad','cd')]:
            assert b[p]+b[r]<=b['acd']+b[j]+1.e-10
        checks={'acd':0.,'ac':1+q['bd'],'ad':1+q['bc'],'cd':2-q['ab'],
            'a':3*q['cd']+q['bc']+q['bd']-q['bcd'],
            'c':3*q['ad']-q['ab']+q['bd'],'d':3*q['ac']-q['ab']+q['bc']}
        assert abs(U-checks[key])<1.e-10
        if len(L)==2:assert direct>=1-1.e-10
        hk.append(direct)
    c=sum(g*coefficient(z,full,J)[0] for J,g in coeff.items())
    assert abs(c-total)<1.e-10
    # Arbitrary superpositions of the eight classes and non-real tangent vectors.
    tangent=0*z
    for j in range(3):
        O=np.zeros((4,4),complex)
        O[3]=rand(rng,(4,))
        tangent+=apply(O,z,j)
    s=sum(g*coefficient(z,tangent,J)[0] for J,g in coeff.items())
    assert abs(s)<1.e-10
    def f(t):return (gap(z+t*full)+gap(z-t*full)-2*gap(z))/(2*t*t)
    x,y=.0006,.00005
    obs=(f(y)-f(x))/(2*np.log(x/y))
    assert abs(c-obs)<.002,(c,obs)
    return min(hk),abs(c-obs)
def main():
    if not __debug__:raise RuntimeError("enable checks")
    rng=np.random.default_rng(105)
    a=[run(example(rng,k),rng) for k in range(3) for _ in range(4)]
    print('quantum extensions, groups, smallest observed nonempty-group coefficient, max error',
          len(a),len(a)*8,np.min(a,axis=0)[0],np.max(a,axis=0)[1])
if __name__=='__main__':main()
