"""Exhaust the difference groups of (21) on rational examples; compare against
left and right singular subspaces, independently computed from a purification."""
from fractions import Fraction as F
import itertools as it
from collections import defaultdict,Counter
import numpy as np
from nearaudit import gap,coefficient,rand,coeff,names

terms={tuple(sorted(names.index(i) for i in k)):(k,g) for k,g in coeff.items()}
def cut(x,S):
    return tuple(x[i] for i in S)
def examples():
    yield "bit", (3,3,3,2), {(a,a,a,0):1 for a in range(2)}
    yield "parity",(3,3,3,3),{(a,c,d,a^c^d):1 for a,c,d in it.product(range(2),repeat=3)}
    yield "shared",(4,4,4,4),{(a,c,d,b):i*j*k*t for a,i in enumerate([3,2])
        for c,j in enumerate([1,3]) for d,k in enumerate([2,3])
        for b,t in [(0,1),(c+1,2)]}|{(2,2,2,0):2,(2,2,2,1):5}
    yield "three",(5,5,4,4),{(a,c,0,c):i*j for a,i in enumerate([1,2])
        for c,j in enumerate([1,4])}|{(2,2,1,1):7,(3,3,2,0):2,(3,3,2,2):9}
    yield "both",(3,3,3,6),{(a,c,d,2*c+d):i*j*k for a,i in enumerate([4,3])
        for c,j in enumerate([2,1]) for d,k in enumerate([1,3])}

def check_psd(A):
    # Rational symmetric elimination without inexact pivots
    H=[row.copy() for row in A]
    n=len(H)
    rank=0
    for i in range(n):
        r=H[i][i]
        assert r>=0
        if r==0:
            assert not any(H[i][i:])
            continue
        rank+=1
        for j in range(i+1,n):
            if H[i][j]:
                t=H[i][j]/r
                for k in range(j,n):
                    H[j][k]=H[k][j]=H[j][k]-t*H[i][k]
    return rank

def check_case(name,dims,mass,rng):
    states=list(mass)
    out=list(it.product(*map(range,dims)))
    z=np.zeros(dims+(len(mass)+1,),complex)
    prob=np.array([mass[s] for s in states])
    root=np.sqrt(prob/prob.sum())
    for i,s in enumerate(states):
        z[s+(i,)]=root[i]
    assert abs(gap(z))<1.e-11
    present={J:{cut(s,J) for s in states} for J in terms}
    masks={x:{J:cut(x,J) not in present[J] for J in terms} for x in out}
    cost={x:sum(g*masks[x][J] for J,(k,g) in terms.items()) for x in out}
    assert min(cost.values())>=0
    groups=defaultdict(list)
    for i,s in enumerate(states):
        for x in out:
            K=tuple(j for j in range(4) if x[j]!=s[j])
            groups[K,cut(s,K),cut(x,K)].append((i,x))
    counts=Counter()
    blocks=[]
    for (K,u,w),inds in groups.items():
        n=len(inds)
        # Use the raw weights p_s and evaluate on amplitudes divided by sqrt(p_s).
        p=[int(prob[i]) for i,x in inds]
        A=[[F(p[i]*cost[inds[i][1]]) if i==j else F(0) for j in range(n)] for i in range(n)]
        for J,(k,g) in terms.items():
            if not set(K).issubset(J):continue
            blocks_J=defaultdict(list)
            for t,(i,x) in enumerate(inds):
                blocks_J[cut(states[i],J)].append(t)
            for members in blocks_J.values():
                if not masks[inds[members[0]][1]][J]:continue
                assert all(masks[inds[t][1]][J] for t in members)
                den=sum(p[t] for t in members)
                for i in members:
                    for j in members:A[i][j]-=F(g*p[i]*p[j],den)
        counts['rank']+=check_psd(A)
        counts['dim']+=n
        counts['groups']+=1
        counts['singleton']+=len(K)==1
        if any(any(row) for row in A):
            B=np.array(A,float)/np.sqrt(np.outer(p,p))
            blocks.append(([x+(i,) for i,x in inds],B))
    assert counts['dim']==np.prod(dims)*len(mass)
    worst=0.
    for mode in range(8):
        v=rand(rng,z.shape)
        if mode<4:
            for i,s in enumerate(states):
                mask=np.ones(dims,bool)
                for j in range(4):
                    if j!=mode:
                        shape=[1]*4
                        shape[j]=dims[j]
                        mask&=(np.arange(dims[j]).reshape(shape)==s[j])
                v[...,i]*=mask
            v[...,-1]=0
        if mode==4:v[...,:-1]=0
        v/=np.linalg.norm(v)
        b=sum(cost[x]*abs(v[x+(-1,)])**2 for x in out)
        for ions,B in blocks:
            a=np.array([v[t] for t in ions])
            b+=np.vdot(a,B@a).real
        q=sum(g*coefficient(z,v,k)[0] for k,g in coeff.items())
        assert abs(q-b)<5.e-11,(name,q,b)
        def f(t):return (gap(z+t*v)+gap(z-t*v)-2*gap(z))/(2*t*t)
        x,y=.00075,.00006
        numeric=(f(y)-f(x))/(2*np.log(x/y))
        worst=max(worst,abs(q-numeric))
        assert abs(q-numeric)<.001,(q,numeric)
    print(name,dict(counts),'max log coefficient discrepancy',worst)
    return counts
def main():
    if not __debug__:raise RuntimeError("enable checks")
    rng=np.random.default_rng(1993)
    total=Counter()
    for name,dims,mass in examples():
        total+=check_case(name,dims,mass,rng)
    print('rational congruence checks, total',dict(total))
if __name__=="__main__":main()
