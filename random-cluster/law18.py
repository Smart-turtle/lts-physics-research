"""Build and re-read distributions on eight boundary vertices using only rational arithmetic."""
from model18 import P,W,parts,canon,values,merge,table,Q,product,combinations
from pathlib import Path
from functools import lru_cache
import json

den=2**14
delta=Q(1,2**20)
dust=Q(1,2**34)
blocks=list(parts(n=8))
assert len(blocks)==4140
def solve(B):
    A=[list(map(Q,row))+list(map(Q,z)) for row,z in zip(W,B,strict=True)]
    for i in range(15):
        r=next(j for j in range(i,15) if A[j][i])
        A[i],A[r]=A[r],A[i]
        A[i]=[t/A[i][i] for t in A[i]]
        for j in range(15):
            if i!=j:A[j]=[a-b*A[j][i] for a,b in zip(A[j],A[i],strict=True)]
    for i,row in enumerate(A):assert row[:15]==[int(i==j) for j in range(15)]
    return [r[15:] for r in A]
def encode(pi,b):
    return canon(pi+(4,4 if b&2 else 5,6,6 if b&1 else 7))
@lru_cache(None)
def outcomes(rho):
    # Directly impose the wires with an independent 8-element union procedure.
    pairs=[(i,j) for i,j in combinations(range(4),2) if rho[i]==rho[j]]
    def column(pi):
        g=list(pi);v=1
        for i,j in pairs:
            a,b=g[i],g[j]
            if a!=b:
                v*=2
                for r in range(8):
                    if g[r]==b:g[r]=a
        return v,2*int(g[4]==g[5])+int(g[6]==g[7])
    return [column(pi) for pi in blocks]
def target(k,rho):
    z,s,l=values(rho,k,128,4)
    t=Q((128 if k==2 else 64)*l,den)
    c=(s-delta*z)/den**2
    return [Q(z,4)+v for v in [c,-t-c,t-c,c]]
def build(k):
    B=[]
    for rho in P:
        t=target(k,rho)
        for m,i in outcomes(rho):t[i]-=dust*m
        B.append(t)
    T=solve(B)
    h={pi:dust for pi in blocks}
    for pi,r in zip(P,T):
        for b,v in enumerate(r):
            assert v>Q(1,8)
            h[encode(pi,b)]+=v
    assert sum(h.values())==15
    return h
def readback(h,k):
    results={}
    assert set(h)==set(blocks) and min(h.values())>0 and sum(h.values())==15
    for rho in P:
        a=[Q(0)]*4
        for pi,(w,b) in zip(blocks,outcomes(rho),strict=True):a[b]+=w*h[pi]
        assert a==target(k,rho)
        z=sum(a)
        assert a[0]==a[3]
        l=den*(a[2]+a[3]-z/2)/(128 if k==2 else 64)
        s=den**2*(a[3]-z/4)+delta*z
        results[rho]=(z,s,l)
    return results
def maskcheck(k,res):
    for j in [1,2,3]:
        T=table(k,j,128,4)
        for u in product(range(2),repeat=5):
            # Compute the partition by reachability, including unoccupied centres.
            faces=[(4,5)]*(1-u[0])+[(i,4 if i in (0,j) else 5) for i in range(4) if u[i+1]]
            R=[[int(i==l or (i,l) in faces or (l,i) in faces) for i in range(6)] for l in range(6)]
            for m,i,l in product(range(6),repeat=3):R[i][l]|=R[i][m]&R[m][l]
            idx=[r.index(1) for r in R]
            power=2-sum(idx[i]==i for i in (4,5))
            rho=tuple(sorted(set(idx[:4])).index(x) for x in idx[:4])
            assert tuple(x*2**power for x in res[rho])==T[u]
            assert 0<T[u][0]<=188
        # Direction signs and zero score at the reference point.
        total=[sum(v[b] for u,v in T.items() if not u[0]) for b in range(3)]
        assert total==[1634,0,0]
        for i in range(4):
            grad=[sum(v[b] for u,v in T.items() if not u[0] and u[i+1]) for b in [1,2]]
            assert grad[0]==0 and grad[1]*(1 if i<k else -1)>0
def main():
    for k in [2,3]:
        h=build(k)
        data={'default':str(dust),'total':'15','large':{''.join(map(str,x)):str(v) for x,v in h.items() if v!=dust}}
        f=Path('law%d.json'%k)
        if not f.exists():f.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n',encoding='ascii')
        saved=json.loads(f.read_bytes());assert saved==data
        h={pi:Q(saved['large'].get(''.join(map(str,pi)),saved['default'])) for pi in blocks}
        maskcheck(k,readback(h,k))
        print('red',k,'support',len(h),'min',min(h.values()),'nondefault',len(data['large']),'all wirings, 96 masks, derivatives OK')
if __name__=='__main__':main()
