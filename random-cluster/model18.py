"""Exact four-arm obstruction.  Leaves 0..3. q=1/2. S is scaled by 16."""
from itertools import combinations, product
from fractions import Fraction as Q

def parts(s=(),n=4):
    if len(s)==n:
        yield s
    else:
        for i in range(max(s,default=-1)+2):
            yield from parts(s+(i,),n)
P=list(parts())
def canon(r):
    d={}
    return tuple(d.setdefault(a,len(d)) for a in r)
def merge(pi,a,b):
    return canon(pi[a] if x==pi[b] else x for x in pi)
def join(pi,rho):
    for i,j in combinations(range(4),2):
        if rho[i]==rho[j]:pi=merge(pi,i,j)
    return pi
def wiring(pi,rho):return 1<<(len(set(pi))-len(set(join(pi,rho))))
W=[[wiring(pi,rho) for pi in P] for rho in P]
def values(rho,k,M=128,A=4):
    # k red leaves, followed by 4-k blue ones.
    Z=sum(W[P.index(rho)])
    sz=max(rho.count(x) for x in set(rho))
    u=[i for i,x in enumerate(rho) if rho.count(x)==sz]
    r=sum(i<k for i in u)
    if sz==2 and len(u)==4:return (Z,16*M,0)
    if k==2:
        if sz==1:s,l=16,0
        if sz==2:s,l=(6 if r==1 else -72),r-1
        if sz==3:s,l=4,0
        if sz==4:s,l=32,0
    if k==3:
        if sz==1:s,l=A,0
        if sz==2:s,l=((48 if r==2 else -32)-5*A//2),(0 if r==2 else -1)
        if sz==3:s,l=((-144 if r==3 else 16)+4*A),(3 if r==3 else 0)
        if sz==4:s,l=48-11*A//2,0
    return Z,s,l
def table(k,split=1,M=128,A=4):
    # first bit 0 = unsplit, 1 = split apart. Multiply by 4 for up to two blank centres
    ans={}
    for bits in product((0,1),repeat=5):
        p=tuple(range(6))
        if not bits[0]:p=merge(p,4,5)
        for i,y in enumerate(bits[1:]):
            if y:p=merge(p,i,4 if i in [0,split] else 5)
        blank=len(set(p[4:])-set(p[:4]))
        ans[bits]=tuple((4>>blank)*x for x in values(canon(p[:4]),k,M,A))
    return ans
