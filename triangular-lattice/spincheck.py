"""Certify the spin decomposition of the local Pauli alphabet by integer arithmetic."""
from check15 import tens,axes
from itertools import product
from math import gcd

def insert(piv,x):
    # integral elimination, exact rank over Q
    x=list(x)
    for i in sorted(piv):
        if x[i]:
            v=piv[i]
            a,b=v[i],x[i]
            x=[a*t-b*u for t,u in zip(x,v)]
            g=gcd(*x)
            if g>1:x=[t//g for t in x]
    for j,t in enumerate(x):
        if t:
            piv[j]=x
            return True
    return False

def tensor(l,j):
    n=len(tens[l][0][1])
    order=[j]+[k for k in range(n) if k!=j]
    v=[0]*(3**n)
    for c,word in tens[l]:
        v[sum((t-1)*3**h for t,h in zip(word,order))]+=c
    return tuple(v)

def apply(t,g):
    # Generator of simultaneous rotations about coordinate g.
    a=(g+1)%3;b=(g+2)%3
    n=len(t);w=[0]*n
    for k,x in enumerate(t):
        if x==0:continue
        p=1
        while p<n:
            h=(k//p)%3
            if h==a:w[k+p*(b-a)]+=x
            if h==b:w[k+p*(a-b)]-=x
            p*=3
    return tuple(w)
def flat(t):return tuple(x for p in t for x in p)
def span(v):
    p={};L=[v]
    assert insert(p,flat(v))
    for t in L:
        for g in range(3):
            u=tuple(apply(c,g) for c in t)
            if insert(p,flat(u)):L.append(u)
    return L
def cas(t):return tuple(-sum(x) for x in zip(*(apply(apply(t,g),g) for g in range(3))))
def test():
    trio=[tensor('r',j) for j in range(3)]
    assert all(x-y+z==0 for x,y,z in zip(*trio))
    allwords={3:{},9:{},27:{}}
    for rank,labels in enumerate(('pw','sjv','qr','u')):
        v=tuple(tensor(l,j) for l in labels for j in range({'v':3,'r':2}.get(l,1)))
        d=2*rank+1
        L=span(v)
        assert len(L)==d
        for b in L:
            for t in b:
                assert cas(t)==tuple(rank*(rank+1)*q for q in t)
                assert insert(allwords[len(t)],t)
        # Products of the three generators on one template span all d x d matrices.
        op=span(tuple(u[0] for u in L))
        assert len(op)==d*d
        print('spin rank',rank,'copies',len(v),'joint orbit dimension',d,'algebra dimension',len(op))
    assert all(len(p)==d for d,p in allwords.items())
    print('PASS full basis dimensions 3, 9, 27 and r0-r1+r2=0')
if __name__=='__main__':test()
