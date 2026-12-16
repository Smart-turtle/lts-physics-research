"""Geometric checks for translation counting, quotient injectivity, and a commutator test."""
import numpy as np
from collections import Counter
from itertools import product,combinations
from fractions import Fraction as Q
def disp(i,j):
    d=(j[0]-i[0],j[1]-i[1])
    return max(d,tuple(-x for x in d))
def norm(t):return max(abs(t[0]),abs(t[1]),abs(t[0]+t[1]))
def verify():
    v=[(1,0),(0,1),(1,-1)]
    def wrap(i,u):
        return ((i[0]+u[0])%4,(i[1]+u[1])%5)
    wt=Counter(disp(i,wrap(i,u)) for i in product(range(4),range(5)) for u in v)
    print('4 by 5 closed rectangle, separation counts',sorted(wt.items()))
    assert wt[(3,0)]==5 and wt[(0,4)]==4 and wt[(1,-1)]==12 and sum(wt.values())==60
    assert sum(wt[t] for t in v)==43
    small=[(x,y) for x,y in product(range(-6,7),repeat=2) if 0<norm((x,y))<=6 and x%3==0 and (x+2*y)%9==0]
    assert len(small)==6 and {norm(t) for t in small}=={6}
    assert max(2*2,5)<min(map(norm,small))
    # For diameter 2 a point cannot be close to both members of any identified pair.
    for u in small:
        assert all(not(norm(i)<=2 and norm(disp(u,i))<=2) for i in product(range(-2,3),repeat=2))
    j=1j
    I,X,Y,Z=map(np.array,([[1,0],[0,1]],[[0,1],[1,0]],[[0,-j],[j,0]],[[1,0],[0,-1]]))
    def tensor(*A):
        p=np.array([[1]])
        for x in A:p=np.kron(p,x)
        return p
    swap=np.eye(4,dtype=int)[[0,2,1,3]]
    assert np.array_equal(sum(tensor(P,P) for P in [X,Y,Z]),2*swap-np.eye(4))
    W=tensor(X,Y)-tensor(Y,X)
    left=1j*tensor(Z,I)
    right=1j*tensor(I,Z)
    mixed=lambda P,Q:P.conj().T@Q+Q.conj().T@P
    assert np.array_equal(mixed(left,W),2*(tensor(X,X)+tensor(Y,Y)))
    assert np.array_equal(mixed(left,W),-mixed(right,W))
    assert not mixed(tensor(W,I),1j*tensor(I,I,Z)).any()
    # Compare a three-spin Hamiltonian evaluated from all three Pauli matrices to bit swaps.
    H=np.zeros((8,8),complex); T=np.zeros((8,8),int)
    for a,b in combinations(range(3),2):
        for P in [X,Y,Z]:
            H+=tensor(*[P if t in (a,b) else I for t in range(3)])
        for k in range(8):
            t=((k>>a)^(k>>b))&1
            T[k,k]-=1
            T[k,k^(t<<a)^(t<<b)]+=2
    assert np.array_equal(H,T)
    q=Q(-161418036384925,288132668711172)
    b=Q(-54486669,10**8)
    assert b-q>Q(1,100)
    print('width floor with that upper endpoint',b-q,float(b-q),'required upper at most',float(q+Q(1,100)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions disabled")
    verify()
