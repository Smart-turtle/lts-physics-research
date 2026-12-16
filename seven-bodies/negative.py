"""Exact supporting-plane bounds for the three axial gaps."""
from fractions import Fraction as Q

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def verify(cost, caps):
    x = [Q(57,100), Q(41,100), Q(343,1000)]
    v = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1)]
    d = [dot(u,x) for u in v]
    C = [sum(u[i]*(1/z**2-z) for u,z in zip(v,d)) for i in range(3)]
    M = [[sum(u[i]*u[j]*(1+2/z**3) for u,z in zip(v,d))
          for j in range(3)] + [Q(cost[i])] for i in range(3)]
    for i in range(3):
        M[i] = [a/M[i][i] for a in M[i]]
        for j in range(3):
            if j != i:
                M[j] = [a-M[j][i]*b for a,b in zip(M[j],M[i])]
    w = [row[3] for row in M]
    if min(w) <= 0:
        raise ArithmeticError(w)
    for i in range(3):
        if sum(u[i]*dot(w,u)*(1+2/z**3) for u,z in zip(v,d)) != cost[i]:
            raise ArithmeticError('gradient')
    bound = dot(cost,x) + dot(w,C) - dot(w,caps)
    if bound <= Q(1734,1000):
        raise ArithmeticError(bound)
    print(cost, 'lower bound >', (bound*10000).__floor__(), '/ 10000')

verify([1,2,1],[Q(1734,1000),Q(5234,1000),Q(8734,1000)])
verify([2,2,1],[Q(35,10),Q(70,10),Q(105,10)])
