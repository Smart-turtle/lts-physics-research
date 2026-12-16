"""Bound the mixed squared distance on intervals in t=b**(1/5)."""
from fractions import Fraction as Q


def gamma(t):
    return (1+t)/sum(t**i for i in range(5))


def upper(g):
    lo, hi = Q(0), Q(1)
    for _ in range(26):
        m = (lo+hi)/2
        if m**3 < g**2:
            lo = m
        else:
            hi = m
    return hi


def check(l, r):
    # gamma decreases and t^3 gamma increases.
    G = upper(gamma(l))
    L = 2/(r**3*gamma(r))-3
    U = G+(1+r**5)*r**5*(4*G-1)
    if l > 0:
        U = min(U, G*(1+(1+1/l**5)*r**2))
    if U <= 1:
        return True
    if l == 0:
        return False
    R = 1-L/(2+1/l**5)
    return R <= 0 or U**3*R**2 <= 1


if __name__ == '__main__':
    # For t<=1/2 use the elementary small-t estimate in positive.md.
    n = 1024
    for i in range(n//2, n):
        if not check(Q(i,n), Q(i+1,n)):
            raise ArithmeticError(i)
    print('Passed', n//2, 'intervals covering 1/2 <= t <= 1.')
