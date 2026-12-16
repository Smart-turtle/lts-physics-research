"""Exact labelled-edge checks. Python standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import prod

q = Q(10, 39)
A, B = "star", "triangle"

def check(ok):
    if not ok:
        raise ArithmeticError("three-terminal verification failed")

def network(parts):
    n, edges = 3, []
    for shape in parts:
        if shape == A:
            edges.extend((i, n, Q(2)) for i in range(3))
            n += 1
        else:
            check(shape == B)
            edges.extend((i, (i + 1) % 3, Q(3, 5)) for i in range(3))
    return n, edges

def configs(*parts):
    n, edges = network(parts)
    for bits in product((0, 1), repeat=len(edges)):
        labels, weight = list(range(n)), Q(1)
        for include, (i, j, z) in zip(bits, edges):
            if include:
                labels = [labels[i] if x == labels[j] else x for x in labels]
                weight *= z
        yield labels, weight

def zeta(shape):
    total = [Q(0)] * 5
    for labels, weight in configs(shape):
        terminal = labels[:3]
        weight *= q ** (len(set(labels)) - len(set(terminal)))
        # A terminal partition refines the cut i | others iff i is isolated.
        indicators = [True] + [terminal.count(terminal[i]) == 1 for i in range(3)]
        indicators.append(len(set(terminal)) == 3)
        for j, ok in enumerate(indicators):
            if ok:
                total[j] += weight
    return total

def Z(left, right):
    return sum(w * q**len(set(labels)) for labels, w in configs(left, right))

def main():
    u, v = zeta(A), zeta(B)
    check([x / u[1] for x in u] == [Q(64,25), 1, 1, 1, Q(61,100)])
    check([x / v[1] for x in v] == [Q(64,25), 1, 1, 1, Q(5,8)])
    weights = [prod(q-k for k in range(d)) for d in (1,2,2,2,3)]
    for left, right in product((A,B), repeat=2):
        direct = Z(left, right)
        inner = sum(a*b*c for a,b,c in zip(zeta(left), zeta(right), weights))
        check(inner == direct)
        print(left, right, direct)
    det = Z(A,A)*Z(B,B) - Z(A,B)**2
    check(det == Q(70924857344,3176643673125) and det > 0)
    print("strictly positive determinant", det)

if __name__ == "__main__":
    main()
