"""Two integer calculations for the ten-vertex auxiliary inequality."""
from collections import defaultdict
from itertools import product
from math import prod

BASE = 1 << 24
LEFT = (0, 1, 3, 4, 5, 9)
ROWS = {2: (1024, 1024, 0, 16384, 64, 64)}
for r in (6, 7, 8):
    ROWS[r] = (262144, 262144, 1024, 262144, 64, 64)


def category(x, y, z, w):
    if x == y or z == w:
        return 2 * int(x == y) + int(z == w)
    if (x == z and y == w) or (x == w and y == z):
        return 4
    return 0


def edge_recursion():
    # Keep the entire labelled partition, suppressing redundant branches.
    edges = [(i, j, f) for j, row in ROWS.items()
             for i, f in zip(LEFT, row) if f]
    assert len(edges) == 23
    totals = [0] * 5

    def visit(k, labels, weight):
        if k == len(edges):
            totals[category(*labels[:4])] += weight
            return
        a, b, f = edges[k]
        first, second = labels[a], labels[b]
        if first == second:
            visit(k + 1, labels, weight * (BASE + f))
        else:
            visit(k + 1, labels, weight * BASE)
            joined = tuple(first if t == second else t for t in labels)
            visit(k + 1, joined, weight * BASE * f)

    visit(0, tuple(range(10)), 1)
    return totals


def star_transfer():
    # The three identical stars can be forgotten after their arms are processed.
    # The final star, at terminal 2, is kept as the seventh active vertex.
    states = {tuple(range(6)): 1}
    for right in (6, 7, 8, 2):
        factors = ROWS[right]
        allowed = [i for i, f in enumerate(factors) if f]
        subsets = []
        for bits in product((0, 1), repeat=len(allowed)):
            chosen = [i for i, flag in zip(allowed, bits) if flag]
            coeff = prod(factors[i] for i in chosen)
            subsets.append((chosen, coeff * BASE**(len(allowed) - len(chosen))))
        new = defaultdict(int)
        for blocks, weight in states.items():
            for selected, coeff in subsets:
                used = {blocks[i] for i in selected}
                tag = min(used, default=6)
                merged = tuple(tag if t in used else t for t in blocks)
                if right == 2:
                    merged += (tag,)
                new[merged] += weight * coeff * BASE**len(used)
        states = new
    totals = [0] * 5
    # LEFT positions 0,1,2 store vertices 0,1,3. Position 6 holds vertex 2.
    for d, weight in states.items():
        totals[category(d[0], d[1], d[6], d[2])] += weight
    return totals


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    a = edge_recursion()
    assert a == star_transfer() and min(a) > 0
    n, v, u, w, cross = a
    total = sum(a)
    cov = (n + cross) * w - u * v
    aux = BASE * cross * total - (BASE - 1) * cov
    assert cov > 0 and aux < 0
    print("Both integer methods agree: C > 0, D < 0.")
    print("C", cov / total**2, "D/P", aux / (BASE * cross * total))


if __name__ == "__main__":
    main()
