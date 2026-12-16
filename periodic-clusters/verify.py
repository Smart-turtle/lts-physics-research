"""Exact two-way evaluation of the finite-periodic trial vectors."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent

if not __debug__:
    raise RuntimeError("Enable Python assertions")


def bonds(n):
    if n == 16:
        image = lambda x, y: x % 4 + 4 * (y % 4)
        assert len({image(x, y) for x in range(4) for y in range(4)}) == n
        edges = [(image(x, y), image(x + a, y + b)) for x in range(4)
                 for y in range(4) for a, b in [(1, 0), (0, 1)]]
    else:
        assert n == 21
        image = lambda x, y: (x + 5 * y) % 21
        for x in range(-4, 5):
            for y in range(-4, 5):
                if 0 < max(abs(x), abs(y), abs(x + y)) <= 4:
                    assert image(x, y) != 0
        shifts = [image(x, y) for x, y in [(1, 0), (0, 1), (-1, 1)]]
        assert shifts == [1, 5, 4]
        edges = [(i, (i + d) % n) for i in range(n) for d in shifts]
    assert all(0 <= i < n and 0 <= j < n and i != j for i, j in edges)
    assert len({tuple(sorted(e)) for e in edges}) == len(edges)
    return edges


def verify(n, count, expected, ceiling):
    edges = bonds(n)
    assert len(edges) == (32 if n == 16 else 63)
    words = np.arange(1 << n, dtype=np.int32)
    basis = words[np.bitwise_count(words) == n // 2]
    assert len(basis) == count
    index = np.full(1 << n, -1, dtype=np.int32)
    index[basis] = np.arange(count, dtype=np.int32)
    with np.load(HERE / f"trial{n}.npz", allow_pickle=False) as archive:
        a = archive["v"]
    assert a.dtype == np.int32 and a.shape == basis.shape
    v = a.astype(np.int64)
    assert 0 < int(np.abs(v).max()) <= 100000
    # Dot products of differences have terms bounded by (2 * 100000)^2.
    assert count * (2 * 100000)**2 < 2**63
    norm = int(v @ v)
    assert norm > 0
    numerator = 0
    for i, j in edges:
        flip = ((basis >> i) ^ (basis >> j)) & 1
        perm = index[basis ^ (flip << i) ^ (flip << j)]
        assert (perm >= 0).all()
        term = 2 * int(v @ v[perm]) - norm
        # Each non-trivial swap pair is visited once, with bit i initially set.
        mask = (1 << i) | (1 << j)
        left = np.flatnonzero((basis & mask) == (1 << i))
        right = index[basis[left] ^ mask]
        assert (right >= 0).all()
        diff = v[left] - v[right]
        # 2*(2ab - a^2 - b^2) = -2*(a-b)^2 on this unordered pair.
        assert term == norm - 2 * int(diff @ diff)
        numerator += term
    denominator = 4 * n * norm
    assert (numerator, denominator) == expected
    assert 100000 * numerator < ceiling * denominator
    print(f"{n} sites, {len(edges)} bonds, {count} coefficients: {numerator}/{denominator}")


if __name__ == "__main__":
    verify(16, 12870, (-2895483224320, 4150171395392), -69767)
    verify(21, 352716, (-399732434904387, 712542479903100), -56099)
