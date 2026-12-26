"""Enumerate common neighbors in the explicit construction and all eight-spin sign patterns."""

from itertools import product, combinations
from fractions import Fraction as F
import numpy as np


def adj(m):
    # Polynomial representatives for the fields of two, four and eight elements.
    poly = {2: 0b11, 4: 0b111, 8: 0b1011}[m]

    def mult(i, j):
        v = 0
        while j:
            if j & 1:
                v ^= i
            j >>= 1
            i <<= 1
            if i >= m:
                i ^= poly
        return v

    mat = np.zeros((m**3, m**3), dtype=np.int64)
    for i, (a, b, z) in enumerate(product(range(m), repeat=3)):
        for c, e in product(range(m), repeat=2):
            w = z ^ 1 ^ mult(a, e) ^ mult(b, c)
            mat[i, (c * m + e) * m + w] = 1
    return mat


def verify_graph(m):
    a = adj(m)
    assert np.all(a == a.T) and np.all(np.diag(a) == 0)
    assert np.all(a.sum(1) == m * m)
    B = np.arange(len(a)) // m
    same = B[:, None] == B
    assert np.all((a * same).sum(1) == 1)
    assert np.all(a @ a == (1 - same) * m + np.eye(len(a), dtype=np.int64) * (m * m))


def sign_classes():
    A = adj(2)
    E = list(zip(*np.nonzero(np.triu(A))))
    assert len(E) == 16
    count = 1 << 16
    y = 1 - 2 * ((np.arange(count)[:, None] >> np.arange(16)) & 1)
    S = np.zeros((count, 8, 8), dtype=np.int64)
    for k, (i, j) in enumerate(E):
        S[:, i, j] = S[:, j, i] = y[:, k]
    r = S @ S
    n0 = np.zeros(count, dtype=np.int64)
    n1 = n0.copy()
    for i, j in combinations(range(8), 2):
        if A[i, j]:
            n1 += r[:, i, j]
        else:
            n0 += r[:, i, j]
    return np.unique(np.c_[y.sum(1) ** 2, n0, n1], axis=0, return_counts=True)


def signs():
    cls, cnt = sign_classes()
    t = F(3, 8)
    w = t * t
    p2 = (1 + w) ** (-4)
    assert len(cls) == 162 and sum(cnt) == 65536
    winner = 0
    for row, n in zip(cls, cnt):
        t2, a, b = map(int, row)
        V = 1 + p2 * w / 4 * (a + (1 + w) * b)
        C = p2 * w * t2 / 16
        # Test whether the smaller eigenvalue lies below or above 29/100.
        z = F(29, 100)
        det = (V - z) * (1 - z) - C
        if t2 == 256:
            assert det < 0
            winner += int(n)
        else:
            assert det > 0
    assert winner == 2
    print("All 65,536 eight-spin sign patterns checked over 162 exact score classes.")


if __name__ == "__main__":
    for m in (2, 4, 8):
        verify_graph(m)
    print("Checked all vertices and pairs for m = 2, 4, 8.")
    signs()
