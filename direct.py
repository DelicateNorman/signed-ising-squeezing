"""Direct amplitudes and complementing quadrature checks."""

from itertools import combinations
from math import comb
import numpy as np
import mpmath as mp
from verify import load, UNIT, SIZES


def brute(th):
    n = len(th)
    ids = np.arange(2**n)[:, None]
    bits = 1 << np.arange(n)
    flip = ids ^ bits
    z = 1 - 2 * ((ids & bits) > 0).astype(int)
    state = np.exp(-0.25j * np.einsum("ij,jk,ik->i", z, th, z)) / np.sqrt(2**n)
    X = np.sum(state[flip], axis=1)
    Y = np.sum(-1j * z * state[flip], axis=1)
    Z = z.sum(1) * state
    assert abs(np.vdot(Y, state)) + abs(np.vdot(Z, state)) < 1.0e-11
    return (
        np.array([np.vdot(state, X).real, np.vdot(Y, Y).real, np.vdot(Y, Z).real]) / n
    )


def orders(th):
    n = len(th)
    p = np.cos(th).prod(1)
    t = np.tan(th)
    groups = [{} for _ in range(n)]
    for i in range(n):
        neighbors = np.flatnonzero(th[i] != 0)
        for k in range(len(neighbors) + 1):
            for s in combinations(neighbors, k):
                idx = tuple(sorted(s + (i,))) if k % 2 == 0 else s
                groups[k][idx] = groups[k].get(idx, 0) + p[i] * np.prod(t[i, list(s)])
    V = np.array([sum(v * v for v in h.values()) for h in groups]) / n
    d = int(np.count_nonzero(th, axis=1).max())
    for k in range(1, d + 1):
        assert V[k] >= sum(groups[k].values()) ** 2 / (n * n * comb(d, k)) - 1.0e-12
    return np.array([p.mean(), V.sum(), np.mean(p * t.sum(1))]), V


def spins():
    rng = np.random.default_rng(14726)
    tests = []
    for n in range(3, 10):
        for j in range(10):
            y = np.triu(
                rng.uniform(-1.55, 1.55, (n, n)) * (rng.random((n, n)) < 0.6), 1
            )
            tests.append(y + y.T)
    z = np.zeros((8, 8))
    z[:2, 2:5] = 0.4
    z[0, 2] = -0.4
    tests.append(z + z.T)
    p, V = orders(tests[-1])
    assert V[3] < 1.0e-28 and abs(p[-1]) > 0.1
    for th in tests:
        assert np.max(abs(orders(th)[0] - brute(th))) < 2.0e-12
    print(
        "Direct state vectors agreed in 71 signed examples, including exact triple cancellation."
    )


def high_precision():
    mp.mp.dps = 85
    d = load()
    for r in [0, 1]:

        def value(x):
            return mp.exp(x) * (mp.exp(x) - x + r * x**3 / 6) / x

        u = mp.findroot(lambda t: mp.diff(value, t), (0.54, 0.62))
        assert abs(d["u" + str(r)] - u * UNIT) < 0.5
        assert abs(d["C" + str(r)] - value(u) * UNIT) < 0.5
    for m in SIZES:
        N = m**3
        D = m * m
        t = mp.sqrt(u) / m
        z = (1 + t * t) ** (-D)
        # Sum binomial terms with a recurrence.
        H = mp.mpf(0)
        a = mp.mpf(1)
        for j in range(1, m + 1):
            a *= t * t * (m - j + 1) / j
            if j % 2:
                H += a
        yy = 1 + z * (N - m + (D - 1) * t * t) * H
        yz = D * t * mp.sqrt(z)
        val = mp.eigsy(mp.matrix([[yy, yz], [yz, 1]]), eigvals_only=True)[0]
        assert abs(d[str(m)] - UNIT * D * val / z) < 0.5
    print(
        "Numerical differentiation, binomial sums and eigensolvers matched 16 rounded values."
    )


if __name__ == "__main__":
    spins()
    high_precision()
