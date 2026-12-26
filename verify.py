"""Enclose the two optimization constants and the explicit finite field family."""

import json, sys
from pathlib import Path
from flint import ctx, arb as R

ctx.prec = 256
FILE = Path(__file__).with_name("values.json")
UNIT = 10**11
SIZES = [2**i for i in range(1, 13)]


def require(ok):
    if not ok:
        raise ValueError("invalid record or inconclusive interval")


def unique(items):
    d = dict(items)
    require(len(items) == len(d))
    return d


def load(path=FILE):
    return json.loads(path.read_text(), object_pairs_hook=unique)


def root(r):
    def f(u):
        return u.exp() * (2 * u - 1) - u * u + r * (u**4 + 2 * u**3) / 6

    a, b = R(0), R(1)
    require(f(a) < 0 < f(b))
    for _ in range(190):
        q = (a + b) / 2
        if f(q) > 0:
            b = q
        elif f(q) < 0:
            a = q
        else:
            raise ValueError("uncertain bisection")
    u = a.union(b)
    C = u.exp() * (u.exp() - u + r * u**3 / 6) / u
    require(u.rad() < R("1e-50") and C.rad() < R("1e-50"))
    return u, C


def trial(m, u):
    d = m * m
    w = u / d
    P = (1 + w) ** (-d)
    odd = ((1 + w) ** m - (1 - w) ** m) / 2
    V = 1 + P * (m**3 - m + (d - 1) * w) * odd
    c2 = P * d * d * w
    require(V > c2 > 0)
    smallest = 2 * (V - c2) / (V + 1 + ((V - 1) ** 2 + 4 * c2).sqrt())
    result = d * smallest / P
    require(result.rad() < R("1e-33"))
    return result


def exact():
    x, r = root(0)
    u, c = root(1)
    return {"u0": x, "C0": r, "u1": u, "C1": c, **{str(m): trial(m, u) for m in SIZES}}


def check(obj, v):
    require(type(obj) == dict and obj.keys() == v.keys())
    for key, t in obj.items():
        require(
            type(t) == int and 0 < t < 5 * UNIT and abs(v[key] * UNIT - t) < R(1) / 2
        )


if __name__ == "__main__":
    require(len(sys.argv) <= 2)
    obj = load(Path(sys.argv[1]) if len(sys.argv) == 2 else FILE)
    v = exact()
    check(obj, v)
    for k, x in v.items():
        print(k, x.str(16))
