import json
from verify import load, check, exact, unique


def reject(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise AssertionError("accepted a bad input")


if __name__ == "__main__":
    d = load()
    v = exact()
    reject(lambda s: json.loads(s, object_pairs_hook=unique), '{"u0":1, "u0":2}')
    reject(check, [], v)
    reject(check, dict(d, extra=1), v)
    reject(check, {k: t for k, t in d.items() if k != "C1"}, v)
    for k, q in d.items():
        for t in [q - 1, q + 1, float(q), False, -q, "NaN"]:
            reject(check, {**d, k: t}, v)
    print("Rejected 100 malformed or altered records.")
