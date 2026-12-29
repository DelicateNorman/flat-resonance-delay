"""Exact checks of two finite, rounded witnesses. Run with Python and python-flint."""

import json
from fractions import Fraction as Q
from pathlib import Path

from flint import fmpz_poly as Poly

X = Poly([0, 1])
UNIT = 10**15


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def tiny(z):
    """Enclose arctan(z) in integer units of 1/UNIT, 0 <= z <= 1/2."""
    require(0 <= z <= Q(1, 2), "argument")
    n = 36
    total = sum((-1) ** k * z ** (2 * k + 1) / (2 * k + 1) for k in range(n))
    low = (total * UNIT).__floor__()
    high = ((total + z ** (2 * n + 1) / (2 * n + 1)) * UNIT).__ceil__()
    return low, high


def minus(u, v):
    return u[0] - v[1], u[1] - v[0]


def times(a, p):
    return a * p[0], a * p[1]


# Machin's identity for pi/4.
QUARTER = minus(times(4, tiny(Q(1, 5))), tiny(Q(1, 239)))


def atan(z):
    if z < 0:
        return minus((0, 0), atan(-z))
    if z <= Q(1, 2):
        return tiny(z)
    if z >= 2:
        return minus(times(2, QUARTER), tiny(1 / z))
    return minus(QUARTER, atan((1 - z) / (1 + z)))


def reverse(p, d):
    return Poly([p[j] for j in range(d, -1, -1)])


def positive(p, h):
    """Bernstein sign test on [-h,h] by exact dyadic subdivision."""
    d = p.degree()
    # r(t) = (1+t)^d p(-h + 2h*t/(1+t))
    r = reverse(reverse(p(2 * h * X - h), d)(1 + X), d)
    stack = [(r, 0)]
    leaves = 0
    while stack:
        r, depth = stack.pop()
        require(r[0] > 0 and r[d] > 0, "nonpositive endpoint")
        if all(a >= 0 for a in r):
            leaves += 1
            continue
        require(depth < 24, "subdivision limit")
        left = reverse(reverse(r, d)(1 + 2 * X), d)
        right = r(1 + 2 * X)
        stack.extend([(left, depth + 1), (right, depth + 1)])
    return leaves


def check(data, mirror, flip=False, t=80, ripple=10, target=None):
    h = data["half_band"]
    rows = data["sites"]
    require(type(h) is int and h > 0 and len(rows) == 33, "dimensions")
    p = Poly([1])
    z = Poly([])
    den = Poly([1])
    num = Poly([])
    lo = hi = 0
    for j, (a, y) in enumerate(rows):
        require(type(a) is int and type(y) is int and y > 0, "width")
        sign = (-1) ** j
        if flip and j == 16:
            sign = -sign
        for c in [a, -4 * h - a] if mirror else [a]:
            w = X - c
            p, z = p * w + sign * y * z, z * w - sign * y * p
            factor = w * w + y * y
            num, den = num * factor + 2 * y * den, den * factor
            l, r = minus(atan(Q(h - c, y)), atan(Q(-h - c, y)))
            lo += l
            hi += r
    require(p * p + z * z == den, "determinant identity")
    if target is not None:
        require(lo > target * UNIT, "claimed product")
    # mean D = P / h, where P = integral D / 2.
    tests = [
        100 * h * UNIT * num - (100 - ripple) * hi * den,
        (100 + ripple) * lo * den - 100 * h * UNIT * num,
        100 * z * z - t * den,
    ]
    return lo, hi, [positive(poly, h) for poly in tests]


def main():
    data = json.loads(Path(__file__).with_name("train.json").read_text())
    for mirror, target in [(False, 86), (True, 86)]:
        lo, hi, counts = check(data, mirror, target=target)
        print("mirror", mirror, "P in", [lo, hi], "/", UNIT, "leaves", counts)
    for kw in [{"flip": True}, {"t": 90}, {"ripple": 5}, {"target": 87}]:
        try:
            check(data, False, **kw)
        except ValueError as error:
            print("rejected", kw, str(error))
        else:
            raise RuntimeError("bad witness accepted")


if __name__ == "__main__":
    main()
