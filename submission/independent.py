"""Numerical checks only. No polynomial machinery is used here."""

import json
from pathlib import Path

from mpmath import mp

mp.dps = 48


def require(test):
    if not test:
        raise ArithmeticError("independent comparison failed")


def train(mirror):
    data = json.loads(Path(__file__).with_name("train.json").read_text())
    h = mp.mpf(data["half_band"])
    poles = [(a / h, y / h, j % 2) for j, (a, y) in enumerate(data["sites"])]
    if mirror:
        poles += [(-4 - a, y, k) for a, y, k in poles]

    def matrix(t):
        u = [mp.mpc(1), mp.mpc(1)]
        for a, y, k in poles:
            u[k] *= (t - a - 1j * y) / (t - a + 1j * y)
        return (u[0] - u[1]) / 2, (u[0] + u[1]) / 2

    def transmission(t):
        return matrix(t)[0]

    def delay(t):
        return mp.fsum(y / ((t - a) ** 2 + y * y) for a, y, _ in poles)

    lo, hi = (
        (mp.mpf("86.345643036589092"), mp.mpf("86.345643036590504"))
        if mirror
        else (mp.mpf("86.147648937686816"), mp.mpf("86.147648937687502"))
    )
    # Gaussian quadrature, per subinterval, of the independent Lorentz sum.
    pts, wt = mp.gauss_quadrature(20, "legendre")
    P = (
        mp.fsum(
            w * delay((k + t) / 64) for k in range(-63, 64, 2) for t, w in zip(pts, wt)
        )
        / 64
    )
    require(lo < P < hi)
    for k in range(-40, 41):
        x = mp.mpf(k) / 40
        t, r = matrix(x)
        require(abs(abs(t) ** 2 + abs(r) ** 2 - 1) < 1e-43)
        require(abs(t) ** 2 > mp.mpf(".80"))
        require(abs(2 * delay(x) / P - 1) < mp.mpf(".1"))
        require(abs(mp.im(mp.diff(transmission, x) / t) - delay(x)) < 1e-41)
        if mirror:
            require(abs(transmission(-4 - x) - mp.conj(t)) < 1e-42)
    print("direct matrix, mirror", mirror, "81 points, quadrature P", mp.nstr(P, 16))


def green(w):
    # Parametrise the entire interface by its angle. The extra factor is
    # |grad(phi - e^(-s/2) cos(phi/2))| times the element of arclength.
    def integrand(t, weighted):
        c = mp.cos(t / 2)
        r = (c / t) ** 2
        z = r * mp.exp(1j * t)
        g = mp.log1p(4 * mp.im(z) * mp.im(w) / abs(z - w) ** 2) / 2
        jac = 2 / t + mp.tan(t / 2)
        return g * (t / 2 * (1 + jac**2) if weighted else jac)

    cuts = [0, mp.pi / 8, mp.pi / 3, mp.pi / 2, 3 * mp.pi / 4, mp.pi]
    mass = mp.quad(lambda t: integrand(t, False), cuts)
    full = mp.quad(lambda t: integrand(t, True), cuts)
    bound = 2 * mp.pi * mp.arg(w)
    exact = min(bound, 2 * mp.pi * mp.cos(mp.arg(w) / 2) / mp.sqrt(abs(w)))
    require(abs(full - exact) < mp.mpf("1e-35") and 0 < mass < bound)
    print(
        "Green",
        w,
        "curve",
        mp.nstr(mass, 12),
        "weighted",
        mp.nstr(full, 12),
        "bound",
        mp.nstr(bound, 12),
    )


if __name__ == "__main__":
    for mirror in [False, True]:
        train(mirror)
    for w in [mp.mpc(1, 4), mp.mpc(1, ".2"), mp.mpc(-2, 1)]:
        green(w)
