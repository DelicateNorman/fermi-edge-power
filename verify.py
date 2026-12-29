"""Check the convergent edge integral independently by ball quadrature."""

import json
from pathlib import Path

from flint import acb, arb, ctx

ctx.prec = 160
scale = 10**12


def table():
    pi = arb.pi()
    alpha = 8 / pi
    cut = arb(2) ** -78

    def kernel(t, analytic):
        return -alpha * t * (alpha / (1 - t * t)).log(analytic=analytic) / (1 + t) ** 2

    I = alpha * (1 - alpha.log() + alpha.log() ** 2 / 4)
    I += acb.integral(kernel, 0, 1 - cut, rel_tol=1e-23, abs_tol=1e-23).real
    I += arb(0, alpha * cut * ((alpha / cut).log() + 1))
    d = arb(4).log()
    b = arb(3) / 2 - (2 / pi).log()
    interior = arb(4) / 3
    asympt = 4 / pi**2 * (d * d + 2 * b * d - d)
    combined = asympt + interior + 2 * I / pi
    compared = 4 / pi**2 * ((1 + (2 * pi).log()) ** 2 + 1)
    if not abs(combined - compared) < arb("1e-17"):
        raise ArithmeticError
    return {"edge": I, "interior": interior, "step": asympt, "coefficient": combined}


def ok(cert, truth):
    if type(cert) is not dict or cert.keys() != truth.keys():
        return False
    for k, u in truth.items():
        p = cert[k]
        if type(p) is not list or len(p) != 2 or any(type(x) is not int for x in p):
            return False
        if not (p[0] + 1 == p[1] and p[0] < u * scale < p[1]):
            return False
    return True


if __name__ == "__main__":
    truth = table()
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    if not ok(cert, truth):
        raise ArithmeticError
    for k, p in cert.items():
        print(k, p, "in 10^-12")
        for delta in [-1, 1]:
            if ok({**cert, k: [n + delta for n in p]}, truth):
                raise ArithmeticError
    print("eight shifted certificates rejected")
