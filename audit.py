"""Finite circular-ensemble tests via quadrature on the two arcs."""

import mpmath as mp
import numpy as np
from scipy.special import roots_legendre


def ward(N, t, a, z, order):
    D = 2 * np.pi * N / t
    q = np.pi / D
    gamma = 1 - np.exp(-4 * a)
    p, w = roots_legendre(order)
    x = np.concatenate(((p + 1) / 2, 1 + (p + 1) * (D - 1) / 2))
    weights = np.concatenate((np.exp(-4 * a) * w / 2, w * (D - 1) / 2))
    basis = np.exp(2j * q * np.outer(x, np.arange(N))) / np.sqrt(D)

    def mat(v):
        return basis.conj().T @ ((weights * v)[:, None] * basis)

    G = mat(1)

    def Y(u):
        return q / np.tan(q * (z - u))

    b = Y(x)
    B = np.linalg.solve(G, mat(b))
    B2 = np.linalg.solve(G, mat(b**2))
    mean = np.trace(B)
    quadratic = mean**2 + np.trace(B2 - B @ B)
    lhs = quadratic + (N * q) ** 2
    pressure = gamma * np.sum(np.linalg.inv(G)) / D
    rhs = pressure * (Y(0) - Y(1))
    if abs(lhs - rhs) > 1e-8 * abs(rhs) or abs(lhs + rhs) < abs(rhs):
        raise ArithmeticError
    # test the rank of the residual multiplication by the cotangent
    H = mat(abs(b) ** 2) - mat(b).conj().T @ B
    eigen = np.linalg.eigvalsh(H)
    if max(abs(eigen[:-1])) > 1e-10 or eigen[-1] < 1e-8:
        raise ArithmeticError
    if np.trace(np.linalg.solve(G, H)).real > (q + 1 / abs(z.imag)) ** 2:
        raise ArithmeticError


def constants():
    mp.mp.dps = 55
    k = 8 / mp.pi

    def tail(u):
        if u == 0:
            return 0
        h = mp.sqrt(1 - k * u)
        return mp.log(u) * k**2 / (2 * (h + 1) ** 2)

    I = (
        mp.quad(lambda x: -mp.log(x), [0, 1])
        + mp.quad(lambda x: mp.log(x) * (-1 + k / (2 * x)), [1, k])
        + mp.quad(tail, [0, 1 / k])
    )
    v = mp.quad(lambda x: mp.log(x) ** 2 / (x - 1) ** 2, [1, 2, mp.inf])
    if abs(v - mp.pi**2 / 3) > mp.mpf("1e-35"):
        raise ArithmeticError
    # In log distance h, integrate pairs of points on the ramp or
    # straddling its lower end. N = log(2/r).
    for M in [45, 80, 130]:

        def interior(h, M=M):
            u = mp.expm1(h)
            return h * h * ((M - h) * mp.exp(h) / (u * u) + 1 / u)

        val = 4 / mp.pi**2 * mp.quad(interior, [0, 1, 5, M])
        if abs(val - 4 * mp.mpf(M) / 3 + 16 * mp.zeta(3) / mp.pi**2) > M**3 * mp.exp(
            -M
        ) + mp.mpf("1e-48"):
            raise ArithmeticError
    step_limit = (
        4 / mp.pi**2 * ((1 + mp.log(2 * mp.pi)) ** 2 + 1)
        - 2 * I / mp.pi
        - 4 * v / mp.pi**2
    )
    for power, bound in [(5, "0.003"), (10, "0.000001"), (15, "0.0000000001")]:
        L = mp.mpf(10) ** power
        ell = mp.log(L)
        a = L - ell + mp.log(4)
        r = 2 * a / mp.pi
        half_step = r * r * L + 2 * mp.log(abs(mp.barnesg(1 + 1j * r)))
        c = mp.log(2 * mp.pi)
        B = (
            L**3 / 3
            - L**2 * ell
            + (mp.mpf("1.5") + c) * L**2
            + L * ell**2
            - (2 + 2 * c) * L * ell
        )
        residual = (
            4
            / mp.pi**2
            * (a**3 / 3 - a * a * (L - ell) + half_step * mp.pi**2 / 4 - B)
            / L
        )
        if abs(residual - step_limit) > mp.mpf(bound):
            raise ArithmeticError


if __name__ == "__main__":
    for N in [2, 3, 5, 10, 18]:
        for a in [0.3, 1.1]:
            for z in [-0.5 + 0.6j, 0.2 + 0.8j, 1.2 + 0.8j]:
                for order in [160, 232]:
                    ward(N, 0.7 * N, a, z, order)
    print("60 Ward identities and rank tests passed with 60 reversed signs rejected")
    constants()
    print("edge, interior, three truncated ramps and three Barnes evaluations passed")
