"""Optional search and Newton polishing, not used in acceptance."""

from check import Mat, R, K, lin, residual
import json


def raw():
    from scipy.special import roots_legendre
    from scipy.optimize import root
    import numpy as np

    s, weights = roots_legendre(400)
    t = (s + 1) / 2 * 2 ** (-1 / 6)
    u = t**6
    x = t**4
    y = (1 - u) ** (2 / 3)
    # direct triangle formulas, except for very small x
    gamma = (1 - y * y - x * x) / (2 * x * y)
    gamma = np.where(t < 0.03, 2 * t**2 / 3 - t**4 / 2, gamma)
    A = np.arccos(x + y * gamma)
    B = np.arcsin(x * np.sqrt(1 - gamma**2))
    C = A + B
    vertex = (
        np.sqrt(x * y) * (1 + gamma)
        - np.sqrt(x) * 2 * np.sin(A / 2) ** 2 / y
        - np.sqrt(y) * 2 * np.sin(B / 2) ** 2 / x
    )
    W = (vertex / x) ** 2 * y ** (-2.25) / np.sin(C) * weights * 2 ** (-7 / 6)
    W[t < 0.03] = 25 / 36 * weights[t < 0.03] * 2 ** (-7 / 6)
    rows = []
    for mode in range(1, K + 1):
        m = np.arange(mode - K, K + 1)[:, None]
        h = 1 - u * np.exp(-1j * mode * A) - (1 - u) * np.exp(1j * mode * B)
        p = np.exp(1j * m * A)
        q = np.exp(-1j * (mode - m) * B)
        row = ((p * q - u ** (17 / 6) * q - (1 - u) ** (17 / 6) * p) * h).real @ W
        rows.append((abs(m[:, 0]), abs(mode - m[:, 0]), row))

    def fun(v):
        f = np.r_[1, v]
        return np.array([(f[a] * f[b]) @ r for a, b, r in rows])

    v = root(fun, 0.4 ** np.arange(1, K + 1), tol=1e-12).x
    print("seed", v[:4], "weak residual", max(abs(fun(v))))
    print(
        "weak linear",
        [
            (rows[mode - 1][2][K] + rows[mode - 1][2][K - mode])
            for mode in (1, 2, 3, 4, 5)
        ],
    )
    return v


def polish(J):
    f = [R(1)] + list(map(R, raw()))
    for _ in range(3):
        D = Mat(
            [[lin(J, f, i, k).mid() for k in range(1, K + 1)] for i in range(1, K + 1)]
        )
        v = Mat([[residual(J, f, i).mid()] for i in range(1, K + 1)])
        delta = D.solve(v)
        f = [R(1)] + [(f[k + 1] - delta[k, 0]).mid() for k in range(K)]
    vals = [int((x * 2**85).floor().unique_fmpz()) for x in f[1:]]
    print("tail", vals[-4:])
    return vals


if __name__ == "__main__":
    from matrix import assemble

    J, _ = assemble(K)
    print(json.dumps(polish(J)))
