import json
from pathlib import Path
from geometry import R, T, phys, Z
from matrix import K, M
from flint import arb_mat as Mat


def lin(J, f, i, k):
    y = R(0)
    if abs(i - k) <= K:
        y += f[abs(i - k)] * J[k][K + i - k]
    if i + k <= K:
        y += f[i + k] * J[k][K - i - k]
    return y


def residual(J, f, i):
    y = J[0][K + i] * f[i] if i <= K else R(0)
    return (y + sum(lin(J, f, i, k) * f[k] for k in range(max(1, i - K), K + 1))) / 2


def need(flag, text):
    if not flag:
        raise ValueError(text)


def finite(J, f):
    import numpy as np
    from scipy.linalg import cholesky_banded

    # Indices 0 to M-1 represent frequencies 1 to M.
    h, size = 3, 32
    width = size + K
    E = [
        {
            k: -lin(J, f, i + 1, k + 1) * (1025 + i) / (1025 + k)
            for k in range(max(0, i - K), min(M, i + K + 1))
        }
        for i in range(M)
    ]
    P = Mat([[E[i][k].mid() for k in range(size)] for i in range(size)]).inv()
    mass = sum(P[i, k] ** 2 for i in range(h) for k in range(size))
    need(mass < 199**2, "left multiplier")
    z = R(0)
    rows = [
        {j: sum(P[i, k] * E[k].get(j, z) for k in range(size)) for j in range(width)}
        for i in range(h)
    ]
    E[:h] = rows
    low = R("0.03")

    def band(i):
        return min(M, max(width, i + K + 1))

    G = [
        [
            (E[i].get(j, z) + E[j].get(i, z)) / 2 - (low if j == i else 0)
            for j in range(i, band(i))
        ]
        for i in range(M)
    ]
    raw = np.zeros((width, M))
    for i, row in enumerate(G):
        raw[: len(row), i] = [float(x.mid()) for x in row]
    fact = cholesky_banded(raw, lower=True)
    # Trust no properties of the numerical factor: subtract each
    # proposed outer product with balls and check all remaining entries.
    for k in range(M):
        v = [R(float(t)) for t in fact[: band(k) - k, k]]
        for i, r in enumerate(v):
            row = G[k + i]
            for j in range(i, len(v)):
                row[j - i] -= r * v[j]
    need(all(x.is_finite() for row in G for x in row), "finite bounds")
    err = max(abs(x).upper() for row in G for x in row)
    need(err * (2 * width) < R(".001"), "finite coercivity")
    print(
        "multiplier Frobenius (modified rows)",
        float(mass.sqrt()),
        "factor residual max",
        float(err),
    )


def flux(f, N=8192):
    val = R(0)
    mass = R(0)
    rank2 = R(0)
    for i in range(N):
        t0 = T * i / N
        t1 = T * (i + 1) / N
        t = R((t0 + t1) / 2, (t1 - t0) / 2)
        A, B, C, W, a, b = phys(t)
        u = t**6
        v = 1 - u

        def corr(phi):
            return 1 + 2 * sum(f[k] ** 2 * (phi * k).cos() for k in range(1, K + 1))

        e = corr(C) - t**17 * corr(B) - v ** (R(17) / 6) * corr(A)
        g = -R(2) / 3 * (6 * u * t.log() + v * v.log()) if i else R(0.25, 0.25)
        val += W * g * e * T / N
        mass += W * T / N
        h = 1 - u * Z(0, -2 * A).exp() - v * Z(0, 2 * B).exp()
        rank2 += W * abs(h) * (1 + t**17 + v ** (R(17) / 6)) * T / N
    print("flux", val, "mass", mass, "second harmonic", rank2, flush=True)
    need(mass < R(".57") and rank2 < R(".17"), "angular bounds")
    need(val > R(".001") and val < R(".004"), "flux")


def physical(f, D, N=1024):
    j = range(1, K + 1)
    sh = [1, 0, -1, 0]
    deg = [f[k] * (D[k] - R(".1875") * sh[k % 4]) for k in range(K + 1)]
    for a, bound in [(f, R(".009")), (deg, R(".11"))]:
        limit = bound + (R.pi() / N) ** 2 * sum(k * k * abs(a[k]) for k in j)
        grid = [
            (a[0] + 2 * sum(a[k] * (R.pi() * 2 * i * k / N).cos() for k in j)).lower()
            for i in range(N // 2 + 1)
        ]
        need(all(t.is_finite() for t in grid), "grid")
        low = min(grid)
        print("interpolation", float(low - limit + bound))
        need(low > limit, "physical space")
    need(R("5.01") < 1 + 2 * sum(f[1:]) < R("5.02"), "peak")
    need(R(".009") < 1 + 2 * sum((-1) ** k * f[k] for k in j) < R(".0095"), "opposite")


def read(raw):
    y = json.loads(raw)
    need(
        type(y) is list
        and len(y) == K
        and all(type(x) is int and abs(x) < 2**85 for x in y),
        "format",
    )
    return [R(1)] + [R(v) / 2**85 for v in y]


def basic(f, J, D):
    rho = (
        sum(((1024 + i) * residual(J, f, i) / 1024) ** 2 for i in range(1, 2 * K + 1))
        .abs_upper()
        .sqrt()
    )
    print("residual", float(rho), flush=True)
    need(rho < R("1e-15"), "residual")
    need(D[0] > 1, "loss")
    need(J[1][K] > R(".014") and J[2][K] < -R(".004"), "first two modes")
    need(all(J[i][K] < -R(".23") for i in range(4, M + 1, 2)), "even spectrum")
    need(abs(J[2][K + 2]) < R(".284") and abs(J[4][K - 2]) < R(".034"), "couplings")
    print(
        "linear",
        *[float(J[i][K]) for i in range(1, 6)],
        "couplings",
        float(J[2][K + 2]),
        float(J[4][K - 2]),
    )


def tail(f):
    from variation import variation

    out = variation(f, 256)
    print("variation components", list(map(float, out)), flush=True)
    need(
        sum(out[:4]) + 2 * out[4] < 33 and out[5] < R(".55") and out[6] < R("1.6"),
        "oscillatory bounds",
    )
    print("variation including both tail terms", float(sum(out[:4]) + 2 * out[4]))
    need(R(25) / 72 * R(".25").gamma() * (R.pi() / 8).cos() < R("1.17"), "gamma")


def moments(f):
    need(
        all(
            2 * sum(k**j * abs(f[k]) for k in range(1, K + 1)) < b
            for j, b in [(1, 10), (2, 32)]
        ),
        "moments",
    )
    need(R(".8298") < f[1] < R(".8299"), "direction")
    need(all(x > 0 for x in f), "positive coefficients")


def validate(f, J, D):
    moments(f)
    basic(f, J, D)
    physical(f, D)
    finite(J, f)
    flux(f)
    tail(f)


if __name__ == "__main__":
    import sys
    from matrix import assemble

    if not __debug__:
        sys.exit("run without -O")
    path = (
        Path(sys.argv[1])
        if len(sys.argv) == 2
        else Path(__file__).with_name("profile.json")
    )
    if len(sys.argv) > 2:
        sys.exit("use: python check.py [profile.json]")
    f = read(path.read_text())
    moments(f)
    validate(f, *assemble())
    print("PASS: angular balance and flux certificate")
