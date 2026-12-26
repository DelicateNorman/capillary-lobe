from flint import arb as R, arb_series as S, acb as Z, acb_series as P, ctx

__all__ = ["R", "Z", "S", "P", "ctx", "T", "phys", "major"]
ctx.prec = 140
ctx.cap = 16
T = R(2) ** (-R(1) / 6)


def phys(t):
    y = (1 - t**6) ** (R(1) / 3)
    v = 1 + y**3 / (1 + y + y * y)
    c = t * t * (v - t * t) / (2 * y * y)
    sn = (1 - c * c).sqrt()
    B = (t**4 * sn).asin()
    C = c.acos()
    A = C - B
    z = (
        (t * t - t**4) / (y * y)
        + (1 + y) * (v - t * t) / (2 * y * y)
        - y * (1 - c * c) / (1 + y * y + t**4 * c)
    )
    W = z * z * y ** (-R(9) / 2) / sn
    return A, B, C, W, t**23, y ** R("11.5")


def major(t):
    t = P([t, 1], prec=2)
    y = (1 - t**6) ** (R(1) / 3)
    v = 1 + y**3 / (1 + y + y * y)
    c = t * t * (v - t * t) / (2 * y * y)
    sn = (1 - c * c).sqrt()
    U = t**4 * sn
    assert (1 - t[0] ** 6).real > 0 and y[0].real > 0
    assert abs(c[0]) < 1 and abs(U[0]) < 1
    B = U[1] / (1 - U[0] ** 2).sqrt()
    C = -c[1] / sn[0]
    A = C - B
    z = (
        (t * t - t**4) / (y * y)
        + (1 + y) * (v - t * t) / (2 * y * y)
        - y * (1 - c * c) / (1 + y * y + t**4 * c)
    )
    W = z * z * y ** (-R(9) / 2) / sn
    assert all(abs(p).is_finite() for p in (A, B, C, W[0]))
    return (
        max(abs(v).upper() for v in (A, B, C)),
        abs(W[0]).upper(),
        abs(t[0] ** 23).upper() + abs(y[0] ** R("11.5")).upper(),
    )
