from geometry import R, Z, T, phys, major


def blocks(lo, hi, n, m, eps):
    mid = (lo + hi) / 2
    h = (hi - lo) / 2
    radius = h * 3
    if radius < R(1) / 45:
        try:
            d, w, g = major(Z(R(mid, radius), R(0, radius)))
            err = 3 * 8 * w * (1 + g) * (radius * m * d).exp() / 3 ** (2 * n)
            if err < eps:
                yield mid, h
                return
        except AssertionError:
            pass
    if h < R("1e-8"):
        raise ValueError("mesh")
    yield from blocks(lo, mid, n, m, eps)
    yield from blocks(mid, hi, n, m, eps)


def nodes(n, m, eps):
    pts = list(blocks(R(0), T, n, m, eps))
    print(len(pts) * n, "quadrature nodes, frequency budget", m, flush=True)
    gl = [R.legendre_p_root(n, i, weight=True) for i in range(n)]
    for mid, h in pts:
        for x, weight in gl:
            t = mid + h * x
            A, B, C, W, a, b = phys(t)
            yield A, B, C, W * weight * h, a, b
