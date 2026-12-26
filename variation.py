from geometry import R, S, Z, P, T, phys
from math import comb


def tight(t):
    mid = t[0].mid()
    R0 = R(0, t[0].rad())
    if t[0].rad() < R("1e-25"):
        return phys(t)
    s = 12
    m = phys(S([mid, t[1]], prec=s))
    wide = phys(S([t[0], t[1]], prec=s + 1))

    def refine(v, w):
        def coef(i):
            p = w[s] * comb(s, i)
            for k in range(s - 1, i - 1, -1):
                p = p * R0 + v[k] * comb(k, i)
            return p

        return S([coef(i) for i in range(min(t.prec, s))], prec=min(s, t.prec))

    return [refine(v, w) for v, w in zip(m, wide)]


def cut(p, k):
    return S([p[i] for i in range(k, p.prec)], prec=p.prec - k)


def const(j):
    return R(25) / 72 * [1, 0, -1, 0][j % 4], R(25) / 108 * j * [0, 1, 0, -1][j % 4]


def calc(t, J, kind):
    A, B, C, W, a, b = tight(t)
    if kind == "left":
        ap = -cut(A.derivative(), 1)
        bp = cut(B.derivative(), 3)
        cp = -cut(C.derivative(), 1)
        s = cut(B, 4)
        assert ap[0] > 0 and bp[0] > 0 and cp[0] > 0 and s[0] > 0
    elif kind == "right":
        ap = A.derivative()
        bp = -B.derivative()
        cp = cut(C.derivative(), 1)
        s = cut(C, 2)
        assert ap[0] > 0 and bp[0] > 0 and cp[0] > 0 and s[0] > 0
    else:
        ap = -A.derivative()
        bp = B.derivative()
        cp = -C.derivative()
        s = C - CT
        assert ap[0] > 0 and bp[0] > 0 and cp[0] > 0 and s[0] > 0
    base = W / ap, W / bp, W / cp
    if kind == "left":
        d0, d1, d2 = s ** R("-.75"), t * t * s ** R("-.25"), (C - CT).rsqrt()
    else:
        d0, d1, d2 = B ** R("-.75"), B ** R("-.25"), s.rsqrt()
    for j in range(J + 1):

        def E(phi):
            return (P(phi) * Z(0, j)).exp()

        h0, h1 = const(j)
        ja = (E(-B) + a * E(C) - P(b)) * base[0]
        jb = (E(-A) + b * E(C) - P(a)) * base[1] - P(d0 * h0 + d1 * h1)
        jc = (a * E(A) + b * E(B) - 1) * base[2]
        if kind == "left":
            yield [
                (ja[1], ja[2]),
                (jb[3], jb[4]),
                (jc[1] - cj[j] * d2[0], jc[2] - cj[j] * d2[1]),
            ]
        elif kind == "right":
            h = jc - P(d2) * cj[j]
            yield [(ja[0], ja[1]), (jb[0], jb[1]), (h[1], h[2])]
        else:
            yield ja, jb, jc - P(d2) * cj[j]


def setup(J):
    global CT, cj
    A, B, C, W, a, b = phys(S([T, 1], prec=3))
    CT = C[0]
    cj = [
        W[0] * ((a[0] + b[0]) * Z(0, j * A[0]).exp() - 1) / (2 * C[2].sqrt())
        for j in range(J + 1)
    ]


def rng(left_end, r):
    return R((left_end + r) / 2, (r - left_end) / 2)


def variation(f, N):
    J = len(f) - 1
    setup(J)
    weights = [abs(x) * (1 if j == 0 else 2) for j, x in enumerate(f)]
    out = [R(0) for _ in range(7)]
    left_end = R(1) / 32
    r = R(1) / 512
    for kind, span, t in [
        ("left", left_end, S([rng(0, left_end), 1], prec=10)),
        ("right", r, S([rng(T - r, T), -1], prec=6)),
    ]:
        for j, rec in enumerate(calc(t, J, kind)):
            w = weights[j]
            for p, (v, d) in enumerate(rec):
                out[p] += w * abs(d).upper() * span
                out[3] += w * abs(v).upper()
            if kind == "right":
                g, h = const(j)
                s = CT / 2
                out[4] += w * (
                    abs(g) * s ** R("-.75")
                    + abs(h) * s ** R("-.25")
                    + abs(cj[j]) / (R.pi() / 2 - CT).sqrt()
                )
                out[5] += w * abs(h) * R(".75").gamma() * ((R.pi() * 3 / 8).cos())
                out[6] += w * abs(cj[j]) * R.pi().sqrt()
    print("ends", list(map(float, out)))
    for i in range(N):

        def edge(k):
            return left_end + (T - r - left_end) * (
                3 * (R(k) / N) ** 2 - 2 * (R(k) / N) ** 3
            )

        m = (edge(i) + edge(i + 1)) / 2
        w = edge(i + 1) - edge(i)
        mid = calc(S([m, 1], prec=7), J, "plain")
        box = calc(S([R(m, w / 2), 1], prec=8), J, "plain")
        for j, (v, vs) in enumerate(zip(mid, box)):
            for p in range(3):
                out[p] += (
                    weights[j]
                    * w
                    * (
                        sum(
                            abs(v[p][k]).upper() * (w / 2) ** (k - 1)
                            for k in range(1, 6)
                        )
                        + abs(vs[p][6]).upper() * (w / 2) ** 5
                    )
                )
    return out
