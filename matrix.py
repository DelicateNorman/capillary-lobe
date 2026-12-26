"""Enclose every entry used in the finite block by real ball matrix multiplication."""

from flint import arb_mat as Mat
from geometry import R, Z, ctx
from gauss import nodes

K = 60
M = 1900


def powers(t, m):
    z = Z(0, t).exp()
    a = [Z(1), z]
    for k in range(2, m + 1):
        a.append(a[k // 2] * a[(k + 1) // 2])
    return a


def assemble(L=M):
    ctx.prec = 108
    eps = R("1e-22")
    terms = list(nodes(40, L + K, eps))
    C = Mat(L + 1, 2 * K + 1)
    D = [R(0)] * (K + 1)
    for idx in range(0, len(terms), 192):
        xx = [[] for i in range(3)]
        yy = [[] for i in range(3)]
        for A, B, H, w, a, b in terms[idx : idx + 192]:
            p, q, r = [powers(t, L) for t in (A, B, H)]
            for j in range(K + 1):
                D[j] += w * (b * p[j].real + a * q[j].real + r[j].real)
            for i, (vec, z) in enumerate(
                zip(
                    [p, q, r],
                    [
                        [w * (q[j].conjugate() + a * r[j] - b) for j in range(K + 1)],
                        [w * (p[j].conjugate() + b * r[j] - a) for j in range(K + 1)],
                        [w * (a * p[j] + b * q[j] - 1) for j in range(K + 1)],
                    ],
                )
            ):
                xx[i].append([v.real for v in vec])
                xx[i].append([v.imag for v in vec])
                row = [s.real for s in z]
                yy[i].append(row[:0:-1] + row)
                row = [s.imag for s in z]
                yy[i].append(row[:0:-1] + [-s for s in row])
        for x, y in zip(xx, yy):
            C += Mat(x).transpose() * Mat(y)
        print(idx + len(xx[0]) // 2, flush=True)
    J = [
        [C[i, K + j] - D[abs(j)] + R(0, eps) for j in range(-K, K + 1)]
        for i in range(L + 1)
    ]
    for row in J:
        if not all(x.rad() < R("1e-20") for x in row):
            raise ArithmeticError("width")
    ctx.prec = 140
    return J, [d + R(0, eps) for d in D]
