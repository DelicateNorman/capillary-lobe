"""Independent odd harmonics by a direct trigonometric sum."""

from flint import ctx
from geometry import R
from gauss import nodes

ctx.prec = 88
modes = range(3, 1600, 2)
vals = [R(0) for m in modes]
err = R("1e-6")
for A, B, C, w, a, b in nodes(26, 1599, err):
    for i, m in enumerate(modes):
        vals[i] += w * (
            -(1 + a + b)
            + (1 + a - b) * (m * A).cos()
            + (1 - a + b) * (m * B).cos()
            - (1 - a - b) * (m * C).cos()
        )
if not all(v + err < -R(".12") for v in vals):
    raise ValueError("odd modes")
print("odd 3..1599 upper", float(max(v.upper() for v in vals) + err))
