"""Check bad profiles using only the columns needed for the residual."""

import json
from pathlib import Path
from check import read, moments, residual, K, R
from matrix import assemble


def screen(x):
    f = read(json.dumps(x))
    moments(f)
    size = sum(abs(residual(J, f, k)) ** 2 for k in range(1, 2 * K + 1)).sqrt()
    if not size < R("1e-15"):
        raise ValueError("residual")


v = json.loads(Path(__file__).with_name("profile.json").read_text())
J, _ = assemble(K)
screen(v)
bad = [
    v[:-1],
    v + [1],
    [-t for t in v],
    v[::-1],
    [False] + v[1:],
    ["1"] + v[1:],
    [0] * K,
    [2**85] + v[1:],
]
for j in [0, 1, 4, 9, 24, 40, 55, 59]:
    x = v.copy()
    x[j] += 2**49
    bad.append(x)
for i, x in enumerate(bad):
    try:
        screen(x)
    except ValueError:
        continue
    raise RuntimeError(f"Accepted mutation {i}")
print(len(bad), "rejections; original passed the partial screen")
