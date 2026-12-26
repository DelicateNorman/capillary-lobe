"""Can any equal-weight cyclic average supply another nonconstant profile?"""

from pathlib import Path
from check import R, K, read, residual, need
from matrix import assemble

f = read(Path(__file__).with_name("profile.json").read_text())
J, _ = assemble(K)
for k in range(2, 9):
    g = [v if i % k == 0 else R(0) for i, v in enumerate(f)]
    r = residual(J, g, k)
    print(k, r)
    need(r < -R(".003"), "fold")
tail = 2 * sum(abs(x) for x in f[9:])
need(tail < R(".028"), "tail")
print("order >= 9, angular variation at most", float(tail))
