"""Reconstruct the quaternion matrices with SymPy, independently of the project."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

from collections import defaultdict
from itertools import product
from math import gcd

import sympy as sp

M = sp.Matrix
h = sp.Rational(1, 2**25)
theta = 1 - h * h
gamma = sp.Rational(1, 128)
B = 2**134 * (2**50 - 1)
tau = sp.diag(1, 1, -1, 1)
labels = list(product([-1, 1], repeat=2))


def J(t):
    return M.hstack(*[M([1, 1 + e * t, v * t, e * v * t]) for e, v in labels])


def mult(x, y):
    a, b, c, d = x
    e, f, g, j = y
    return M(
        [
            a * e + theta * b * f - c * g + theta * d * j,
            a * f + b * e + c * j - d * g,
            a * g + c * e + theta * (b * j - d * f),
            a * j + d * e + b * g - c * f,
        ]
    )


D = [sp.eye(4).col(k) for k in range(4)]


def op(x, y):
    return M.hstack(*(mult(x, mult(k, y)) for k in D))


def kr(x, y):
    return sp.kronecker_product(x, y)


diag = sp.diag(2, 2 * theta, -2, 2 * theta)
ad = (J(h).T * diag).inv()
e = D[0] + D[1]
a = [J(h)[:, k] for k in range(4)]
b = [4 * op(e, e) * ad[:, k] for k in range(4)]
assert M.hstack(*a).rank() == M.hstack(*b).rank() == 4
mm, cc, ee = {}, {}, {}
for s, t in product(range(4), repeat=2):
    mm[s, t] = B**2 * J(gamma).inv() * op(a[s], b[t]) * J(gamma)
    cc[s, t] = B**2 * J(1).inv() * op(a[s], tau * a[t]) * J(1)
    ee[s, t] = B**2 * J(1).inv() * op(tau * b[t], b[s]) * J(1)
S = sum(
    (kr(op(D[0], x), op(D[0], x)) / diag[i, i] for i, x in enumerate(D)), sp.zeros(16)
)
assert S * S == sp.eye(16)
U = B * kr(J(1).inv(), J(1).inv()) * S * kr(J(gamma), tau * J(gamma))
inv = U.inv()
H = sum((mm[s, s] for s in range(4)), sp.zeros(4))
G = sum((kr(cc[k], ee[k]) for k in cc), sp.zeros(16))
assert (
    G.rank() == H.rank() == 1
    and G.trace() == H.trace() ** 2
    and H.trace() == 8 * B**2 * (1 + theta)
)
assert G == U * kr(H, H) * inv
# Match the implementation's primitive row convention for the final digits.
f = M([gcd(*(int(G[i, j]) for j in range(16))) for i in range(16)])
g = G.row(0) / f[0]
assert all(x.is_Integer and x > 0 for x in g)
assert f * g == G and gcd(*map(int, g)) == 1
assert (g * f)[0] == H.trace() ** 2
print(
    "trace bits",
    int(H.trace()).bit_length(),
    "ratio of traces",
    G.trace() / H.trace() ** 2,
    flush=True,
)
bits = defaultdict(list)


def cert(mat, name):
    for item in mat:
        assert item.is_Integer and item > 0
        bits[name].append(int(item).bit_length())


for name, ms in [("M", mm), ("C", cc), ("E", ee)]:
    for m in ms.values():
        cert(m, name)
cert(U, "U0")
for s, t, u, v in product(range(4), repeat=4):
    Y = kr(cc[s, u], ee[t, v])
    V = inv * Y
    cert(V, "V")
    assert V * U == kr(mm[s, t], mm[u, v]) and U * V == Y
for k, z in bits.items():
    print(k, len(z), min(z), max(z))

print(
    "Passed all 256 label quadruples. Both path factorizations and the rank-one identity hold exactly."
)
