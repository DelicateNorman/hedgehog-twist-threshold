# SPDX-License-Identifier: Apache-2.0
"""Independent algebra checks at physical position (1,0,z)."""

import sympy as s

z, S, St, Sz, pt, pz = s.symbols("z S St Sz pt pz", real=True)
p = s.symbols("p", real=True)
f = 1 / s.sqrt(1 + S**2)
a, b = s.cos(p), s.sin(p)
M = s.Matrix
u = M([f * a, b, S * f * a])
vt = u.diff(S) * St + u.diff(p) * pt
vz = u.diff(S) * Sz + u.diff(p) * pz
# The y derivative rotates the moving basis rather than differentiating the profile.
J = M.hstack(vt - z * vz, M([-b, f * a, 0]), vz)
curl = M([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]])
ps = St + (S - z) * Sz
pp = pt + (S - z) * pz
first = M([-f * b, a, -f * S * b])
second = M([-S * f, 0, f])


def zero(expr):
    v = s.trigsimp(s.simplify(expr))
    if v != 0:
        raise ArithmeticError(v)


zero(u.dot(u) - 1)
zero(J.trace() - f * ((1 + Sz) * a - b * pp) + S * f**3 * a * ps)
zero(first.dot(J * u) - f * (a * pp + b))
zero(second.dot(J * u) - f**3 * a**2 * ps - S * f * b**2)
zero(u.dot(curl) - f * (S * (pt - z * pz) - pz) - b * a * (S * f - f**3 * ps))
for v in J * u + u.cross(curl):
    zero(v)
print("Cartesian divergence, twist, two bend projections and cross product: OK")

t = s.symbols("t")
L, V, E = [s.Function(n)(t) for n in ("L", "V", "E")]


def dot(x):
    return x.diff(t)


def flow(x, y):
    return dot(x) + (y - z) * x.diff(z)


q = (z - L) / V
y = z + dot(L) + dot(V) * q
zero(flow(q, y))
zero(flow(y, y) - dot(L) - dot(dot(L)) - (dot(V) + dot(dot(V))) * q)
W = L + V
q = (z - W) / E
y = z + dot(W) * (1 - q)
zero(flow(q, y) + q * (dot(W) + dot(E)) / E)
zero(flow(y, y) - (dot(W) + dot(dot(W))) * (1 - q) - dot(W) * q * (dot(W) + dot(E)) / E)
print("Moving interface derivatives: OK")
c, y = s.symbols("c y", positive=True)
r = s.sqrt(1 + y**2)
H = (y + c) ** 2 / (4 * c * y)


def dy(x):
    return (1 + y**2) * x.diff(y) / y


h = dy(H) / H
angle = s.atan(1 / y)
sig = (1 + h) * y / r - dy(angle) / r
zero(dy(angle) * y / r + 1 / r)
zero(sig - 2 * r / (y + c))
zero(H * sig**2 * y / (1 + y**2) - 1 / c)
zero(H.subs(y, c) - 1)
zero(h.subs(y, c))
Y = c**-3
end = ((y - c) / c - 4 * H * y / r).subs(y, Y)
zero(s.limit(end, c, 0, dir="+") + 3)
print("Zero-bend arc, flux and terminal limit: OK")
