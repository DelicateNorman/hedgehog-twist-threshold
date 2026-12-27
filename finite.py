# SPDX-License-Identifier: Apache-2.0
"""Finite K diagnostic; numerical Gauss rules, not interval arithmetic."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from math import log1p


def arc(y, c):
    yp = y + 1 / y
    H = (y + c) ** 2 / (4 * c * y)
    Hp = (1 - (c / y) ** 2) * yp / (4 * c)
    Hpp = c * yp**2 / (2 * y**3) + Hp * (1 - 1 / y**2)
    return H, Hp, Hpp


def profiles(t, c, j, T):
    if j == 0:
        x = t / c**2
        a = (1 - c**2) * np.exp(x)
        b = c**2 * np.exp(t)
        H = a * (1 - x) + b * (2 - np.exp(t))
        Hp = -a * x / c**2 + 2 * b * (1 - np.exp(t))
        Hpp = -a * (1 + x) / c**4 + 2 * b * (1 - 2 * np.exp(t))
        p = np.arctan(1 / c) + 0 * t
        dp = 0 * t
    else:
        y = np.sqrt(c**2 + (1 + c**2) * np.expm1(2 * t))
        p = np.arctan(1 / y)
        dp = -1 / y
        if j == 1:
            H, Hp, Hpp = arc(y, c)
        else:
            A, B, _ = arc(c**-3, c)
            r = t - T
            u = B / A - 1
            h = 1 + u * (1 - r)
            H = A * np.exp(r + u * (r - r * r / 2))
            Hp = h * H
            Hpp = (h * h - u) * H
            dp = dp * (1 - r) - p
            p = p * (1 - r)
    return H, Hp, Hpp, p, dp


def scale(t, c):
    inside = np.abs(t) < 1
    x = np.clip(t, -1, 1)
    r = x * (2 - np.abs(x))
    rp = 2 * (1 - np.abs(x))
    rpp = -2 * np.sign(t) * inside
    g = (c**4 + r**2) ** 0.25
    gp = r * rp / (2 * g**3)
    gpp = (rp**2 + r * rpp) / (2 * g**3) - 3 * gp**2 / g
    return g, gp, gpp


def sweep(K, n):
    c = np.longdouble(1) / (4 * np.sqrt(np.longdouble(K)))
    w = c**5
    T = (log1p(c**-6) - log1p(c**2)) / 2
    nodes, weights = leggauss(n)
    nodes = np.longdouble(nodes)
    q = (1 + nodes[None, :]) / 2
    knots = [1.0]
    while knots[-1] > c**2 / 8:
        knots.append(knots[-1] / 2)
    knots = [-42, -12, -4] + [-x for x in knots] + [0] + knots[::-1] + [T, T + 1]
    ans = np.zeros(4, dtype=np.longdouble)
    for lo, hi in zip(knots, knots[1:]):
        t = (lo + hi + (hi - lo) * nodes[:, None]) / 2
        rho = np.sqrt(1 + c * c) * np.exp(t)
        H, Hp, Hpp, p, dp = profiles(t, c, 0 if hi <= 0 else 1 if hi <= T else 2, T)
        A = w * H / rho
        Ap = w * Hp / rho - A
        App = w * (Hpp - 2 * Hp + H) / rho
        g, gp, gpp = scale(t, c)
        V = w * c * c * g / 2
        Vp = w * c * c * gp / 2
        Vpp = w * c * c * gpp / 2
        L = c * g * g
        Lp = 2 * c * g * gp
        W, Wp, Wpp = A + V, Ap + Vp, App + Vpp
        for region, width in enumerate([A, V, L]):
            if region == 0:
                z = A * q
                zt = Ap * q
                S = z + zt
                St = zt + App * q
                Sz = Hp / H
                a, at, az = p, dp, 0
            elif region == 1:
                z = A + V * q
                zt = Ap + Vp * q
                S = z + zt
                St = zt + App + Vpp * q
                Sz = 1 + Vp / V
                a, at, az = p * (1 - q), dp * (1 - q), -p / V
            else:
                z = W + L * q
                zt = Wp + Lp * q
                S = z + (1 - q) * Wp
                St = zt + (1 - q) * Wpp
                Sz = 1 - Wp / L
                a, at, az = 0, 0, 0
            # Differentiate the components at fixed physical z for the radial
            # derivative; columns below are scaled by the cylindrical radius.
            f = 1 / np.sqrt(1 + S * S)
            fr = 1 / np.sqrt(1 + z * z)
            b = np.sin(a)
            d = np.cos(a)
            u = d * f
            v = b
            vertical = S * u

            def deriv(ds, da):
                du = -b * f * da - d * f**3 * S * ds
                return du, d * da, u * ds + S * du

            ur, vr, lr = deriv(St - (zt + z) * Sz, at - (zt + z) * az)
            uz, vz, lz = deriv(Sz, az)
            div = ur + u + lz
            tau = -u * vz + v * (uz - lr) + vertical * (vr + v)
            bend = (
                (u * ur - v * v + vertical * uz) ** 2
                + (u * vr + u * v + vertical * vz) ** 2
                + (u * lr + vertical * lz) ** 2
            )
            error = (u - fr) ** 2 + v**2 + (vertical - z * fr) ** 2
            density = (div - 2 * fr) ** 2 + K * bend - 2 * fr**2 * error
            measure = (
                rho * width * (hi - lo) / 4 / w * weights[:, None] * weights[None, :]
            )
            ans[region] += np.sum(measure * density)
            ans[3] += np.sum(measure * tau**2) * c**12 / 64
    return ans


if __name__ == "__main__":
    for K in (4, 16, 64, 256, 1024, 4096):
        a = sweep(K, 16)
        b = sweep(K, 32)
        print(
            K,
            np.round(np.double(b), 7),
            round(float(sum(b)), 8),
            float(np.max(np.abs(a - b))),
        )
