# SPDX-License-Identifier: Apache-2.0
"""Check the rational margin. Optional independent floating quadrature of limits."""

from fractions import Fraction as F
import sys


def margin():
    core = 1 + F(7, 32) - 3 + F(1, 64)
    recovery = F(1, 3) + (4 + 9 * F(1, 3)) / 32
    wall = 14 * F(1, 32)
    twist = 15 * F(1, 32)
    total = core + recovery + wall + twist
    if total >= -F(3, 10) or F(1, 64) / 16**6 != F(1, 2**30):
        raise ArithmeticError(total)
    print("upper bound for limsup:", total, "; twist coefficient", F(1, 2**30))


def integrate():
    import mpmath as mp

    mp.mp.dps = 35
    quad = mp.quad
    exp, sqrt, cos, sin = mp.exp, mp.sqrt, mp.cos, mp.sin
    price = quad(lambda x: x * x * exp(-x) / (1 + x), [0, 1, mp.inf])
    core = price + mp.mpf(7) / 32 - 3 + (1 - mp.exp(-1)) / 64

    # Integrate the limiting recovery quadratic in its transverse coordinate.
    def exterior(s):
        L = sqrt(1 + 4 * s * s)
        if s <= 0:
            fp = -s * exp(s)
            fpp = -(1 + s) * exp(s)
        else:
            y = sqrt(1 + 2 * s)
            fp = (1 - y**-2) / (4 * y)
            fpp = (3 * y**-5 - y**-3) / 4
        B = fp * 4 * s / L**2
        return fp**2 / L + L * (fpp**2 + fpp * B + B**2) / 48

    recovery = quad(exterior, [-mp.inf, -1, 0, 1, mp.inf])

    def integrand(x, side, mode):
        t = side * x * x
        g = x * sqrt(2 - x * x) if x < 1 else 1
        if side < 0:
            p, dp = mp.pi / 2, 0
        else:
            p, dp = mp.asin(exp(-t)), -1 / sqrt(mp.expm1(2 * t))
        if mode == "twist":
            return exp(t) * 2 * x * p**2 / g
        b = 2 * p
        if p < mp.mpf("1e-6"):
            # Direct series near p=0 to avoid subtraction of large terms.
            f0 = p + dp
            f1 = -(p**3) / 6 - dp * p**2 / 2
            f2 = p**5 / 120 + dp * p**4 / 24
            val = f0**2 / 3 + 2 * f0 * f1 / 5 + (f1**2 + 2 * f0 * f2) / 7
        else:
            val = (
                (1 - sin(b) / b) / 2
                + dp * (sin(b) / b**2 - cos(b) / b)
                + dp**2
                * (mp.mpf(1) / 3 + sin(b) / b + 2 * cos(b) / b**2 - 2 * sin(b) / b**3)
                / 2
            )
        return exp(t) * 2 * x * g * val

    wall, twist = [
        sum(quad(lambda x: integrand(x, j, k), [0, 1, 2, 4, 7]) for j in [-1, 1]) / 32
        for k in ["bend", "twist"]
    ]
    print("limit probes (floating, |t| <=49 for wall):")
    print(
        [
            float(v)
            for v in (core, wall, recovery, twist, core + wall + recovery + twist)
        ]
    )


if __name__ == "__main__":
    margin()
    if "--probe" in sys.argv:
        integrate()
