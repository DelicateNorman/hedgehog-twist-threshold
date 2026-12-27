# SPDX-License-Identifier: Apache-2.0
"""Independent quadrature in different variables, without integrating the squares by hand."""

from math import atan, exp, pi, sqrt, cos, sin
from scipy.integrate import quad


def integ(f, a, b):
    return quad(f, a, b, epsabs=2e-10)[0]


def recovery(x):
    if x < 0:
        slope = -x * exp(x)
        curve = -(1 + x) * exp(x)
    else:
        y = sqrt(1 + 2 * x)
        slope = x / (2 * y**3)
        curve = (1 - x) / (y**5 * 2)
    width = sqrt(1 + 4 * x * x)
    return slope**2 / width + width / 16 * integ(
        lambda q: ((1 - q) * curve + 4 * x * q * slope / width**2) ** 2, 0, 1
    )


def transverse(x, side, twist):
    r = exp(side * x * x)
    g = x * sqrt(2 - x * x) if x < 1 else 1
    theta, prime = (
        (pi / 2, 0)
        if side < 0
        else (atan(1 / sqrt((r - 1) * (r + 1))), -1 / sqrt((r - 1) * (r + 1)))
    )
    if twist:
        return 2 * x * r * theta**2 / (32 * g)
    value = integ(lambda z: (sin(z * theta) + z * prime * cos(z * theta)) ** 2, 0, 1)
    return 2 * x * r * g * value / 32


if __name__ == "__main__":
    print("recovery", integ(recovery, -50, 0) + integ(recovery, 0, float("inf")))
    for twist in (False, True):
        print(
            "twist" if twist else "wall",
            sum(
                integ(lambda x: transverse(x, j, twist), a, b)
                for j in [-1, 1]
                for a, b in [(0, 1), (1, 6)]
            ),
        )
