"""Symbolic vector fields for the two invariant phase planes."""

import sympy as sp

R = sp.Rational
x, y = sp.symbols("x y", real=True)

# Base system (y = Omega_h), Eq. (base-system) of the manuscript.
BASE = (
    (6 - 4 * x) * y - 2 * x + 4 * x**2 - R(4, 3) * x**3,
    y * (-4 + 4 * x - R(8, 3) * x**2 - 8 * y),
)
# Generalized w=-1 source with lambda=4 on Omega_h = 0 (y = Omega_Lambda).
HDOT_L = y - 1 - 2 * x + R(4, 3) * x**2
LAMBDA_PLANE = (
    -3 * x + 2 * x**2 - x * HDOT_L,
    y * (-2 * x - 2 * HDOT_L),
)
