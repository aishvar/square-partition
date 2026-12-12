#!/usr/bin/env python3
"""Certify every numerical cutoff in the proof with rational arithmetic.

Run with Python 3.9+ and no packages. All endpoints are fractions. Bounds on
pi use Machin's identity and the alternating-series remainder. Decimal output
is rounded outward. This checks the constants, not the geometric arguments.
"""

from fractions import Fraction as F
from math import isqrt


def atan_bounds(denominator, terms=48):
    """Bounds on arctan(1/denominator) from consecutive partial sums."""
    series = sum(F((-1)**i, (2*i+1)*denominator**(2*i+1)) for i in range(terms))
    next_term = F((-1)**terms, (2*terms+1)*denominator**(2*terms+1))
    return tuple(sorted((series, series + next_term)))


def root(x, upper=False):
    """An outward rational bound on a nonnegative square root."""
    x = F(x)
    scale = 10**45
    floor = isqrt((x.numerator * scale**2) // x.denominator)
    return F(floor + int(upper), scale)


def dec(x, upper=False, digits=22):
    """Print an outward decimal for a positive fraction."""
    scale = 10**digits
    u = x * scale
    integer = -(-u.numerator // u.denominator) if upper else u.numerator // u.denominator
    return f"{integer // scale}.{integer % scale:0{digits}d}"


def bounded(name, lo, hi, minimum, maximum):
    if not F(minimum) < lo <= hi < F(maximum):
        raise ArithmeticError(f"Failed bounds for {name}")
    print(f"{name:27s}  [{dec(lo)}, {dec(hi, True)}]")


def main():
    a0, a1 = atan_bounds(5)
    d0, d1 = atan_bounds(239)
    pi0, pi1 = 16*a0 - 4*d1, 16*a1 - 4*d0
    bounded("pi", pi0, pi1, "3.14159", "3.14160")
    b0, b1 = root(pi0), root(pi1, True)
    c0, c1 = root(2), root(2, True)
    k0 = root(1 + pi0/3 - root(3, True))
    k1 = root(1 + pi1/3 - root(3), True)
    bounded("sqrt(area of W)", k0, k1, ".56137", ".56138")
    # The diagonal half-width is a = sin(pi/12) = (sqrt(6)-sqrt(2))/4.
    a0, a1 = (root(6)-c1)/4, (root(6, True)-c0)/4
    bounded("junction, unit square", a0/k1, a1/k0, ".46104128", ".46104129")
    bounded("radius, unit square", 1/k1, 1/k0, "1.78132674", "1.78132675")
    bounded("axis intercept, unit square", (1-1/c0)/k1, (1-1/c1)/k0, ".52173852", ".52173853")
    # Recompute from four arc lengths and the central segment.
    length0 = pi0/(3*k1) + c0*(1-2*a1/k0)
    length1 = pi1/(3*k0) + c1*(1-2*a0/k1)
    bounded("interior, unit square", length0, length1, "1.975592884781500", "1.975592884781501")
    if not length0 < c0 + k0 <= c1 + k1 < length1:
        raise ArithmeticError("Construction and simplified lengths disagree")
    bounded("objective, unit square", 4+2*(c0+k0), 4+2*(c1+k1),
            "7.9511857695630010318329305", "7.9511857695630010318329306")
    bounded("target S", 4*(c0+k0), 4*(c1+k1), "7.90237153", "7.92")
    bounded("small largest piece", b0*(F("4.4")+root(".02")),
            b1*(F("4.4")+root(".02", True)), "8.04", "8.05")
    bounded("cut vertex", b0*(F("3.7")+root(".98")),
            b1*(F("3.7")+root(".98", True)), "8.31", "8.32")
    if not (b0*root("1.47") > 2 and b1*root(".98", True) < 2):
        raise ArithmeticError("Relative isoperimetry cutoffs failed")
    if not F(".7") + root(".51")/2 > 1:
        raise ArithmeticError("Baseline bracket bound failed")
    g0, g1 = root(".98")+root(".51")/2, root(".98", True)+root(".51", True)/2
    if not g1 < c0:
        raise ArithmeticError("Wrong endpoint for the concave minimum")
    bounded("opposite walls", 2+b0*(2+g0), 2+b1*(2+g1), "7.93", "7.94")
    bounded("coefficient in (6)", b0/4-k1*root(F(3,17), True),
            b1/4-k0*root(F(3,17)), ".207", ".208")
    print("All numerical bounds passed.")


if __name__ == "__main__":
    main()

