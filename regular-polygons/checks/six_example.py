#!/usr/bin/env python3
"""Construct and check a rational partition of total perimeter below 9.879893.

No trigonometric functions or floating-point operations are used.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, lcm

from graphs import check

SCALE = 10**12
N = 256
a, x, h, y, k, z, t, u = (Q(c, SCALE) for c in
    (166346837547, 414163315873, 273399862165, 619795997007,
     158513040831, 614254760648, 403040877768, 246275315254))
W, P, R, C, T, S = (a, 0), (x, h), (y, k), (z, 0), (t, Q(1, 2)), (1, u)
ARCS = ((W, P), (P, T), (P, R), (R, S), (C, R))
PARAMS = (-106780380091, -24527161684, -42018592897, -113916989270, -17473361096)


def path(A, B, param):
    """Sample a rational parametrization of a circle and round the vertices."""
    v = Q(param, SCALE)
    dx, dy = B[0]-A[0], B[1]-A[1]
    result = []
    for j in range(N+1):
        q = v*Q(2*j-N, N)
        r = Q(1, 2)+(1+v*v)*q/(2*v*(1+q*q))
        s = (q*q-v*v)/(2*v*(1+q*q))
        p = (A[0]+r*dx-s*dy, A[1]+r*dy+s*dx)
        result.append(tuple(Q(round(c*SCALE), SCALE) for c in p))
    check(result[0] == A and result[-1] == B, "incorrect endpoints")
    return result


def integral(g):
    """Integral of (x dy - y dx)/2 along the open polyline."""
    return sum(a*d-b*c for (a, b), (c, d) in zip(g, g[1:])) / Q(2)


def adjust(g, axis, value):
    """Translate all interior points in one coordinate. The integral is affine."""
    def translate(delta):
        dx, dy = (delta, 0) if axis == 0 else (0, delta)
        return g[:1]+[(b+dx, c+dy) for b, c in g[1:-1]]+g[-1:]
    initial = integral(g)
    return translate((value-initial)/(integral(translate(1))-initial))


def construction():
    A, B, D, E, F = [path(*pair, v) for pair, v in zip(ARCS, PARAMS)]
    B = adjust(B, 0, Q(1, 6)-t/4-integral(A))
    D = adjust(D, 1, integral(F)-integral(A)-Q(1, 12))
    E = adjust(E, 1, u/2-integral(F)-Q(1, 12))
    return A, B, D, E, F


def orient(A, B, C):
    return (B[0]-A[0])*(C[1]-A[1])-(B[1]-A[1])*(C[0]-A[0])


def embedded(vertices):
    """Verify the prescribed embedded graph in the closed upper rectangle."""
    # Integer coordinates on one common grid simplify all segment predicates.
    scale = lcm(*(v.denominator for g in vertices for p in g for v in p))
    segments = []
    seen = set()
    for g, (A, B) in zip(vertices, ARCS):
        check(g[0] == A and g[-1] == B, "wrong incidence")
        for p in g[1:-1]:
            check(0 < p[0] < 1 and 0 < 2*p[1] < 1, "vertex outside open rectangle")
            check(p not in seen and p not in (W, P, R, C, T, S), "repeated point")
            seen.add(p)
        grid = [(int(b*scale), int(c*scale)) for b, c in g]
        for b, c in zip(grid, grid[1:]):
            check(b != c, "collapsed segment")
            segments.append((b, c, min(b[0], c[0]), max(b[0], c[0]),
                             min(b[1], c[1]), max(b[1], c[1])))
    check(0 < a < z < 1 and 0 < t < 1 and 0 < 2*u < 1, "wrong boundary order")
    check(0 < x < y < 1 and 0 < 2*k < 2*h < 1, "bad junctions")
    # Overlapping bounding boxes reduce the number of orientation tests.
    for (A, B, l, r, b, c), (D, E, L, R0, d, e) in combinations(segments, 2):
        if l > R0 or L > r or b > e or d > c:
            continue
        if A in (D, E) or B in (D, E):
            check(orient(A, B, D) or orient(A, B, E), "collinear incident segments")
        else:
            check(orient(A, B, D)*orient(A, B, E) > 0 or
                  orient(D, E, A)*orient(D, E, B) > 0, "nonincident segments meet")
    return scale, segments


def main():
    curves = construction()
    scale, segments = embedded(curves)
    A, B, D, E, F = map(integral, curves)
    check(A+B+t/4 == Q(1, 6), "upper left area")
    check(F-D-A == Q(1, 12), "internal half area")
    check(u/2-E-F == Q(1, 12), "right half area")
    # The four faces have area 1/6, 1/12, 1/12, 1/6 in the half square.
    precision = 10**16
    length = 0
    for (b, c), (d, e), *_ in segments:
        sq = (d-b)**2+(e-c)**2
        length += isqrt(sq*precision**2//scale**2)+1
    total = 4+2*a+4*Q(length, precision)
    check(total < Q("9.879893"), "upper target")
    print(f"Verified all {len(segments)} upper segments and all exact areas.")
    print(f"Total perimeter < {total} < 9.879893.")


if __name__ == "__main__":
    main()
