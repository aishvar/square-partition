"""Numerical check on exact-area polygonal competitors approaching equality.
Area from oriented edges, length and normals from coordinates, h from disk contacts.
"""

from itertools import pairwise
from math import cos, fsum, hypot, pi, sin, sqrt

c = sqrt(0.5)
k = sqrt(1 + pi / 3 - sqrt(3))
a = sin(pi / 12)
v = ((-c / 2, -c / 2), (c / 2, -c / 2), (c / 2, c / 2), (-c / 2, c / 2))


def area(vertices):
    return 0.5 * fsum(
        p[0] * q[1] - p[1] * q[0] for p, q in zip(vertices, vertices[1:] + vertices[:1])
    )


def center_flip(p):
    return (2 - p[0], 2 - p[1])


def support(n):
    # The maximum is at a smooth circular support, if feasible, or a corner.
    x, y = map(abs, n)
    if x < y:
        x, y = y, x
    if x - c >= y:
        return 1 - c * x
    return a * (x + y)


def test(n):
    arc = [(cos(pi * i / (12 * n)) - c, sin(pi * i / (12 * n))) for i in range(n + 1)]
    border = arc + [(y, x) for x, y in arc[-2::-1]]
    scale = 1 / sqrt(area([(0, 0)] + border))
    A = [(scale * x, scale * y) for x, y in border]
    C = [center_flip(p) for p in A]
    # Orient B by tracing from SE to the east endpoint. C's edges there
    # need reversing, and A must be traversed backwards from its junction.
    B = [(2, 0)] + list(reversed(C[n:])) + list(reversed(A[: n + 1]))
    D = list(map(center_flip, B))
    areas = list(map(area, [[(0, 0)] + A, B, [(2, 2)] + C, D]))
    assert all(abs(t - 1) < 1e-10 for t in areas), areas
    sides = []
    for i, pts in [(0, A), (2, C)]:
        for j, (p, q) in enumerate(pairwise(pts)):
            neighbor = (1 + i if j < n else 3 + i) % 4
            sides.append((i, neighbor, p, q))
    sides.append((1, 3, C[n], A[n]))
    length = []
    flux = []
    weight = []
    middle = []
    for i, j, p, q in sides:
        dx, dy = q[0] - p[0], q[1] - p[1]
        edge = hypot(dx, dy)
        normal = (dy / edge, -dx / edge)
        z = (v[j][0] - v[i][0], v[j][1] - v[i][1])
        f = z[0] * normal[0] + z[1] * normal[1]
        length.append(edge)
        flux.append(f * edge)
        if i in (0, 2):
            h = support(normal)
            weight.append(h * edge)
            assert abs(1 - f - h) < 1e-10
        else:
            middle.append(edge * (1 - f))
    assert abs(fsum(flux) - 2 * sqrt(2)) < 1e-10
    assert abs(fsum(length) - fsum(flux) - fsum(middle) - fsum(weight)) < 1e-10
    assert abs(fsum(middle)) < 1e-10
    deficit = fsum(weight) - 2 * k
    assert deficit > 0
    assert abs((fsum(length) - 2 * sqrt(2) - 2 * k) - deficit) < 1e-10
    print(
        f"{n:4d} subdivisions, full sum {4 + fsum(length):.13f}, Wulff deficit {deficit:.10g}"
    )
    return deficit


if __name__ == "__main__":
    seq = list(map(test, [2**j for j in range(11)]))
    assert all(earlier > later > 0 for earlier, later in pairwise(seq))
