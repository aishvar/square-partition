#!/usr/bin/env python3
"""Check the seven-part hexagon proof by exact arithmetic.

Each line of hexagon-bodies.json between the outer brackets stores
    [seven wall incidence codes, adjacency mask, seven lists of vertices].
The graph and wall possibilities are generated here from scratch.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path

from graphs import N, bitset, check, root_area
from pentagon import root, high, arctan

V = tuple(range(7))
PAIRS = tuple(combinations(V, 2))
EDGE = {p: 1 << j for j, p in enumerate(PAIRS)}
W6, W7, CUT = tuple(range(6)), V, (0, 1, 0, 2, 3, 4, 5, 6)
T = 8_529_200                       # target in millionths
M = 10**14                          # scale for wall vectors


def scalar():
    x, X = arctan(5)
    y, Y = arctan(239)
    pi, PI = 16*x-4*Y, 16*X-4*y
    h, H = root(3), high(3)
    r, R = root(7/(2*H)), high(7/(2*h))
    s, S = 2*root(7/(6*H)), 2*high(7/(6*h))
    check(Q("8.52913441785") < 6*r <= 6*R < Q(T, N), "hexagon scale")
    check(Q("16.39230484541") < 6+6*h < 6+6*H < Q("16.39230484542"), "unit side")
    b, B = root(4*pi/3), high(4*PI/3)
    w, W = root(2*pi), high(2*PI)
    c, C = 2*root(pi), 2*high(PI)
    check(0 < b < B < w < W < c < C < 2*b, "coefficients")
    D = Q(".32")
    check((3*S+Q(T, N))/root(pi)-7 < Q(".591"), "fragmentation budget")
    r0, R0 = 1-high(Q(1, 2)), 1-root(Q(1, 2))
    check(R0 < D < 2*r0 and D < 1-high(Q(1, 3)), "branch order")
    check(2*(1-D)+root(1-2*(1-D)**2)-1 > Q(".634"), "largest retained piece")
    check(root(2)-1+root(2*(D-R0)-(D-R0)**2)-(D-r0) > Q(".618"), "split cap")
    check(b*(1+root(2))/7 > Q(".70"), "merging")
    check(2*r > B and b*(1+root(2)) > C, "perimeter profile")
    target = 2*Q(T, N)
    check(5*b+2*c > target, "two interior regions")
    check(3*b+3*w+c > target, "six on the wall, three single-side contacts")
    check(b+6*w > target, "seven on the wall, six single-side contacts")

    def profile(u):
        return min(b*root(u), root(2*pi/3*(u+Q(7, 6))), 2*r)
    j1, j2, j3 = b*(1-D), profile(2-2*D), profile(3-2*D)
    check(j1 < j2 < j3, "profile order")
    loss = (B-Q("1.4"))*D
    check(5*b+2*(j1+j2)-loss > Q("17.41") > target, "two repeated labels")
    check(6*b+j2+j3-loss > Q("17.09") > target, "large split")
    check(6*b+j1+j2+min(c-B, 3*(w-B))-loss > Q("17.14") > target, "small split")

    def interval(v, V):
        return (int(v*M//1), int(V*M//1)+1)
    a, z, t, v, w = interval(s, S), (0, 0), interval(s/2, S/2), interval(r, R), interval(-R, -r)
    d, q = interval(-S, -s), interval(-S/2, -s/2)
    return [(a, z), (t, v), (q, v), (d, z), (q, w), (t, w)]


def witness(record, normals):
    codes, e, bodies = record
    check(len(codes) == len(bodies) == 7 and all(type(i) is int and 0 <= i < 64
          for i in codes), "malformed template")
    check(type(e) is int and 0 <= e < (1 << 21), "invalid mask")
    p = [root_area(q) for q in bodies]
    for i, j in PAIRS:
        if EDGE[i, j] & e:
            for x, y in bodies[i]:
                for u, v in bodies[j]:
                    check((x-u)**2+(y-v)**2 <= N*N, "distance exceeds one")
    cost = 0
    for j, ((a, A), (b, B)) in enumerate(normals):
        cost += max(max(a*x, A*x)+max(b*y, B*y)
                    for i in V if codes[i] >> j & 1 for x, y in bodies[i])
    penalty = (64*max(0, max(p)-350_000)+99)//100
    value = 2*sum(p) + (-cost)//M - penalty
    check(value > T, f"insufficient certificate {value}")
    return (tuple(codes), e), value


def edge(i, j):
    return EDGE[min(i, j), max(i, j)]


def graph_masks(w):
    """Boundary chords use the cyclic order of the listed labels.

    An edge cannot cross another edge on four distinct labels. When label
    6 is interior it also cannot cross the path between two of its neighbors
    through 6. No two such length-two paths are required to be disjoint.
    In CUT, label 1 is isolated from the other five by label 0.
    """
    order = (0, 2, 3, 4, 5, 6) if w == CUT else w
    cycle = sum(edge(i,j) for i,j in zip(order, order[1:]+order[:1]))
    if w == CUT:
        cycle |= edge(0, 1)
    diagonals = [edge(i,j) for i,j in combinations(order, 2) if not edge(i,j) & cycle]
    forbidden = [edge(a,c) | edge(b,d) for a,b,c,d in combinations(order, 4)]
    if w == W6:
        diagonals.extend(edge(i, 6) for i in order)
        for a,b,c,d in combinations(order, 4):
            forbidden.append(edge(a,c) | edge(b,6) | edge(d,6))
            forbidden.append(edge(b,d) | edge(a,6) | edge(c,6))
    maximal = []
    for size in range(len(diagonals), -1, -1):
        for chosen in combinations(diagonals, size):
            mask = cycle | sum(chosen)
            if any(mask & f == f for f in forbidden):
                continue
            if not any(mask & other == mask for other in maximal):
                maximal.append(mask)
    return maximal


def rotations(f):
    for seq in (f, f[::-1]):
        for j in range(len(f)):
            yield seq[j:]+seq[:j]


@cache
def relabel(e, p):
    return sum(edge(p[i], p[j]) for i, j in PAIRS if EDGE[i, j] & e)


@cache
def orders(codes):
    blocks = [[i for i in V if codes[i] == u] for u in sorted(set(codes))]
    result = []
    for arr in product(*(permutations(b) for b in blocks)):
        old = sum(arr, ())
        result.append(tuple(old.index(i) for i in V))
    return result


def canonical(f):
    best, maps = None, set()
    for g in rotations(f):
        codes = tuple(bitset(j for j, labels in enumerate(g) if labels >> i & 1) for i in V)
        key = tuple(sorted(codes))
        if best is None or key < best:
            best, maps = key, set()
        if best == key:
            maps.update(orders(codes))
    return best, maps


def wall_list(w):
    r = len(w)
    for j in range(r):
        z = w[j:]+w[:j+1]
        for a in combinations_with_replacement(range(r+1), 5):
            indices = (0,)+a+(r,)
            f = tuple(bitset(z[u:v+1]) for u,v in zip(indices, indices[1:]))
            one = sum(sum(t >> i & 1 for t in f) == 1 for i in (V[1:] if w == CUT else V))
            if one <= (5 if w == W7 else 2):
                yield f


def possibilities(w):
    edges = graph_masks(w)
    walls = set(wall_list(w))
    found = set()
    for f in walls:
        key, maps = canonical(f)
        for e in edges:
            found.add((key, min(relabel(e, p) for p in maps)))
    print(f"{w} gives {len(edges)} maximal graphs, {len(walls)} wall placements,"
          f" {len(found)} tests up to symmetry.", flush=True)
    return found


def wheel():
    f = tuple(bitset((i, (i+1) % 6)) for i in range(6))
    e = sum(edge(i, (i+1) % 6)+edge(i, 6) for i in range(6))
    key, maps = canonical(f)
    return key, min(relabel(e, p) for p in maps)


def main():
    normals = scalar()
    data = json.loads(Path(__file__).with_name("hexagon-bodies.json").read_text())
    cover = dict(witness(rec, normals) for rec in data)
    print(f"{len(cover)} witnesses. Lowest rounded value {min(cover.values())}/{N}.", flush=True)
    tests = set()
    for w, n in [(W6, 1306), (W7, 2770), (CUT, 2538)]:
        cases = possibilities(w)
        check(len(cases) == n, "enumeration count changed")
        tests.update(cases)
    check(tests - set(cover) == {wheel()} and set(cover) <= tests, "coverage differs from wheel")
    print("Only the analytic wheel remains. All hexagon checks passed.")


if __name__ == "__main__":
    main()

