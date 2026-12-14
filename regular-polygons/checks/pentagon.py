#!/usr/bin/env python3
"""Six equal areas in a regular pentagon. Exact scalar and graph checks."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

from graphs import N, bitset, root_area, check
from six import edge, canonical, permute, possibilities, subwalls, pairs_of

T = 6_988_100                     # target in millionths
M = 10**14                        # scale for the side vectors


def root(x, up=False):
    x = Q(x)
    scale = 10**30
    return Q(isqrt(scale**2*x.numerator//x.denominator)+int(up), scale)


def high(x):
    return root(x, True)


def arctan(d, n=24):
    partial = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    following = partial+Q((-1)**n, (2*n+1)*d**(2*n+1))
    return min(partial, following), max(partial, following)


def bounds():
    pi, PI = Q("3.14159265358979323846"), Q("3.14159265358979323847")
    l, h = arctan(5)
    g, G = arctan(239)
    check(pi < 16*l-4*G <= 16*h-4*g < PI, "Machin's identity")
    u, U = root(5), high(5)
    # tau = tan(pi/5) and tau2 = tan(2pi/5)
    t, t1 = root(5-2*U), high(5-2*u)
    t2 = root(5+2*u)
    r, R = root(6/(5*t1)), high(6/(5*t))
    s, S = 2*root(6*t/5), 2*high(6*t1/5)
    a, A = (root(3)-1/t)/2, (high(3)-1/t1)/2
    k, K = root(Q(5, 2)*(pi/15-A)), high(Q(5, 2)*(PI/15-a))
    length, LENGTH = 5*r+2*k, 5*R+2*K
    check(0 < a and A/k < r and K < Q(".39"), "the model fits")
    check(Q("6.988026786979") < length <= LENGTH < Q(T, N), "enlarged length")
    check(Q("12.483993776897") < 5+2*length/S <= 5+2*LENGTH/s < Q("12.483993776898"),
          "unit-side minimum")
    check((5*S/2+Q(T, N))/root(pi)-6 < Q(".577") < Q(".41")*root(2), "deficit")
    check(r*r*(t2-2*t1) > 1, "nonadjacent gap")
    check(root(6*pi/5)*(1+root(2))/6 > Q(".78"), "saving")
    # Multiply the side length and coordinates by interval arithmetic.
    c, C = (u-1)/4, (U-1)/4
    d, D = (u+1)/4, (U+1)/4
    v, V = root(10+2*u)/4, high(10+2*U)/4
    w, W = root(10-2*U)/4, high(10-2*u)/4
    def mult(lo, hi):
        values = (lo*s, lo*S, hi*s, hi*S)
        return int(min(values)*M//1), int(max(values)*M//1)+1
    return [(mult(1,1), mult(0,0)), (mult(c,C), mult(v,V)),
            (mult(-D,-d), mult(w,W)), (mult(-D,-d), mult(-W,-w)),
            (mult(c,C), mult(-V,-v))]


def witness(record, walls_scaled):
    f, e, q = (record[x] for x in ("walls", "pairs", "bodies"))
    check(len(f) == 5 and all(f) and len(q) == 6, "incomplete template")
    check(all(type(i) is int and 0 <= i < 6 for row in f+e for i in row), "bad label")
    p = [root_area(poly) for poly in q]
    mask = 0
    for i, j in e:
        check(i != j, "loop")
        mask |= edge(i, j)
        for x, y in q[i]:
            for u, v in q[j]:
                check((x-u)**2+(y-v)**2 <= N*N, "excess body distance")
    cost = 0
    for wall, ((a, A), (b, B)) in zip(f, walls_scaled):
        cost += max(max(a*x, A*x)+max(b*y, B*y) for i in wall for x, y in q[i])
    # Round the signed cost upwards. The full area expression is increasing.
    penalty = (82*max(0, max(p)-390_000)+99)//100
    value = 2*sum(p)+(-cost)//M-penalty
    check(value >= T, f"insufficient certificate {value}")
    return tuple(map(bitset, f)), mask, value


def wheel():
    # Label i is the corner between walls i-1 and i, label 5 is central.
    f = tuple((1 << i) | (1 << ((i+1) % 5)) for i in range(5))
    e = sum(edge(i, (i+1) % 5)+edge(i, 5) for i in range(5))
    return f, e


def maximal(edges):
    """Subgraphs suffice whenever all supersets are tested."""
    found = []
    for e in sorted(edges, key=lambda x: -len(pairs_of(x))):
        if not any(e & a == e for a in found):
            found.append(e)
    return found


def main():
    normals = bounds()
    records = json.loads(Path(__file__).with_name("pentagon-bodies.json").read_text())
    checked = [witness(rec, normals) for rec in records]
    print(f"{len(checked)} witnesses. Lowest rounded value {min(t[2] for t in checked)}/{N}.",
          flush=True)
    # For each wall type, enumerate the graph masks that suffice. A template
    # works for any subset of its listed side contacts and of its graph edges.
    # As in six.py, store all tied canonical relabelings of each certificate.
    coverage = defaultdict(set)
    for f, e, _ in checked:
        for walls in subwalls(f):
            key, maps = canonical(walls)
            coverage[key].update(permute(e, p) for p in maps)
    print(f"{len(coverage)} wall classes in the polygon cover.", flush=True)
    wf, we = wheel()
    wheel_key, wheel_maps = canonical(wf)
    wheel_edges = {permute(we, p) for p in wheel_maps}
    seen = set()
    stats = Counter()
    for walls, edges in possibilities(5):
        # All nonmaximal admissible graphs are covered automatically.
        masks = maximal(edges)
        for f in walls:
            key, maps = canonical(f)
            for e in masks:
                a = permute(e, maps[0])
                if (key, a) in seen:
                    continue
                seen.add((key, a))
                if any(a & b == a for b in coverage[key]):
                    stats["polygon"] += 1
                elif key == wheel_key and a in wheel_edges:
                    stats["wheel"] += 1
                else:
                    raise ValueError(f"uncovered pattern {f}, {pairs_of(e)}")
    print("Tests after maximal graph pruning and a canonical wall ordering:", dict(stats))
    check(stats == {"polygon": 37194, "wheel": 1}, "enumeration count changed")
    print("All pentagon calculations passed.")


if __name__ == "__main__":
    main()
