#!/usr/bin/env python3
"""Exhaustively check the five-label boundary patterns and polygon certificates.

Standard library only.  There is no dependence on a convex solver or on a
precomputed enumeration.  JSON records only supply candidate witnesses.
"""
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path


VERTICES = tuple(range(5))
PAIRS = tuple(combinations(VERTICES, 2))
DIRECTIONS = ((1, 0), (0, 1), (-1, 0), (0, -1))  # right, top, left, bottom
N = 10**6                                 # scale of body coordinates
T = 5_595_000                             # 5.595 in the same units

# Corners in the wheel are SE, NE, NW, SW and label 4 is interior.
WHEEL = ([[0, 1], [1, 2], [2, 3], [3, 0]],
         [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)])
# The fan has A,M,B,C,D = 0,1,2,3,4 in boundary order.
FAN = ([[2, 3], [3, 4], [4, 0], [0, 1, 2]],
       [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (1, 3), (1, 4)])


def check(ok, message):
    if not ok:
        raise ValueError(message)


def root_area(points):
    """Return floor(N sqrt(area)) after checking convexity and orientation."""
    check(points and all(len(p) == 2 and all(type(c) is int for c in p)
                         for p in points), "expected nonempty integer point list")
    check(len(set(map(tuple, points))) == len(points), "repeated vertex")
    if len(points) <= 2:
        return 0
    twice = 0
    for (a, b), (c, d) in zip(points, points[1:] + points[:1]):
        for x, y in points:
            if (x, y) not in ((a, b), (c, d)):
                check((c-a)*(y-b) > (d-b)*(x-a), "polygon is not strictly CCW convex")
        twice += a*d - b*c
    check(twice > 0, "nonpositive area")
    return isqrt(twice // 2)


def body_bound(record):
    walls, pairs, bodies = (record[k] for k in ("walls", "pairs", "bodies"))
    check(len(bodies) == 5 and len(walls) == 4 and all(walls), "missing label or side")
    check(all(type(i) is int and i in VERTICES for line in walls + pairs
              for i in line), "invalid label")
    for i, j in pairs:
        check(i != j, "loop in graph")
        for x, y in bodies[i]:
            for u, v in bodies[j]:
                check((x-u)**2 + (y-v)**2 <= N*N, "body distance exceeds one")
    p = [root_area(body) for body in bodies]
    # The penalized objective is increasing in each p_i, including at ties.
    penalty = (7 * max(0, max(p) - N//2) + 9) // 10
    wall = sum(max(x*a + y*b for i in side for x, y in bodies[i])
               for side, (a, b) in zip(walls, DIRECTIONS))
    # -sqrt(5)*wall rounded down.  The sign matters for translated polygons.
    credit = isqrt(5 * wall * wall)
    if wall > 0:
        credit = -credit - 1
    bound = 2*sum(p) - penalty + credit
    check(bound >= T, f"insufficient lower bound {bound}/{N}")
    return bound


def bitset(items):
    return sum(1 << i for i in set(items))


def edge_mask(edges):
    return bitset(PAIRS.index(tuple(sorted(e))) for e in edges)


def connected(group, edges):
    """Flood from one vertex of the nonempty five-bit set 'group'."""
    found = group & -group
    for _ in range(4):  # paths on five vertices have at most four steps
        for k, (i, j) in enumerate(PAIRS):
            pair = (1 << i) | (1 << j)
            if (edges >> k) & 1 and found & pair:
                found |= group & pair
    return found == group


@cache
def connected_graphs():
    result = []
    for edges in range(1 << len(PAIRS)):
        if connected(31, edges):
            # One representative from each complementary pair suffices.
            cuts = {g for g in range(1, 16)
                    if connected(g, edges) and connected(31 ^ g, edges)}
            result.append((edges, cuts))
    return result


def words(w=(0,)):
    """All cyclic words of length <=8, labeling by order of first occurrence."""
    if len(w) == 1 or w[-1] != w[0]:
        yield w
    if len(w) < 8:
        for i in range(min(5, max(w) + 2)):
            if i != w[-1]:
                yield from words(w + (i,))


def allowed(w):
    cycle = list(zip(w, w[1:] + w[:1]))
    required = edge_mask((i, j) for i, j in cycle if i != j)
    bad = {g for g in range(1, 16)
           if sum(((g >> i) ^ (g >> j)) & 1 for i, j in cycle) > 2}
    for edges, cuts in connected_graphs():
        if edges & required == required and cuts.isdisjoint(bad):
            yield edges


def wall_mask(sides):
    return sum(mask << (5*j) for j, mask in enumerate(sides))


def all_patterns():
    """Begin at SE. Choose the runs of the next three corners in order."""
    raw = Counter()
    patterns = set()
    for w in words():
        candidates = list(allowed(w))
        if not candidates:
            continue
        # The SE run appears at both ends of a traversal. For a single
        # run all placements are identical, so count that case once.
        v = w + w[:1]
        r = len(w) if len(w) > 1 else 0
        for a, b, c in combinations_with_replacement(range(r+1), 3):
            indices = (0, a, b, c, r)
            walls = wall_mask(bitset(v[i:j+1]) for i, j in zip(indices, indices[1:]))
            raw[len(w)] += len(candidates)
            patterns.update((e, walls) for e in candidates)
    return raw, patterns


def orbit(walls, pairs):
    """Relabel vertices and apply every symmetry of the square."""
    for p in permutations(VERTICES):
        edges = edge_mask((p[i], p[j]) for i, j in pairs)
        sides = [bitset(p[i] for i in side) for side in walls]
        for seq in (sides, sides[::-1]):
            for j in range(4):
                yield edges, wall_mask(seq[j:] + seq[:j])


def main():
    records = json.loads(Path(__file__).with_name("bodies.json").read_text())
    bounds = [body_bound(rec) for rec in records]
    print(f"{len(records)} body certificates. Smallest lower bound {min(bounds)}/{N}.")
    raw, patterns = all_patterns()
    print("Word counts including graph and corner choices:", dict(sorted(raw.items())))
    print(f"{sum(raw.values())} choices, {len(patterns)} distinct graph and wall patterns.")
    cover = defaultdict(set)
    for rec in records:
        for edges, walls in orbit(rec["walls"], rec["pairs"]):
            cover[edges].add(walls)
    exceptions = {"wheel": set(orbit(*WHEEL)), "fan": set(orbit(*FAN))}
    count = Counter()
    for e, f in sorted(patterns):
        # Subset in both coordinates. Extra contacts in a template only
        # weaken the bound. The analytic exceptions must match exactly.
        if any(e & a == e and any(f & b == f for b in masks)
               for a, masks in cover.items()):
            count["certificate"] += 1
            continue
        for name, pairs in exceptions.items():
            if (e, f) in pairs:
                count[name] += 1
                break
        else:
            raise ValueError(f"uncovered graph {e}, walls {f}")
    print("Coverage:", dict(sorted(count.items())))
    check(len(patterns) == 24713 and count == {"certificate": 24708, "wheel": 1, "fan": 4},
          "pattern count changed")
    print("All graph and body checks passed.")


if __name__ == "__main__":
    main()
