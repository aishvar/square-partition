#!/usr/bin/env python3
"""Check the six-region lower bound, including every conditional average.

Standard library, integers throughout.  The JSON file supplies candidate bodies
only.  No graph enumeration, rate or optimality claim is taken on trust.
"""
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import isqrt
from pathlib import Path

from graphs import bitset, check, root_area, N, DIRECTIONS

V = tuple(range(6))
PAIRS = tuple(combinations(V, 2))
EDGE = {pair: 1 << i for i, pair in enumerate(PAIRS)}
T = 7_201_400                        # millionths of enlarged interface length
BASE = 120                           # rates are in thousandths


def edge(i, j):
    return EDGE[min(i, j), max(i, j)]


def subsets(mask):
    a = mask
    while True:
        yield a
        if not a:
            return
        a = (a-1) & mask


def geometric(rec, marked=(), discount=0):
    walls, pairs, bodies = (rec[k] for k in ("walls", "pairs", "bodies"))
    check(len(walls) == 4 and all(walls) and len(bodies) == 6, "incomplete template")
    check(all(type(i) is int and i in V for row in walls+pairs for i in row),
          "invalid label")
    p = [root_area(q) for q in bodies]
    mask = 0
    for i, j in pairs:
        check(i != j, "loop")
        mask |= edge(i, j)
        for x, y in bodies[i]:
            for u, v in bodies[j]:
                limit = N-discount if (i,j) in marked else N
                check((x-u)**2+(y-v)**2 <= limit*limit, "excess distance")
    height = sum(max(x*a+y*b for i in wall for x, y in bodies[i])
                 for wall, (a, b) in zip(walls, DIRECTIONS))
    credit = isqrt(6*height*height)
    if height > 0:
        credit = -credit-1
    return tuple(map(bitset,walls)), mask, p, 2*sum(p)+credit


def witness(rec):
    f, mask, p, bound = geometric(rec)
    slack = bound-T
    check(slack >= 0, "bound fails at D = 0")
    # At D = .293 and .46 each penalized expression is nondecreasing
    # in every p_i.  Rounding all p_i down in it is conservative.
    rate = BASE
    for loss, gain in ((586, 1253), (920, 2230)):
        numerator = loss*max(p)-1000*slack
        denominator = 1000*gain
        rate = max(rate, -(-numerator//denominator))
    return f, mask, rate, slack


@cache
def pairs_of(mask):
    return tuple(pair for i, pair in enumerate(PAIRS) if mask >> i & 1)


def connected(mask, labels):
    found = labels & -labels
    for _ in range(5):
        last = found
        for i, j in pairs_of(mask):
            pair = (1 << i) | (1 << j)
            if pair & found:
                found |= pair & labels
        if found == last:
            break
    return found == labels


def graph_list():
    for mask in range(1 << len(PAIRS)):
        if connected(mask, 63):
            # One representative of each complementary pair of subsets.
            cuts = {g for g in range(1, 32)
                    if connected(mask, g) and connected(mask, 63 ^ g)}
            yield mask, cuts


def words(w=(0,)):
    """Restricted growth words.  No alternating subsequence a,b,a,b."""
    if len(w) == 1 or w[-1] != w[0]:
        yield w
    if len(w) == 10:
        return
    for i in range(min(6, max(w)+2)):
        if i == w[-1]:
            continue
        # A new alternating subsequence must end in i.  Use the first
        # earlier i as its second letter if any such subsequence exists.
        if i in w and set(w[:w.index(i)]) & set(w[w.index(i)+1:]):
            continue
        yield from words(w+(i,))


def wall_placements(w, sides=4):
    v = w+w[:1]
    r = len(w) if len(w) > 1 else 0
    for middle in combinations_with_replacement(range(r+1), sides-1):
        corners = (0,)+middle+(r,)
        yield tuple(bitset(v[i:j+1]) for i, j in zip(corners, corners[1:]))


def possibilities(sides=4):
    graphs = list(graph_list())
    count = Counter()
    for w in words():
        cycle = list(zip(w, w[1:]+w[:1]))
        required = 0
        for i, j in cycle:
            if i != j:
                required |= edge(i, j)
        bad = {g for g in range(1, 32)
               if sum(((g >> i) ^ (g >> j)) & 1 for i, j in cycle) > 2}
        edges = [e for e, cuts in graphs if e & required == required and bad.isdisjoint(cuts)]
        walls = set(wall_placements(w, sides))
        count[len(w)] += len(walls)*len(edges)
        yield walls, edges
    print("Choices by run count (duplicate wall placements per word removed):", dict(sorted(count.items())))
    if sides == 4:
        check(sum(count.values()) == 574860, "square enumeration count changed")
    elif sides == 5:
        check(sum(count.values()) == 1189642, "pentagon enumeration count changed")


# Canonicalize the wall information first. Each label has a bit per wall in its incidence
# code.  Take the lexicographically smallest sorted list of six such codes
# over the polygon symmetries.  Keep ALL label bijections attaining it.
@cache
def orderings(codes):
    blocks = [tuple(i for i in V if codes[i] == c) for c in sorted(set(codes))]
    result = []
    for orders in product(*(permutations(block) for block in blocks)):
        original = sum(orders, ())
        result.append(tuple(original.index(i) for i in V))
    return tuple(result)


@cache
def canonical(walls):
    best, relabel = None, set()
    for seq in (walls, walls[::-1]):
        for j in range(len(walls)):
            f = seq[j:]+seq[:j]
            codes = tuple(bitset(k for k in range(len(walls)) if f[k] >> i & 1) for i in V)
            key = tuple(sorted(codes))
            if best is None or key < best:
                best, relabel = key, set()
            if key == best:
                relabel.update(orderings(codes))
    return best, tuple(sorted(relabel))


@cache
def permute(mask, p):
    return sum(edge(p[i], p[j]) for i, j in pairs_of(mask))


def orbit_id(f, e):
    key, maps = canonical(f)
    return key, min(permute(e, p) for p in maps)


def subwalls(walls, chosen=()):
    """All nonempty subsets compatible with a common label at each corner."""
    if len(chosen) == len(walls):
        if chosen[0] & chosen[-1]:
            yield chosen
        return
    for a in subsets(walls[len(chosen)]):
        if a and (not chosen or a & chosen[-1]):
            yield from subwalls(walls, chosen+(a,))


def covering(records):
    cover = defaultdict(dict)
    slacks = []
    for record in records:
        walls, e, rate, slack = witness(record)
        slacks.append(slack)
        for g in subwalls(walls):
            key, maps = canonical(g)
            table = cover[key]
            for p in maps:
                mask = permute(e, p)
                if mask not in table or rate < table[mask]:
                    table[mask] = rate
    print(f"{len(slacks)} witnesses. Minimum slack at D = 0 is {min(slacks)}/{N}.")
    return cover


TREE = ([[0,1],[1,2,3],[3,4,5],[0,5]],
        [(0,1),(0,2),(0,4),(0,5),(1,2),(2,3),(2,4),(3,4),(4,5)])
WHEEL = ([[0,1],[1,2],[2,3],[0,3,4]],
         [(0,1),(0,4),(0,5),(1,2),(1,5),(2,3),(2,5),(3,4),(3,5),(4,5)])


def exceptional(cover):
    prices = {orbit_id(tuple(map(bitset,f)),sum(edge(i,j) for i,j in e)): rate
              for (f,e),rate in ((TREE,480),(WHEEL,430))}
    used = set()
    needed = defaultdict(dict)
    for walls, edges in possibilities():
        for f in walls:
            key, maps = canonical(f)
            # One canonical ordering suffices because the covering stores all.
            for e in edges:
                needed[key][permute(e, maps[0])] = (f, e)
    high = {}
    for key, cases in needed.items():
        unresolved = set(cases)
        for rate, mask in sorted((r, m) for m, r in cover[key].items()):
            if not unresolved:
                break
            # Subset tests. Iterate whichever list is shorter.
            if len(unresolved) > 1 << len(pairs_of(mask)):
                hits = {e for e in subsets(mask) if e in unresolved}
            else:
                hits = {e for e in unresolved if e & mask == e}
            if rate > BASE:
                for e in hits:
                    f, original = cases[e]
                    ident = orbit_id(f, original)
                    check(ident not in high or high[ident][2] == rate, "asymmetric rates")
                    high[ident] = (f, original, rate)
            unresolved -= hits
        for e in unresolved:
            f, original = cases[e]
            ident = orbit_id(f,original)
            check(ident in prices, f"uncovered pattern {f,original}")
            used.add(ident)
            high[ident] = f, original, prices[ident]
    check(len(used)==2, "expected exactly two analytic orbits")
    largest = max(r for f, e, r in high.values())
    print(f"All cases covered. {len(high)} orbits above .120, maximum rate {largest}/1000.")
    check(largest <= 480, "rate exceeds .48")
    return high


def alternatives(f, e, j):
    """Hold other groups fixed.  The varying group currently has label j.

    A includes actual edge neighbors and any extra neighbors in the collar.
    Assignment to h adds a star on A centered at h.  Each edge of the old
    star may or may not already occur away from this group.  Similarly j
    can be present on any touched wall independently of this group.
    """
    neighbors = [i for i in V if i != j and edge(i, j) & e]
    sides = bitset(k for k in range(4) if f[k] >> j & 1)
    for size in range(3, len(neighbors)+2):
        for others in combinations(neighbors, size-1):
            labels = (j,)+others
            stars = [sum(edge(h, i) for i in labels if i != h) for h in labels]
            for removed in subsets(stars[0]):
                fixed = e ^ removed
                for touched in subsets(sides):
                    for only in subsets(touched):
                        base = tuple(x ^ (1 << j) if only >> k & 1 else x
                                     for k, x in enumerate(f))
                        yield min(2,bin(touched).count("1")), [(tuple(x | (1 << h) if touched >> k & 1 else x
                                      for k, x in enumerate(base)), fixed | star)
                               for h, star in zip(labels, stars)]


def conditional(high):
    @cache
    def rate(f, e):
        return high.get(orbit_id(f, e), (None, None, BASE))[2]
    worst, count = Counter(), Counter()
    for f, e, r in high.values():
        if 6*r <= 1000:
            continue
        for j in V:
            for walls,cases in alternatives(f, e, j):
                k = len(cases)
                total = sum(rate(*pair) for pair in cases)
                worst[k,walls] = max(worst[k,walls], total)
                count[k,walls] += 1
                check(total <= (1992,1408,996)[walls], f"conditional sum fails at {cases}")
    print("Families checked by augmented neighbor and capped wall counts:", dict(sorted(count.items())))
    print("Maximum sums in thousandths in these families:", dict(sorted(worst.items())))


def wheel_geometry():
    # The wheel in the paper, up to an orthogonal change of coordinates.
    # 1=A+, 0=B+, 2=A-, 3=B-, 4=D, 5=C.
    cases = [((), 0, 0),
             (((1,2),), 520, 800), (((0,1),), 550, 850),
             (((0,4),), 510, 1140), (((1,5),), 490, 1260),
             (((0,5),), 450, 880), (((4,5),), 550, 1090),
             (((0,4),(3,4)), 380, 2040)]
    bodies = json.loads(Path(__file__).with_name("six-edges.json").read_text())
    check(len(cases)==len(bodies), "missing wheel certificate")
    for (marks,discount,cap),q in zip(cases,bodies):
        rec = {"walls":WHEEL[0],"pairs":WHEEL[1],"bodies":q}
        _,_,p,bound = geometric(rec,marks,discount*1000)
        # Use an upper bound for the *true* maximum square root of area.
        if not marks:
            check(bound >= 7138000 and max(p)+1 <= 600000, "wheel area budget")
        else:
            check(max(p)+1 <= 910000 and bound+discount*cap > T, "edge length cap")
    print("All eight wheel certificates passed.")


def main():
    records = json.loads(Path(__file__).with_name("six-bodies.json").read_text())
    high = exceptional(covering(records))
    conditional(high)
    wheel_geometry()
    print("All six-region graph and averaging checks passed.")


if __name__ == "__main__":
    main()
