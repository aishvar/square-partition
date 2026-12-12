"""Independent finite stress test of combinatorial components of the proof."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import hypot, pi, sqrt


def all_labels(remaining, blocks=()):
    # Force the smallest unused face into the next label. This removes label permutations.
    if len(remaining) == 3:
        yield blocks + (remaining,)
        return
    start = min(remaining)
    for b, c in combinations(sorted(remaining - {start}), 2):
        group = frozenset((start, b, c))
        yield from all_labels(remaining - group, blocks + (group,))


def faces(triangular):
    nx, ny = (3, 2) if triangular is not None else (4, 3)
    for y in range(ny):
        for x in range(nx):
            a = (x, y)
            b = (x + 1, y)
            c = (x + 1, y + 1)
            d = (x, y + 1)
            if triangular is None:
                yield (a, b, c, d)
                continue
            # Don't put a diagonal through a corner of the outer square.
            diag = (
                (x == 0 and y == 1) or (x == 2 and y == 0) or (x == 1 and triangular[y])
            )
            if diag:
                yield (a, b, c)
                yield (a, c, d)
            else:
                yield (a, b, d)
                yield (c, d, b)


def parts(active, neighbors):
    unseen = set(active)
    while unseen:
        block = set()
        todo = [unseen.pop()]
        while todo:
            j = todo.pop()
            block.add(j)
            nb = unseen & neighbors[j]
            unseen -= nb
            todo.extend(nb)
        yield frozenset(block)


def test(kind):
    polys = list(faces(kind))
    n = len(polys)
    assert n == 12
    X = max(v[0] for p in polys for v in p)
    Y = max(v[1] for p in polys for v in p)
    pairs = defaultdict(list)
    g = [set() for _ in polys]
    for i, p in enumerate(polys):
        for a, b in zip(p, p[1:] + p[:1]):
            pairs[tuple(sorted([a, b]))].append(i)
    inside = []
    outside = []
    corners = [(0, 0), (X, 0), (X, Y), (0, Y)]
    corner_cells = []
    for v in corners:
        unique = [i for i, face in enumerate(polys) if v in face]
        assert len(unique) == 1
        corner_cells.append(unique[0])
    for ((x, y), (s, t)), adj in pairs.items():
        if len(adj) == 2:
            i, j = adj
            g[i].add(j)
            g[j].add(i)
            inside.append((i, j, 2 * hypot((x - s) / X, (y - t) / Y)))
        else:
            if y == t == 0:
                key = (0, x)
            elif x == s == X:
                key = (1, y)
            elif y == t == Y:
                key = (2, -x)
            elif x == s == 0:
                key = (3, -y)
            else:
                raise ValueError()
            outside.append((*key, adj[0]))
    outside.sort()

    def length(block):
        return sum(w for i, j, w in inside if (i in block) != (j in block))

    def adjlength(a, b):
        return sum(
            w for i, j, w in inside if (i in a and j in b) or (j in a and i in b)
        )

    stats = Counter()
    # On all meshes each face has area 1/3 on the side-two square.
    for label in all_labels(frozenset(range(n))):
        stats["labelings"] += 1
        frags = [list(parts(a, g)) for a in label]
        keep_options = [[q for q in p if len(q) == max(map(len, p))] for p in frags]
        if any(len(p) > 1 for p in frags):
            stats["disconnected"] += 1
        S = sum(map(length, label))
        assert abs(S - sum(length(f) for p in frags for f in p)) < 1e-8
        # Resolve every tie in a largest piece and every tie in longest contact.
        for keep in product(*keep_options):
            m = [len(q) / 3 for q in keep]
            dropped = frozenset(range(n)) - frozenset.union(*keep)
            groups = list(parts(dropped, g))
            possible = []
            for group in groups:
                lengths = [adjlength(group, r) for r in keep]
                assert max(lengths) > 0
                possible.append(
                    [i for i, w in enumerate(lengths) if w >= max(lengths) - 1e-10]
                )
            for recipients in product(*possible):
                stats["merge_choices"] += 1
                G = list(keep)
                for dest, group in zip(recipients, groups):
                    G[dest] = G[dest] | group
                assert all(len(list(parts(q, g))) == 1 for q in G)
                costs = [length(q) for q in G]
                assert S + 1e-9 >= sum(costs) + sqrt(pi) / 2 * sum(
                    sqrt(1 - i) for i in m
                )
                if min(m) < 0.49:
                    assert S > 8.04
                    continue
                # The remaining tests are conditional on the retained area threshold.
                stats["retained"] += 1
                ag = [set() for _ in range(4)]
                region = {i: k for k, block in enumerate(G) for i in block}
                for i, j, w in inside:
                    a, b = region[i], region[j]
                    if a != b:
                        ag[a].add(b)
                        ag[b].add(a)
                cut = False
                for i in range(4):
                    other = set(range(4)) - {i}
                    if len(list(parts(other, ag))) > 1:
                        cut = True
                        j = next(v for v in other if ag[v] == {i})
                        rs = frozenset.union(*(G[v] for v in other - {j}))
                        assert abs(costs[i] - costs[j] - length(rs)) < 1e-8
                        assert S > 8.31
                if cut:
                    stats["cut"] += 1
                    continue
                bdry = [region[i] for side, h, i in outside]
                runs = Counter(v for j, v in enumerate(bdry) if bdry[j - 1] != v)
                assert all(c == 1 for c in runs.values())
                walls = [
                    {wall for wall, h, i in outside if region[i] == v} for v in range(4)
                ]
                labels = [region[i] for i in corner_cells]
                span = [i for i, w in enumerate(walls) if w >= {0, 2} or w >= {1, 3}]
                if span:
                    for i in span:
                        assert labels.count(i) >= 2 and costs[i] + 1e-9 >= 2
                        assert any(
                            i != j and j not in labels and len(walls[j]) <= 1
                            for j in range(4)
                        )
                    assert S > 7.93
                    stats["spanning"] += 1
                    continue
                stats["four_corner"] += 1
                assert len(set(labels)) == 4
                a, b, c, d = labels
                assert c not in ag[a] or d not in ag[b]
                for idx, v in enumerate(labels):
                    assert walls[v] == {idx, (idx - 1) % 4}
                assert (
                    S / 2
                    >= 2 * sqrt(2)
                    + 2 * sqrt(1 + pi / 3 - sqrt(3))
                    + 0.2 * sum(sqrt(1 - i) for i in m)
                    - 1e-9
                )
    print(kind, stats, flush=True)
    return stats


if __name__ == "__main__":
    total = Counter()
    for t in [None, *product([0, 1], repeat=2)]:
        total += test(t)
    assert total["labelings"] == 77000
    assert total["merge_choices"] == 1584310
    assert total["retained"] == total["cut"] + total["spanning"] + total["four_corner"]
    print("Sum over meshes", total, flush=True)
