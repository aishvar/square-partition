"""Simple triangulations of a disk with a prescribed boundary order."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, chain

from four_common import check


def edge(i,j):
    return min(i,j),max(i,j)


def cycle(w):
    return {edge(i,j) for i,j in zip(w,w[1:]+w[:1])}


def change(e,p):
    return tuple(sorted(edge(p[i],p[j]) for i,j in e))


@cache
def disks(k,n):
    """List the triangular faces. Interior vertices are inserted in label order."""
    check(3<=k<=n,"disk size")
    if k==n:
        @cache
        def polygon(i,j):
            if j==i+1:
                return [()]
            return [a+b+((i,h,j),) for h in range(i+1,j)
                    for a in polygon(i,h) for b in polygon(h,j)]
        return tuple(sorted(set(tuple(sorted(g)) for g in polygon(0,k-1))))
    answer = set()
    for faces in disks(k,n-1):
        for mask in range(1,1<<len(faces)):
            # Remove a polygonal subset of faces. Necessary tests suffice.
            border,used = set(),set()
            keep = []
            for j,f in enumerate(faces):
                if (mask>>j)&1:
                    border.symmetric_difference_update(cycle(f))
                    used.update(f)
                else:
                    keep.append(f)
            if len(border)!=mask.bit_count()+2 or len(used)!=len(border):
                continue
            if set(Counter(chain.from_iterable(border)).values())!={2}:
                continue
            more = tuple((i,j,n-1) for i,j in border)
            answer.add(tuple(sorted(tuple(keep)+more)))
    return tuple(sorted(answer))


@cache
def graphs(k,n):
    if k==2:
        check(2<=n<=4,"two boundary vertices")
        return (tuple(combinations(range(n),2)),)
    sets = {tuple(sorted(set().union(*(cycle(x) for x in f)))) for f in disks(k,n)}
    return tuple(sorted(sets))


def permutations_of_boundary(k,n):
    for s in (1,-1):
        for i in range(k):
            for tail in permutations(range(k,n)):
                yield tuple((i+s*j)%k for j in range(k))+tail


@cache
def orbits(k,n=8):
    answer,seen = [],set()
    perms = tuple(permutations_of_boundary(k,n))
    for e in graphs(k,n):
        if e in seen:
            continue
        group = set()
        for p in perms:
            h = change(e,p)
            seen.add(h)
            if h==e:
                group.add(p[:k])
        answer.append((e,sorted(group)))
    return answer


@cache
def compositions(m,k):
    return tuple(tuple(j-i for i,j in zip((0,)+x,x+(m,)))
                 for x in combinations_with_replacement(range(m+1),k-1))


def contacts(m,w,z):
    f = [set() for _ in range(m)]
    k = 0
    for v,j in zip(z,w,strict=True):
        for t in range(j+1):
            f[(k+t)%m].add(v)
        k += j
    check(k==m,"wall turn")
    return tuple(tuple(sorted(h)) for h in f)


def single(m,k,n=8):
    for idx,(e,group) in enumerate(orbits(k,n)):
        for w in compositions(m,k):
            if any(tuple(w[i] for i in p)<w for p in group):
                continue
            yield idx,e,w,contacts(m,w,range(k))


def relabel(k,idx,w,n=8):
    """Permute the labels, preserving the cyclic wall order up to reflection."""
    e = orbits(k,n)[idx][0]
    for p in permutations_of_boundary(k,n):
        yield change(e,p),tuple(w[p.index(j)] for j in range(k))

