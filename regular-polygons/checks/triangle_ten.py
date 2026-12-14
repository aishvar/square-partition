#!/usr/bin/env python3
"""Ten equal regions in an equilateral triangle.

Regenerate the wall words and all contact graphs. Each supplied row contains
only the vertices of ten convex sets. Recompute their support, area and the
entire set of compatible edges. No optimization library or binary floats.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

from four_common import PI, Q, I, R, check, larger, smaller, val
from five_interior import root
from graphs import N, root_area
from six_reduction import supports, side
from eight_graphs import contacts, compositions, cycle, change, edge, graphs
from triangle_seven import normalize, dihedral, positions, blocks
from regular_wall import C as H_HALF, R as H_GRID

V = tuple(range(10))
EDGES = tuple(combinations(V,2))
BITS = {h:1<<j for j,h in enumerate(EDGES)}
B,W,C = root(2*PI/3),root(2*PI),2*root(PI)
RAD = root(val(10)/(3*root(3)))
T,U = val("12.48538"),Q(".048")
LOSS,INC = val(".023"),val(".85")
WORD = (0,0,1)*3


def base(k):
    return 3*B+(k-3)*W+(10-k)*C


def scalars():
    check(smaller(9*RAD,T) and H_HALF**4<12*H_GRID**4,"upper cutoff")
    gain = 2*T+val(".8915")*6*root(3)*RAD-20*val(Q(H_HALF,H_GRID))-val(".36")
    check(smaller(gain,5*U) and 5*U<Q(35,78) and U<Q(".22"),"fragmentation")
    check(larger(C,W) and larger(W,B),"profile order")
    check(smaller(C*(1-root(1-U))-B*root(U)/5,LOSS),"maximum area loss")
    check(larger(B*(root(1-U)+root(2-U)),W+INC),"two runs")
    check(larger(3*B*root(1-U),W+2*INC) and larger(B*root(1-U),INC),
          "three or more runs")
    check(larger(base(7)-LOSS,2*T),"at least eight wall labels")
    for k in (8,9,10):
        check(larger(base(k)+INC*(k-6)-LOSS,2*T),"maximum word length")
    # Corner quadrilaterals, side midpoints and central hexagon fit.
    d,rho = root(Q(3,40)),root(Q(1,60))
    check(larger((1-2*d)/root(3),rho) and larger(val(1)/(2*root(3)),rho),"links")
    check(larger(d,0) and smaller(d,Q(1,2)),"side contacts")


def triangular_graph():
    # In the unit basis making 60 degrees, shift the centroid to the origin.
    sites = ((1,0),(2,0),(3,0),(2,1),(1,2),(0,3),(0,2),(0,1),(0,0),(1,1))
    q = [(x-1,y-1) for x,y in sites]
    def sq(a,b):
        return a*a+a*b+b*b
    near = {edge(i,j) for i,j in EDGES
            if sq(q[i][0]-q[j][0],q[i][1]-q[j][1])==1}
    corners = {i for i,c in enumerate(WORD) if c}
    expected = (cycle(V[:9])|{edge((i-1)%9,(i+1)%9) for i in corners}
                |{(i,9) for i in range(9) if i not in corners})
    check(near==expected and len(near)==18,"unit contacts")
    f = tuple(tuple(i for i,(x,y) in enumerate(q) if (-y,x+y,-x)[j]==1)
              for j in range(3))
    check(f==contacts(3,WORD,range(9)),"three supports")
    return tuple(sorted(near))


def words(w=(0,)):
    k,n = max(w)+1,len(w)
    if k>=8 and k<n<=2*k-7 and w[-1]!=0:
        if all(normalize(w[j] for j in p)>=w for p in dihedral(n)):
            yield w
    if n==13 or n-k>=4:
        return
    for i in range(min(k+1,10)):
        if i==w[-1]:
            continue
        # Earlier j,i,j would alternate with the appended i.
        if i<k and any(j in w[w.index(i)+1:] for j in w[:w.index(i)]):
            continue
        yield from words(w+(i,))


def components(parts):
    """After removing i, find the other groups in the union of complete blocks."""
    adj = [set() for _ in V]
    for w,t in parts:
        for i in w+t:
            adj[i].update(w+t)
    check(all(i in adj[i] for i in V),"missing vertex")
    for i in V:
        todo = set(V)-{i}
        groups = []
        while todo:
            u = {min(todo)}
            while (v:=set.union(*(adj[j] for j in u))-{i})!=u:
                u = v
            todo -= u
            groups.append(tuple(sorted(u)))
        yield from (groups if len(groups)>1 else [(i,)])


@cache
def charge(h,rate,sign):
    z = h+sign*U
    return ((B,W,C)[rate]*root(z if rate else min(z,10-z))).lo


@cache
def cut(terms):
    worst = sum(charge(len(g),r,0) for g,r in terms)
    gain = (B*root(U)/5).lo
    for i,j in permutations(V,2):
        value = gain
        for g,r in terms:
            value += charge(len(g),r,(i in g)-(j in g))
        worst = min(worst,value)
    return worst-(2*T).hi


def rate(g,f):
    return 2-min(2,sum(any(i in row for i in g) for row in f))


def products(parts):
    for row in product(*(graphs(len(w),len(w+t)) for w,t in parts)):
        yield tuple(sorted(h for e,(w,t) in zip(row,parts) for h in change(e,w+t)))


def mask(e):
    check(len(e)==len(set(e)),"duplicate edge")
    return sum(BITS[g] for g in e)


def cover(cases,rows,f):
    """Eliminate every compatible graph at once, using integer cross distances."""
    todo = list(cases)
    check(todo and rows,"empty list")
    least = None
    for q in rows:
        check(len(q)==10,"body count")
        b = [root_area(p) for p in q]
        h = supports(3,q)
        cost = sum(max(row[i] for i in g) for row,g in zip(h,f,strict=True))
        wall = I(cost,cost)*side(3)*RAD
        loss = (max(b)+1)*(1-root(1-U))-min(b)*(root(1+U)-1)
        low = min((2*val(sum(b))/N).lo,
                  (2*(sum(b)-loss)/N+B*root(U)/10).lo)
        gap = low-wall.hi-T.hi
        check(gap>0,"support margin")
        least = gap if least is None else min(least,gap)
        bad = 0
        for i,j in EDGES:
            if any((x-u)**2+(y-v)**2>N*N for x,y in q[i] for u,v in q[j]):
                bad |= BITS[i,j]
        todo = [e for e in todo if e&bad]
    check(not todo,"uncovered graph")
    return least


def ordinary(data):
    star = triangular_graph()
    stats = Counter()
    for k in (8,9,10):
        gs = graphs(k,10)
        check(len(gs)=={8:20592,9:5005,10:1430}[k],"disk list")
        codes = [mask(e) for e in gs]
        least = R*10
        for w in compositions(3,k):
            if any(tuple(w[j] for j in p)<w for p in dihedral(k)):
                continue
            if larger(base(k)+(3-sum(x>0 for x in w))*(W-B)-LOSS,2*T):
                continue
            f = contacts(3,w,range(k))
            rows = data.pop("".join(map(str,w)))
            if w==WORD:
                check(star in gs,"lattice missing")
                use = [x for x in codes if x!=mask(star)]
                stats["exception"] += 1
            else:
                use = codes
            least = min(least,cover(use,rows,f))
            stats[k] += 1
            stats["tests"] += len(use)
            stats["bodies"] += len(rows)
        check(100000*least>44*R,"ordinary margin")
        print("Single runs",k,"placements",stats[k],"minimum excess in billionths",
              10**9*least//R,flush=True)
    check(not data and [stats[k] for k in (8,9,10,"exception")]==[5,11,14,1],
          "single coverage")
    check(stats["tests"]==178034 and stats["bodies"]==2656,"single totals")
    print("Single totals",dict(stats),flush=True)


def repeated(data):
    pending = {}
    for w,h,z,rows in data:
        p = tuple((tuple(a),tuple(b)) for a,b in h)
        pending[tuple(w),p,tuple(z)] = rows
    check(len(pending)==len(data),"duplicate split")
    least,lowest = R*10,R*10
    stats = Counter()
    for w in words():
        stats["words"] += 1
        options = list(positions(w))
        for p in blocks(w,tuple(range(max(w)+1,10))):
            stats["splits"] += 1
            groups = tuple(components(p))
            cases = None
            for z,f in options:
                stats["placements"] += 1
                gap = cut(tuple((g,rate(g,f)) for g in groups))
                if gap>R//2000:
                    lowest = min(lowest,gap)
                    continue
                stats["remaining"] += 1
                if cases is None:
                    cases = [mask(e) for e in products(p)]
                rows = pending.pop((w,p,z))
                least = min(least,cover(cases,rows,f))
                stats["tests"] += len(cases)
                stats["bodies"] += len(rows)
    check(not pending and [stats[k] for k in ("words","splits","placements","remaining")]
          ==[245,308,97178,398],"repeated coverage")
    check(stats["tests"]==180942 and stats["bodies"]==2722,"repeated totals")
    check(100000*least>17*R,"repeated margin")
    print("Repeated totals",dict(stats),"minimum cut and support excesses in billionths",
          10**9*lowest//R,10**9*least//R,flush=True)


def main():
    scalars()
    one,many = json.loads(Path(__file__).with_name("triangle-ten.json").read_text())
    ordinary(one)
    repeated(many)


if __name__=="__main__":
    main()

