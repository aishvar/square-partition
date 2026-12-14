#!/usr/bin/env python3
"""Seven equal pieces in an equilateral triangle. Graphs, rates and path lengths.

The witness file supplies only proposed convex bodies and their locations.
All cases, graph lists and inequalities are regenerated here. The spatial
comparison has a separate checker, triangle_seven_local.py.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
import json

from four_common import Q, R, val, check, digits, larger, smaller
from five_interior import root
from graphs import N, root_area
from seven_graphs import graph, cycle, maximal, orbits, symmetries, change, edge
from six_reduction import supports
from small_seven import constants, contacts, compositions, costs, W, C, loss, wall
from triangle_seven_local import CAPS, LINKS, SIDES

V = tuple(range(7))
U,r,B,T = constants(3)
BASE = 100                           # units of 1/700
SPECIAL = {"6-1":(0,1)*3, "6-3":(0,1)*3, "7-1":(0,1,0,1,0,1,0),
           "7-2":(0,1,0,0,1,0,1)}
WIN = "7-2"
SMALL = Q(".03")
PAID = Q(".489")
MARKS = tuple(edge(i,(i-1)%7) for i in V)+tuple(edge(i,j) for _,_,i,j in LINKS)


def scalars():
    check(U==Q(".35") and T.lo==T.hi==Q("8.243")*R,"normalization")
    check(larger(B*(1+root(1-U)),C*root(U)),"discarded costs")
    check(larger(4*C+3*B,2*T) and larger(3*C+3*B+W,2*T),"missing wall labels")
    check(larger(3*C+3*B+B*(root(1-U)+root(2-U))-C*loss(U),2*T),"four with repeats")
    check(larger(PAID*B*r,val("4.4")*root(SMALL)),"area payment")
    check(larger(PAID*B*(1+root(1-SMALL)),val("1.64")*root(SMALL)),"marked credit")
    check(B.lo>0 and smaller(B,W) and smaller(W,C),"profile order")
    check(set(MARKS)==set(graph(WIN)) and len(MARKS)==len(set(MARKS))==11,"tree")
    g = SPECIAL[WIN]
    check(tuple(sum(g[:i]) for i in V)==SIDES and sum(g)==3,"arm order")


def subsets(v):
    v = tuple(sorted(v))
    for i in range(len(v)+1):
        yield from combinations(v,i)


def exceptional():
    """Generate representatives before permuting vertices and wall sets."""
    for key,w in SPECIAL.items():
        f = contacts(3,w,range(len(w)))
        rim = cycle(len(w))
        for extra in subsets(set(graph(key))-rim):
            yield f,rim|set(extra),343 if key==WIN else 196


def masks(f,e):
    # Unordered triple of seven-bit wall masks followed by the edge mask.
    a,b,c = sorted(sum(1<<i for i in t) for t in f)
    return (a<<63)|(b<<56)|(c<<49)|sum(1<<(7*i+j) for i,j in e)


def rates():
    high = {}
    for f,e,v in exceptional():
        for p in permutations(V):
            key = masks([[p[i] for i in t] for t in f],change(e,p))
            high[key] = max(v,high.get(key,BASE))
    return high


def conditional():
    # A sum of one or two rates is always <= 1. When all rates are at
    # baseline even seven terms suffice. Start with any higher outcome.
    table = rates()
    maxima = [0,0,0]
    count = 0
    for f,e,_ in exceptional():
        for i in V:
            neighbors = {a+b-i for a,b in e if i in (a,b)}
            sides = {j for j,t in enumerate(f) if i in t}
            for others in subsets(neighbors):
                if len(others)<2:
                    continue
                A = (i,)+others
                for removed in subsets(others):
                    fixed = e-{edge(i,j) for j in removed}
                    for touched in subsets(sides):
                        for absent in subsets(touched):
                            walls = [set(t)-({i} if j in absent else set()) for j,t in enumerate(f)]
                            total = 0
                            for a in A:
                                new = fixed|{edge(a,j) for j in A if j!=a}
                                ff = [t|({a} if j in touched else set()) for j,t in enumerate(walls)]
                                total += table.get(masks(ff,new),BASE)
                            j = min(len(touched),2)
                            maxima[j] = max(maxima[j],total)
                            count += 1
    check(count==83536 and maxima==[1372,886,639],"printed rate totals")
    for z,m in zip(maxima,(6,3,1)):
        check(z**2<=m*700**2,"rate sum")
    print("Rates in units of 1/700,",len(table),"high outcomes,",count,"trials, maxima",maxima,flush=True)


def support(polys,f,e,mark=None,lam=100):
    check(len(polys)==7 and (not mark or mark in e),"bodies or mark")
    check(type(lam) is int and 0<=lam<=100 and N%100==0,"distance")
    b = [root_area(p) for p in polys]
    for i,j in e:
        d2 = (lam*N//100 if (i,j)==mark else N)**2
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=d2,"cross distance")
    S = 2*val(sum(b))/N-wall(3,f,supports(3,polys))
    return S,val(max(b)+1)/N


def margin(q,f,e,beta=Q(1,7),lo=0):
    S,b = support(q,f,e)
    return min((S-2*b*loss(z)+beta*B*root(z)-T for z in (lo,U)),key=lambda x:x.lo)


def single(rows,body):
    supplied = {(k,tuple(w)):i for k,w,i in rows}
    check(len(supplied)==len(rows),"duplicate placement")
    stats = Counter()
    least = {}
    for k in (5,6,7):
        check(len(orbits(k))=={5:14,6:11,7:4}[k],"graph classes")
        for i,e in enumerate(orbits(k)):
            key = f"{k}-{i}"
            for w in compositions(3,k):
                if any(tuple(w[j] for j in perm)<w for perm in symmetries(key)):
                    continue
                f = contacts(3,w,range(k))
                stats["all"] += 1
                if larger(sum(costs(3,f)),2*T):
                    stats["rates"] += 1
                    continue
                q = body(supplied.pop((key,w)))
                if w!=SPECIAL.get(key):
                    tag = "ordinary"
                    v = margin(q,f,e)
                elif key!=WIN:
                    tag = "raised"
                    v = margin(q,f,e,Q(".28"))
                else:
                    tag = "tree"
                    v = margin(q,f,e,PAID,SMALL)
                target = {"ordinary":".0035","raised":".0064","tree":".0024"}[tag]
                check(larger(v,target),f"single runs {key} {w} {digits(v)}")
                least[tag] = min(least.get(tag,v),v,key=lambda x:x.lo)
                stats[tag] += 1
    check(not supplied and stats["tree"]==1 and stats["raised"]==3,"single-run coverage")
    print("Single runs",dict(stats),{k:digits(v,10) for k,v in least.items()},flush=True)


def normalize(w):
    ids = {}
    return tuple(ids.setdefault(i,len(ids)) for i in w)


@cache
def dihedral(n):
    return tuple(tuple((i+j*d)%n for j in range(n)) for i in range(n) for d in (1,-1))


def words(w=(0,)):
    """Canonical cyclic words with no alternating pair of distinct labels."""
    k,n = max(w)+1,len(w)
    if k>=5 and n>k and w[-1]!=0:
        if all(normalize(w[j] for j in p)>=w for p in dihedral(n)):
            yield w
    if n==12:
        return
    for i in range(min(k+1,7)):
        if i==w[-1]:
            continue
        # Appending i would create j,i,j,i for some earlier j.
        if i<k and any(j in w[w.index(i)+1:] for j in w[:w.index(i)]):
            continue
        yield from words(w+(i,))


def positions(w):
    G = [p for p in dihedral(len(w)) if normalize(w[j] for j in p)==w]
    for z in compositions(3,len(w)):
        if all(tuple(z[j] for j in p)>=z for p in G):
            yield z,contacts(3,z,w)


@cache
def blocks(w,inside):
    for j,i in enumerate(w):
        if w.count(i)==1:
            continue
        h = w.index(i,j+1)
        a,b = w[j:h],w[h:]+w[:j]
        check(min(len(a),len(b))>=2 and set(a)&set(b)=={i},"word split")
        out = set()
        for flags in product((0,1),repeat=len(inside)):
            A,D = [tuple(v for v,y in zip(inside,flags) if y==s) for s in (0,1)]
            for x,y in product(blocks(a,A),blocks(b,D)):
                out.add(tuple(sorted(x+y)))
        return sorted(out)
    return [((w,inside),)]


def components(parts):
    """Other labels after removal of i from the union of complete blocks."""
    g = [set() for _ in V]
    for w,t in parts:
        for i in w+t:
            g[i].update(w+t)
    check(all(i in g[i] for i in V),"missing vertex")
    answer = []
    for i in V:
        todo = set(V)-{i}
        groups = []
        while todo:
            u = {min(todo)}
            while (v:=set.union(*(g[j] for j in u))-{i})!=u:
                u = v
            todo -= u
            groups.append(tuple(sorted(u)))
        answer.append(tuple(groups) if len(groups)>1 else ((i,),))
    return tuple(answer)


@cache
def cut_term(size,rate,sign):
    z = size+sign*U
    return ((B,W,C)[rate]*root(min(z,7-z))).lo


@cache
def cut_bound(terms):
    # Two extreme labels transfer U; at zero all areas are one.
    worst = sum(cut_term(len(g),v,0) for g,v in terms)
    for i,j in permutations(V,2):
        z = (2*B*root(U)/7).lo
        for g,v in terms:
            z += cut_term(len(g),v,(i in g)-(j in g))
        worst = min(worst,z)
    return worst-(2*T).hi


def cut(groups,f):
    rates = [2-min(2,sum(i in t for t in f)) for i in V]
    terms = tuple((g,rates[g[0]] if len(g)==1 else 0) for S in groups for g in S)
    return cut_bound(terms)


def graphs(parts):
    for row in product(*(maximal(len(w),len(w+t)) for w,t in parts)):
        yield tuple(sorted(z for e,(w,t) in zip(row,parts) for z in change(e,w+t)))


def repeated(rows,body):
    supplied = {}
    for w,z,h,ids in rows:
        parts = tuple((tuple(a),tuple(b)) for a,b in h)
        supplied[tuple(w),tuple(z),parts] = ids
    check(len(supplied)==len(rows),"duplicate split placement")
    stats = Counter()
    least = val(1)
    smallest_cut = R
    for w in words():
        stats["words"] += 1
        placements = list(positions(w))
        for parts in blocks(w,tuple(range(max(w)+1,7))):
            groups = components(parts)
            for z,f in placements:
                stats["all"] += 1
                c = cut(groups,f)
                if c>R//10000:
                    smallest_cut = min(c,smallest_cut)
                    continue
                stats["survivors"] += 1
                ids = supplied.pop((w,z,parts))
                check(ids,"empty graph product")
                for j,e in zip(ids,graphs(parts),strict=True):
                    v = margin(body(j),f,e)
                    check(larger(v,".0058"),f"split placement {w} {z} {digits(v)}")
                    least = min(least,v,key=lambda x:x.lo)
                    stats["tests"] += 1
    check(not supplied,"extra split records")
    print("Repeated runs",dict(stats),"cuts above",10**9*smallest_cut//R,
          "billionths, support",digits(least,10),flush=True)


def marked(rows,body):
    e = graph(WIN)
    f = contacts(3,SPECIAL[WIN],V)
    least = val(1)
    for (mark,lam,i),pair,cap in zip(rows,MARKS,CAPS,strict=True):
        check(tuple(mark)==pair and lam<100,"marked pair index")
        S,b = support(body(i),f,e,pair,lam)
        check(smaller(b,".82"),"marked size")
        v = S+r*Q((100-lam)*cap,10000)-T
        check(larger(v,".0008"),f"path bound {pair} {digits(v)}")
        least = min(least,v,key=lambda x:x.lo)
    print("Path limits",len(rows),"minimum margin",digits(least,10),flush=True)


def main():
    scalars()
    one,many,marks,bodies = json.loads(Path(__file__).with_name("triangle-seven.json").read_text())
    seen = set()
    def body(i):
        check(type(i) is int and 0<=i<len(bodies),"body address")
        seen.add(i)
        return bodies[i]
    single(one,body)
    repeated(many,body)
    marked(marks,body)
    check(len(seen)==len(bodies),"unused body list")
    conditional()


if __name__=="__main__":
    main()
