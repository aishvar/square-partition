#!/usr/bin/env python3
"""Graph, rate and path checks for six equal regions in a regular hexagon."""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json

from pentagon import M, root, high, arctan
from graphs import bitset, check, root_area, N
from six import (V, edge, pairs_of, canonical, permute, orbit_id, subwalls,
                 subsets, possibilities)

T = 7_358_460
BASE = 115
WHEEL_RATE = 350
WALLS = [[0,4],[0,1],[1,2],[2,3],[3,4],[4]]
EDGES = [tuple(sorted((i,(i-1)%5))) for i in range(5)]+[(i,5) for i in range(5)]
CAP = 95


def load(suffix):
    return json.loads(Path(__file__).with_name("hexagon-six-"+suffix+".json").read_text())


def constants():
    l,h = arctan(5)
    g,G = arctan(239)
    pi = Q("3.14159")
    check(16*l-4*G > pi,"Machin")
    r,R = root(root(3)),high(high(3))
    s,S = 2/R,2/r
    check(r>Q("1.31607") and R<Q("1.31608"),"inradius")
    check((3*S+Q(T,N))/root(pi)-6<Q(".724"),"fragmentation")
    check(2*root(Q(".37"))+root(Q(".26"))-1>Q(".724"),"component cap")
    check(1-high(Q(".37"))>Q(".39"),"branch domain")
    check(1-2*Q(".39")+root(1-2*Q(".61")**2)>Q(".724"),"single deficit")
    q = Q(".39")-(1-1/high(2))
    check(root(2)-1+root(2*q-q*q)-q>Q(".724"),"paired deficits")
    check(root(4*pi/3)>Q("2.046") and root(2)>Q("1.414"),"relative profile")
    check(root(2*pi)>Q("1.22")*Q("2.046") and
          2*root(pi)>Q("1.73")*Q("2.046"),"relative multipliers")
    def pair(lo,hi):
        return (lo*M//1,hi*M//1+1)
    a,b,z = pair(s,S),pair(s/2,S/2),(0,0)
    c = pair(r,R)
    def neg(u):
        return -u[1],-u[0]
    return [(a,z),(b,c),(neg(b),c),(neg(a),z),(neg(b),neg(c)),(b,neg(c))]


def test_body(walls,edges,bodies,normals,marked=()):
    check(len(walls)==6 and all(walls) and len(bodies)==6,"record size")
    check(all(type(i) is int and i in V for row in list(walls)+list(edges) for i in row),
          "invalid label")
    b = [root_area(q) for q in bodies]
    mask = 0
    for i,j in edges:
        check(i!=j,"loop")
        mask |= edge(i,j)
        limit = N//2 if (i,j) in marked else N
        for x,y in bodies[i]:
            for u,v in bodies[j]:
                check((x-u)**2+(y-v)**2<=limit**2,"excess distance")
    cost = 0
    for wall,((a,A),(c,C)) in zip(walls,normals):
        cost += max(max(a*x,A*x)+max(c*y,C*y) for i in wall for x,y in bodies[i])
    return mask,2*sum(b)+(-cost)//M,max(b)+1


def cover(normals):
    witnesses = load("bodies")
    result = defaultdict(dict)
    worst = 100*N
    for rec in witnesses:
        f,e,q = [rec[k] for k in ("walls","pairs","bodies")]
        mask,B,b = test_body(f,e,q,normals)
        worst = min(B,worst)
        check(B>T,"insufficient bound")
        # B + D*[(rate/1000)*2.046*2.414 - 2*b_max] > T at D=.39.
        num = 1000*(78*b-100*(B-T))
        den = 39*2046*2414
        rate = max(BASE,num//den+1)
        check(rate<=WHEEL_RATE,"excessive rate")
        for walls in subwalls(tuple(map(bitset,f))):
            key,maps = canonical(walls)
            table = result[key]
            for p in maps:
                a = permute(mask,p)
                if rate<table.get(a,1000):
                    table[a]=rate
    print(len(witnesses),"body witnesses, minimum unpenalized bound",worst,"in millionths.",
          flush=True)
    return result


def census(data):
    wheel = orbit_id(tuple(map(bitset,WALLS)),sum(edge(*ij) for ij in EDGES))
    high = {}
    needed = defaultdict(dict)
    total = 0
    for walls,edges in possibilities(6):
        total+=len(walls)*len(edges)
        for f in walls:
            key,maps = canonical(f)
            target = needed[key]
            for e in edges:
                target[permute(e,maps[0])]=(f,e)
    counts = Counter()
    for key,cases in needed.items():
        pending = set(cases)
        for rate,mask in sorted((r,m) for m,r in data[key].items()):
            if not pending:
                break
            if len(pending)>1<<len(pairs_of(mask)):
                hit={a for a in subsets(mask) if a in pending}
            else:
                hit={a for a in pending if a&mask==a}
            counts[rate]+=len(hit)
            if rate>BASE:
                for a in hit:
                    f,e = cases[a]
                    ident = orbit_id(f,e)
                    check(ident not in high or high[ident][2]==rate,"asymmetric rate")
                    high[ident]=(f,e,rate)
            pending-=hit
        for a in pending:
            f,e=cases[a]
            ident=orbit_id(f,e)
            check(ident==wheel,f"uncovered pattern {f} {pairs_of(e)}")
            counts[WHEEL_RATE]+=1
            high[ident]=(f,e,WHEEL_RATE)
    check(wheel in high and high[wheel][2]==WHEEL_RATE,"missing wheel")
    print("Raw graph and wall choices",total,"canonical wall tests",sum(counts.values()),
          "classes above base rate",len(high),flush=True)
    print("Higher rates",dict(Counter(r for f,e,r in high.values() if r>166)),flush=True)
    return high


def alternatives(f,e,j):
    ns = [i for i in V if i!=j and edge(i,j)&e]
    sides = bitset(i for i in range(len(f)) if f[i]>>j&1)
    for k in range(3,len(ns)+2):
        for others in combinations(ns,k-1):
            group = (j,)+others
            stars = [sum(edge(h,i) for i in group if i!=h) for h in group]
            for removed in subsets(stars[0]):
                fixed = e^removed
                for touched in subsets(sides):
                    for exclusive in subsets(touched):
                        base = tuple(x^(1<<j) if exclusive>>z&1 else x
                                     for z,x in enumerate(f))
                        yield min(2,touched.bit_count()),[
                            (tuple(x|(1<<h) if touched>>z&1 else x
                                   for z,x in enumerate(base)),fixed|star)
                            for h,star in zip(group,stars)]


def conditional(high):
    @cache
    def rate(f,e):
        return high.get(orbit_id(f,e),(None,None,BASE))[2]
    count,worst = Counter(),Counter()
    for f,e,v in high.values():
        if 6*v<=1000:
            continue
        for j in V:
            for s,rows in alternatives(f,e,j):
                k=len(rows)
                z=sum(rate(*row) for row in rows)
                worst[k,s]=max(worst[k,s],z)
                count[k,s]+=1
                check(z<=(1730,1220,1000)[s],f"conditional sum {z}, {s}, {rows}")
    print("Conditional samples",sum(count.values()),"maxima",dict(sorted(worst.items())))


def wheel(normals):
    first,*paths=load("paths")
    check(len(paths)==10,"wrong path count")
    _,B,b=test_body(WALLS,EDGES,first,normals)
    check(B>=7263800 and b<548000,"wheel preliminary bound")
    k=Q(WHEEL_RATE,1000)*Q("2.046")
    for d,y in ((Q(".013"),root(2*Q(".013")-Q(".013")**2)),
                (Q(".29289"),Q("2.414")*Q(".29289")),
                (Q(".39"),Q("2.414")*Q(".39"))):
        check(Q("7.2638")-2*Q(".548")*d+k*y>Q(T,N),"large error")
    check(k*root(Q("1.987"))>2*Q(".83")*high(Q(".013")),"area credit")
    check(k*Q("1.31607")>Q("2.85")*high(Q(".026")),"final price budget")
    for i,cells in enumerate(paths):
        marks = [EDGES[i]]
        _,B,b=test_body(WALLS,EDGES,cells,normals,marks)
        check(b<830000 and B+Q(1,2)*Q("1.31607")*CAP*10000>T,"path bound")
    print("All ten path caps passed.")


if __name__=="__main__":
    normals=constants()
    wheel(normals)
    conditional(census(cover(normals)))
    print("Six-region hexagon graph checks passed.")
