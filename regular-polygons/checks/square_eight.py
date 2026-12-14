#!/usr/bin/env python3
"""Verify the eight-piece square reduction, including all support witnesses."""
from collections import Counter
from functools import cache
from itertools import product, permutations
from pathlib import Path
import json

from four_common import Q, PI, R, val, check, smaller, larger, digits
from five_interior import root
from graphs import DIRECTIONS, root_area, N
from regular_wall import C as H_HALF, R as H_GRID
from eight_graphs import edge, cycle, change, graphs, orbits, compositions, contacts, single, relabel

V = tuple(range(8))
B,W,C = root(PI),root(2*PI),2*root(PI)
U,T = Q(".144"),val("10.1763")
RADIUS = root(2)
J = B*root(U/50)
D = 1-root(1-U)
G = root(1+U)-1
SPECIAL = {(7,24):(0,1,0,1,1,0,1),(7,26):(0,1,0,1,0,1,1),(8,11):(0,1)*4}
CAPS = {24:(78,78,80,80,56,80,80,40,40,63,76,80,80,76),
        26:(87,78,76,75,74,78,62,40,62,65,34,78,60,69),
        8:(80,86,67)}


def scalars():
    # H=2*12^(1/4). Work at area eight.
    check(H_HALF**4<12*H_GRID**4,"hexagon constant")
    check(smaller(val(".896")*8*RADIUS+2*T-16*val(Q(H_HALF,H_GRID))+val(".16"),
                  Q("6.0775")*U),"component budget")
    check(larger(B*(1+root(1-U)),C*root(U)),"component and wall charges")
    check(larger(4*C+4*B,2*T),"four wall labels")
    check(smaller(PI*(2+U),8) and larger(PI*(3-U),8),"cut profile")
    a,b,c = B*root(1-U),B*root(2-U),2*RADIUS
    estimates = {
        "three runs":2*a+c+4*B+3*W-W*D,
        "two repeats":a+b+b+c+4*B+2*W-W*D,
        "two end labels":a+B+b+W+4*B+2*W-W*D,
        "up to six on the wall":a+b+4*B+2*C+W-C*D,
    }
    # Concavity also requires the endpoint M=0.
    zero = (2*B+c+4*B+3*W,B+2*W+c+4*B+2*W,2*B+2*W+4*B+2*W,
            B+W+4*B+2*C+W)
    for (name,v),z in zip(estimates.items(),zero):
        check(larger(v+2*J,2*T+val(".08"))
              and larger(z,2*T+val(".08")),name)
    check(larger(B/3,W/6) and larger(B/4,W/7),"two-side groups")
    check(larger(RADIUS*W/6,Q("1.45")*root(U)+val(".02")),"tree prices")
    for x in (Q(".01"),U):
        check(larger(W*root(x)/7-val("1.08")*(1-root(1-x)),".03"),"small cycle errors")
    check(larger(RADIUS*W/7,val("4.10")*root(".01")+val(".02")),"cycle prices")
    check(larger(RADIUS*val("7.196"),T),"cycle objective")
    print("Fragmentation, relative perimeters, repeats and price budgets passed.")


def configuration(i):
    k = 8 if i==8 else 7
    w = SPECIAL[k,11 if i==8 else i]
    if i==8:
        goals = [(0,1),(1,2),(0,2)]
        e = sorted(cycle(V)|{(0,2),(0,6),(2,4),(4,6),(2,6)})
        check((tuple(e),w) in set(relabel(8,11,w)),"orientation of tree")
        check(max(sum(j in pair for pair in e) for j in V)<=5,"tree degrees")
        check(all(sum(j in pair for pair in e)==2 for j in (1,3,5,7)),"corner degrees")
    else:
        ears = (1,6) if i==24 else (1,)
        rim = tuple(j for j in range(k) if j not in ears)
        goals = [edge((j-1)%k,j) for j in range(k)]
        goals.extend(edge(j-1,(j+1)%k) for j in ears)
        goals.extend((j,7) for j in rim)
        e = sorted(goals)
        check(tuple(e)==orbits(7)[i][0],"cycle graph")
        check(max(sum(j in pair for pair in e) for j in V)<=6,"cycle degrees")
        check(all(sum(j in pair for pair in e)<=3 for j in range(7) if w[j]),"corner degrees")
    return e,contacts(4,w,range(k)),goals


def subgraphs():
    # Under a fixed corner word, record the subgraphs which have no
    # completion except one of the three designated graphs.
    for (k,i),w in SPECIAL.items():
        e = set(orbits(k)[i][0])
        rim = cycle(tuple(range(k)))
        high = {h for (u,j),v in SPECIAL.items() if u==k
                for h,q in relabel(k,j,v) if q==w}
        other = set(graphs(k,8))-high
        left = []
        extra = sorted(e-rim)
        for mask in range(1<<len(extra)):
            miss = {pair for j,pair in enumerate(extra) if (mask>>j)&1}
            h = e-miss
            if any(h.issubset(g) for g in other):
                continue
            left.append(miss)
            if i==26 and miss:
                check(any(h.issubset(g) for g,v in relabel(7,24,SPECIAL[7,24]) if v==w),
                      "alternate completion")
        expect = {11:[set(),{(0,4)}],24:[set(),{(0,2)},{(0,5)}],26:[set(),{(3,7)}]}
        check(left==expect[i],"subgraph list")
        print(k,i,"possible deletions",left)


def rates(f):
    return tuple(2-min(2,sum(i in a for a in f)) for i in V)


@cache
def certificate(j,edges,mark,lam):
    check(type(j) is int and 0<=j<len(bodies),"body index")
    check(type(lam) is int and 0<=lam<=100 and (lam==100 or mark in edges),"mark")
    seen.add(j)
    polygons = bodies[j]
    check(len(polygons)==8,"eight bodies")
    b = [root_area(P) for P in polygons]
    for i,l in edges:
        d2 = (lam*N//100 if (i,l)==mark else N)**2
        for x,y in polygons[i]:
            for u,v in polygons[l]:
                check((x-u)**2+(y-v)**2<=d2,"cross distance")
    H = tuple(tuple(max(a*x+c*y for x,y in P) for P in polygons) for a,c in DIRECTIONS)
    return val(2*sum(b))/N,val(max(b)+1)/N,val(min(b))/N,H


def support(j,f,e,mark=None,lam=100):
    S,b,h,w = certificate(j,tuple(e),mark,lam)
    cost = sum(max(row[i] for i in t) for row,t in zip(w,f,strict=True))
    return S-2*RADIUS*cost/N,b,h


def margin(j,f,e):
    S,b,h = support(j,f,e)
    return min((S-T,S-T-2*b*D+2*h*G+J),key=lambda x:x.lo)


def ordinary(data):
    seq = iter(data)
    stats = Counter()
    least = R
    for k,(num,m) in enumerate(((3570,69),(1008,53),(330,28),(132,12)),5):
        check((len(graphs(k,8)),len(orbits(k)))==(num,m),"disk census")
        for idx,e,w,f in single(4,k):
            stats["total"] += 1
            if larger(sum((B,W,C)[i] for i in rates(f)),2*T):
                stats["perimeter"] += 1
                continue
            if SPECIAL.get((k,idx))==w:
                stats["exceptions"] += 1
                continue
            z = margin(next(seq),f,e)
            check(larger(z,".000231"),f"single witness {k} {idx} {w} {digits(z)}")
            least = min(least,z.lo)
            stats["support"] += 1
    check(next(seq,None) is None and stats["exceptions"]==3,"ordinary coverage")
    print("Single runs",dict(stats),"margin in billionths",10**9*least//R,flush=True)


@cache
def term(v,t,a):
    z = v+U*a
    if v>1:
        return (B*root(min(z,8-z))).lo if min(z,8-z)<3-U else (2*RADIUS).lo
    return ((B,W,C)[t]*root(z)).lo


@cache
def cut(i,t):
    groups = [tuple(range(1,i+1)),tuple(range(i+1,8))]+[(j,) for j in range(1,8)]
    use = [(s,t[s[0]] if len(s)==1 else 0) for s in groups]
    base = sum(term(len(g),v,0) for g,v in use)
    if base<(2*T).hi+R//10000:
        return base-(2*T).hi
    z = min(sum(term(len(g),v,(x in g)-(y in g)) for g,v in use)+(2*J).lo
            for x,y in permutations(V,2))
    return min(base,z)-(2*T).hi


def repeated(data):
    seq = iter(data)
    stats = Counter()
    least = cut_min = R
    for i in (1,2,3):
        for h,l in ((0,0),(1,0),(0,1)):
            if h>=i:
                continue
            k,j = i+1-h,8-i-l
            A,D0 = tuple(range(i+1)),(0,)+tuple(range(i+1,8))
            w = A[:k]+D0[:j]
            cases = []
            for u in compositions(4,len(w)):
                f = contacts(4,u,w)
                z = cut(i,rates(f))
                stats["total"] += 1
                if z>R//10000:
                    cut_min = min(cut_min,z)
                    continue
                cases.append((u,f))
            stats["remaining"] += len(cases)
            for a,d in product(graphs(k,i+1),graphs(j,8-i)):
                e = tuple(sorted(change(a,A)+change(d,D0)))
                for u,f in cases:
                    z = margin(next(seq),f,e)
                    least = min(least,z.lo)
                    check(larger(z,".000464"),f"repeated witness {i} {h} {l} {u} {digits(z)}")
                    stats["tests"] += 1
    check(next(seq,None) is None,"repeated coverage")
    print("Repeated runs",dict(stats),"cut and support margins in billionths",
          10**9*cut_min//R,10**9*least//R,flush=True)


def marked(data):
    seq = iter(data)
    least = R
    for i in (24,26,8):
        e,f,goals = configuration(i)
        if i!=8:
            lam,j = next(seq)
            S,b,h = support(j,f,e)
            check(lam==100 and smaller(b,".54") and larger(S,T-val(".03")),"cycle budget")
        for pair,cap in zip(goals,CAPS[i],strict=True):
            lam,j = next(seq)
            S,b,h = support(j,f,e,pair,lam)
            check(lam<100 and smaller(b,".75"),"marked body size")
            bonus = RADIUS*Q((100-lam)*cap,10000)
            z = min((S-T+bonus,S-T-2*b*D+2*h*G+J+bonus),key=lambda x:x.lo)
            check(larger(z,".00024"),f"marked {i} {pair} {digits(z)}")
            least = min(least,z.lo)
    check(next(seq,None) is None,"marked coverage")
    print("Marked margin in billionths",10**9*least//R,flush=True)


if __name__=="__main__":
    scalars()
    subgraphs()
    one,many,marks,bodies = json.loads(Path(__file__).with_name("square-eight.json").read_text())
    seen = set()
    ordinary(one)
    repeated(many)
    marked(marks)
    check(len(seen)==len(bodies),"body list coverage")
    print("Checked",len(bodies),"body lists.")

