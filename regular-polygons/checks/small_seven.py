#!/usr/bin/env python3
"""Seven regions in a square and a regular pentagon. Run small_cells.py first."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import os
import re
import subprocess
import tempfile

from four_common import (PI, Q, R, I, val, scale, square, tan, larger, smaller,
                         check, digits)
from five_interior import root
from graphs import root_area, N
from six_reduction import supports, side
from seven_graphs import graph, orbits, maximal, change, symmetries, cycle, edge
from seven_finite import balanced
from seven_local import critical, drawing, records, RAD
from small_cells import LIMITS, CUTOFF

W = root(2*PI)
C = 2*root(PI)
DELTA = Q(".045")


@cache
def constants(m):
    U = Q(LIMITS[m][0])
    radius = root(val(7)/(m*tan(PI/m)))
    B = root(2*PI*(m-2)/m)
    T = val("8.243") if m==3 else val(CUTOFF[m])*radius
    return U,radius,B,T


@cache
def profile(m,z):
    """For area seven, in the increasing half of the relative profile."""
    check(0<=z<=Q(7,2),"profile argument")
    _,radius,B,_ = constants(m)
    terms = [B*root(z)]
    if m==4:
        terms.append(root(7))
    if m==5:
        extra = square(radius)*(tan(2*PI/5)-2*tan(PI/5))
        terms.append(root(2*PI*(z+extra)/5))
    return min(terms,key=lambda t:t.lo)


@cache
def loss(z):
    return 1-root(1-z)


@cache
def saving(m,z):
    return constants(m)[2]*root(z/37)


def scalars(m):
    U,r,B,T = constants(m)
    check(larger(B*(1+root(2)),C) and larger(3*C+4*B,2*T),"retained costs")
    check(larger(C/7,B/4),"wheel credit")
    check(larger(B/4-val("2.4")*root(DELTA)/r,val(".01")*r),"price payment")
    check(larger(B*(1+root(1-DELTA))/4,val("3.2")*root(DELTA)),"marked credit")
    check(smaller(2*(1+1+square(tan(PI/m))),square("2.8")),"global radius")
    check(smaller(root(2*m*tan(PI/m)/(21*root(3))),1),"reference inradius")
    if m==4:
        check(larger(root(7),B),"unit area profile")
    else:
        extra = square(r)*(tan(2*PI/5)-2*tan(PI/5))
        check(larger(2*PI*(1+extra)/5,square(B)),"unit area profile")
    for z in (Q(0),U):
        def cost(k):
            return m*B+(k-m)*W-W*loss(z)+2*saving(m,z)
        def cut(i):
            return profile(m,min(i,7-i)-z)
        check(larger(cost(5)+2*(cut(1)+cut(2)),2*T+val(".32")),"two repeats")
        for sizes in ((1,1,4),(1,2,3),(2,2,2)):
            check(larger(cost(6)+sum(map(cut,sizes)),2*T+val(".66")),"three runs")


def compositions(m,k):
    for t in combinations_with_replacement(range(m+1),k-1):
        yield tuple(y-x for x,y in zip((0,)+t,t+(m,)))


def contacts(m,w,labels):
    out = [set() for _ in range(m)]
    a = 0
    for h,i in zip(w,labels,strict=True):
        for t in range(a,a+h+1):
            out[t%m].add(i)
        a += h
    check(a==m and all(out),"wall cover")
    return tuple(tuple(sorted(t)) for t in out)


def costs(m,f):
    b = (C,W,constants(m)[2])
    return tuple(b[min(2,sum(i in t for t in f))] for i in range(7))


def bodies(polys,e,mark=None):
    check(len(polys)==7,"number of bodies")
    b = [root_area(poly) for poly in polys]
    check(mark is None or mark in e,"marked pair")
    for i,j in e:
        d2 = (N//2 if mark==(i,j) else N)**2
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=d2,"cross distance")
    return sum(b),max(b)+1,min(b)


def wall(m,f,h):
    s = sum(max(row[i] for i in t) for row,t in zip(h,f,strict=True))
    return I(s,s)*side(m)*constants(m)[1]


def credit(m,q,e,mode=None):
    U,r,B,T = constants(m)
    marked = mode not in (None,"wheel")
    b,M,_ = bodies(q,e,mode if marked else None)
    base = 2*val(b)/N-T
    if marked:
        check(10*M<=16*N,"marked body size")
        base += val(".44")*r
    elif mode=="wheel":
        base += min((B*root(z)/4-2*M*loss(z)/N for z in (DELTA,U)),key=lambda a:a.lo)
    else:
        base += min(val(0),saving(m,U)-2*M*loss(U)/N,key=lambda a:a.lo)
    return base,supports(m,q)


def repeated_cost(m,j,f):
    U,r,B,T = constants(m)
    rates = costs(m,f)[1:]
    high = max(rates,key=lambda a:a.hi)
    d = min(6-j,1+j)
    margins = []
    for z in (Q(0),U):
        first = rates[0]*root(1-z) if j==1 else profile(m,j-z)
        v = sum(rates)-high*loss(z)+2*saving(m,z)+first+profile(m,d-z)
        margins.append(v-2*T)
    return min(margins,key=lambda a:a.lo)


def split_orders(m):
    for j in (1,2,3):
        for h in range(min(3,j)):
            for l in range(3-h):
                word = (0,)+tuple(range(1,j+1-h))+(0,)+tuple(range(j+1,7-l))
                yield j,h,l,word


def split_graphs(j,h,l):
    for a,b in product(maximal(j+1-h,j+1),maximal(7-j-l,7-j)):
        yield tuple(sorted(a+change(b,(0,)+tuple(range(j+1,7)))))


def placements(m,data):
    _,_,_,T = constants(m)
    stats = Counter()
    margins = []
    def run(key,e,cases):
        if not cases:
            return
        lists,indices = data.pop(key)
        table = [credit(m,q,e) for q in lists]
        check(all(type(i) is int for i in indices) and set(indices)==set(range(len(table))),
              "witness indices")
        stats["lists"] += len(lists)
        for f,i in zip(cases,indices,strict=True):
            base,S = table[i]
            v = base-wall(m,f,S)
            check(larger(v,".0001"),f"ordinary {m} {key} {f} {digits(v)}")
            margins.append(v)
    for j,h,l,word in split_orders(m):
        rows = []
        for w in compositions(m,len(word)):
            f = contacts(m,w,word)
            stats["split total"] += 1
            if smaller(repeated_cost(m,j,f),".0001"):
                rows.append(f)
            else:
                check(larger(repeated_cost(m,j,f),0),"split cut")
        stats["split positions"] += len(rows)
        if rows:
            for i,e in enumerate(split_graphs(j,h,l)):
                run(f"r{j}{h}{l}-{i}",e,rows)
                stats["split tests"] += len(rows)
    for k in (5,6,7):
        for i,e in enumerate(orbits(k)):
            key = f"{k}-{i}"
            rows = []
            for w in compositions(m,k):
                if any(tuple(w[u] for u in p)<w for p in symmetries(key)):
                    continue
                stats["single total"] += 1
                f = contacts(m,w,range(k))
                if key=="6-0" and w==balanced(m):
                    stats["wheel"] += 1
                elif larger(sum(costs(m,f)),2*T):
                    stats["single cuts"] += 1
                else:
                    rows.append(f)
            stats["single tests"] += len(rows)
            run(key,e,rows)
    check(not data and stats["wheel"]==1,"unassigned or exceptional data")
    print(m,"sides,",dict(stats),"minimum margin",
          digits(min(margins,key=lambda a:a.lo),9),flush=True)


def wheel(m,entry,exe):
    U,r,B,T = constants(m)
    w,start,V,witnesses = entry
    g = balanced(m)
    check(g==tuple(w) and len(start)==18 and all(type(x) is int for x in start),"start")
    check(len(V)==6 and all(len(a)==3 and all(type(v) is int for v in a) for a in V),
          "quadratic forms")
    e = graph("6-0")
    check(set(e)==cycle(6)|{(i,6) for i in range(6)},"full wheel")
    for i in range(6):
        other = (set(e)-{(i,6)})|{edge((i-1)%6,(i+1)%6)}
        check(tuple(sorted(other)) in maximal(6,7),"wheel completion")
    f = contacts(m,w,range(6))
    margins = []
    for q,mark in zip(witnesses,("wheel",)+e,strict=True):
        base,S = credit(m,q,e,mark)
        v = base-wall(m,f,S)
        check(larger(v,".005"),f"wheel {m} {mark} {digits(v)}")
        margins.append(v)
    print(m,"sides, wheel margins",digits(margins[0],9),
          digits(min(margins[1:],key=lambda a:a.lo),9),flush=True)
    z,L = critical(m,g,tuple(start))
    drawing(m,g,z)
    check(smaller(r*L,T),"competing length")
    P = m+L/tan(PI/m)
    floor = {4:105614529285458,5:136682365317991}[m]
    check(P.within(Q(floor,10**13),Q(floor+1,10**13)),"printed perimeter")
    pivots = []
    args = records(m,g,z,V,RAD if m==4 else RAD/8,88,88,pivots)
    check(min(pivots)>Q(".125")*R,"local convexity")
    proc = subprocess.run([exe],input=args,text=True,check=True,stdout=subprocess.PIPE)
    rows = re.findall(r"(\d+) excluded, (\d+) global, (\d+) local",proc.stdout)
    check(len(pivots)==len(rows)==6,"sectors")
    print(m,"perimeter",digits(P,14),"pivot in millionths",min(pivots)*10**6//R,
          "excluded, global, local",[sum(map(int,v)) for v in zip(*rows)],flush=True)


def main():
    data = json.loads(Path(__file__).with_name("small-seven.json").read_text())
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"sectors"
        src = Path(__file__).with_name("seven_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        for m in (4,5):
            scalars(m)
            star,rows = data.pop(str(m))
            placements(m,rows)
            wheel(m,star,exe)
    check(not data,"extra side count")


if __name__=="__main__":
    main()
