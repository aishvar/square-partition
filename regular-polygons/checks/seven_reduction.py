#!/usr/bin/env python3
"""Verify the seven-region reduction for regular polygons with at least seven sides."""
import argparse
from functools import cache
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path
import subprocess
import tempfile

from four_common import PI, R, Q, val, scale, check, digits, larger
from five_interior import root, unit, sector
from graphs import root_area, N
from six_reduction import supports, wall
from seven_graphs import (preliminary, symmetries, edge, graph, GENERAL, DEGREE, WHEEL)
from seven_finite import cutoff, orders

SMALL = {f"5-{i}" for i in range(8,14)}|{f"6-{i}" for i in range(11)}|{f"7-{i}" for i in range(4)}
LARGE = {f"5-{i}" for i in (12,13)}|{f"6-{i}" for i in (1,2,3,5,6)}|{f"7-{i}" for i in range(4)}
MODES = {"large","arms","links","gaps"}
MARKS = [edge(i,(i-1)%6) for i in range(6)]+[(i,6) for i in range(6)]


def read(name):
    path = Path(__file__).with_name("seven-"+name+".json")
    return json.loads(path.read_text())


def mass(polys,key,mark=None):
    check(len(polys)==7,"body count")
    b = [root_area(poly) for poly in polys]
    check(mark is None or mark in graph(key),"marked pair")
    for i,j in graph(key):
        d2 = (N//2 if mark==(i,j) else N)**2
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=d2,"cross distance")
    return sum(b),max(b)+1,min(b)


@cache
def size(m):
    return root(PI/7 if m==16 else scale(m)[1]*PI/7)


@cache
def changes(d):
    return 1-root(1-val(d)/100),root(1+val(d)/100)-1


def credit(m,amount,key):
    b,M,l = amount
    if key in ("arms","links"):
        check(10*M<=16*N,"marked body size")
        return 2*size(m)*b/N+val(".44")
    rates = (WHEEL if key in ("gaps","6-0","large") else
             DEGREE if key=="6-1" else GENERAL)
    values = []
    for d,j in rates:
        if key=="large" and d==0:
            continue
        c,e = changes(d)
        area = b-c*M+e*l
        # The sum of weighted area roots is nonnegative. An upward
        # rounding of the largest root can cost a unit for point bodies.
        values.append(2*size(m)*val(Q(max(0,area.lo),R))/N+val(j)/10000)
    return min(values,key=lambda v:v.lo)


def cases(m,key):
    k = int(key[0])
    group = [p for p in symmetries(key) if p!=tuple(range(k))]
    exceptions = set(orders(m)) if key=="6-0" else set()
    for t in combinations_with_replacement(range(m+1),k-1):
        w = tuple(y-x for x,y in zip((0,)+t,t+(m,)))
        if w not in exceptions and not any(tuple(w[i] for i in p)<w for p in group):
            yield w


def discrete():
    data = read("discrete")
    check(set(data)==SMALL,"finite families")
    ntests = nwit = 0
    for key,(bodies,indices) in sorted(data.items()):
        check(set(indices)==set(map(str,range(7,16))),"side range")
        masses = [mass(q,key) for q in bodies]
        used = set()
        worst = val(10)
        count = 0
        for m in range(7,16):
            table = {}
            target = cutoff(m)
            for i,w in zip(indices[str(m)],cases(m,key),strict=True):
                check(type(i) is int and 0<=i<len(bodies),"witness index")
                if i not in table:
                    table[i] = credit(m,masses[i],key)-target,supports(m,bodies[i])
                base,S = table[i]
                v = base-wall(m,w,S)
                if v.lo<worst.lo:
                    check(larger(v,".00005"),f"finite {key} {m} {w} {digits(v)}")
                    worst = v
                used.add(i)
                count += 1
        check(len(used)==len(bodies),"unused bodies")
        print(key,count,"placements",len(bodies),"witnesses, slack",digits(worst,8),flush=True)
        ntests += count
        nwit += len(bodies)
    check((ntests,nwit)==(943941,19350),"finite totals")
    print("Finite placement totals",ntests,nwit,flush=True)


def wheels():
    data = read("wheels")
    worst = val(10)
    for m in range(7,16):
        for j,g in enumerate(orders(m)):
            w,bodies = data.pop(str(m)+("a" if j else ""))
            check(g==tuple(w) and len(bodies)==13,"special order")
            check(not any(tuple(g[i] for i in p)<g for p in symmetries("6-0")),
                  "order representative")
            for q,mark in zip(bodies,[None]+MARKS):
                key = "large" if mark is None else "arms" if 6 not in mark else "links"
                C = credit(m,mass(q,"6-0",mark),key)
                v = C-wall(m,w,supports(m,q))-cutoff(m)
                check(larger(v,".004"),f"wheel {m} {g} {mark} {digits(v)}")
                worst = min(worst,v,key=lambda t:t.lo)
    check(not data,"wheel list")
    print("Twelve orders and 156 marked or large-surplus tests, slack",digits(worst,9),flush=True)


def conventions(key):
    if key=="large":
        return 2,[(0,i) for i in range(1,6)]+[(1,5)]
    if key=="gaps":
        return 1,[(1,5)]
    if key=="arms":
        return 2,[(0,5)]
    if key=="links":
        return 2,[(1,5)]
    sy = set()
    for p in symmetries(key):
        for i,j in enumerate(p):
            if i!=j:
                sy.add((i,j))
                break
    return 0,sorted(sy)


def continuous():
    data = read("continuous")
    check(set(data)==LARGE|MODES,"continuous families")
    check(sum(map(len,data.values()))==9980,"continuous body lists")
    H,G = 10**15,256
    def rounded(x):
        z = ((x.lo+x.hi)*H+R)//(2*R)
        check((z-1)*R<=x.lo*H and x.hi*H<=(z+1)*R,"trigonometric rounding")
        return z
    def write_vector(v):
        print(*map(rounded,v),file=fo)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"turns"
        src = Path(__file__).with_name("seven_turns.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        path = Path(temp)/"supports"
        with path.open("w") as fo:
            margin = Q(1,32)+Q(1,10**8)
            print(rounded(val(1)/unit(Q(1,32))[0])+1,file=fo)
            for j in range(G+1):
                for dx in (-margin,margin):
                    write_vector(unit(Q(j,G)+dx))
                for p in sector(2*max(0,j-1),2*j,16):
                    write_vector(p)
            print(len(data),file=fo)
            for key,bodies in sorted(data.items()):
                row = "6-0" if key in MODES else key
                k = int(row[0])
                mode,sy = conventions(key)
                mark = {"arms":(0,5),"links":(0,6)}.get(key)
                print(key,k,mode,len(sy),len(bodies),file=fo)
                for i,j in sy:
                    print(i,j,file=fo)
                for qs in bodies:
                    c = credit(16,mass(qs,row,mark),key)-cutoff(16)
                    print(c.lo*10**8//R,file=fo)
                    for q in qs[:k]:
                        print(len(q),*(v for p in q for v in p),file=fo)
        with path.open("r") as fi:
            subprocess.run([exe],stdin=fi,check=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part",choices=["graphs","finite","turns","all"],default="all")
    part = parser.parse_args().part
    if part in ("graphs","all"):
        preliminary()
    if part in ("finite","all"):
        wheels()
        discrete()
    if part in ("turns","all"):
        continuous()
