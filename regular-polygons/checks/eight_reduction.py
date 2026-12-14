#!/usr/bin/env python3
"""Verify eight-region contacts for m >= 5, with five extra patterns at m = 5, 6."""
import argparse
from functools import cache
import os
from pathlib import Path
import subprocess
import tempfile

from four_common import Q, R, val, check, larger, digits
from five_interior import unit
from graphs import root_area, N
from six_reduction import supports, wall
from eight_graphs import edge, orbits, compositions
from eight_cuts import (read, verify, degree, rate, wheel, outside, size, cutoff,
                        repeated, REPEATED)

MODES = {"arms","links","gaps"}
MARKS = [edge(i,(i-1)%7) for i in range(7)]+[(i,7) for i in range(7)]
SECOND = {9:"1111212",10:"1121122",11:"1122122",12:"1212222",13:"1222213",15:"1322223"}
EXTRA = {("6-52",5,"011111"),("6-52",6,"111111"),("7-24",5,"1101101"),
         ("7-26",5,"0111011"),("7-26",6,"0111111")}


def balanced(m):
    return tuple((i+1)*m//7-i*m//7 for i in range(7))


def small_orders(m):
    yield balanced(m)
    if m in SECOND:
        yield tuple(map(int,SECOND[m]))


def limits(m,j):
    # Arm and link caps, in hundredths at inradius one for the fixed-order tests.
    if m==5:
        return 85,74
    if m==6:
        return 87,71
    if m==15 and j:
        return 67,54
    return (89,81) if m<16 else (90,82)


def graph(key):
    k,i = map(int,key.split("-"))
    return orbits(k)[i]


def mass(polys,e,mark=None,lam=100):
    check(len(polys)==8 and (mark is None or mark in e),"body data")
    check(type(lam) is int and 0<=lam<=100,"marked coefficient")
    b = [root_area(poly) for poly in polys]
    for i,j in e:
        d2 = (lam*(N//100) if mark==(i,j) else N)**2
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=d2,"cross distance")
    return sum(b),max(b)+1,min(b)


@cache
def charges(m,D):
    u = val(outside(m))/1000
    j = wheel(m) if D==0 else rate(m,D)
    return 2*(1-(1-u).sqrt()),2*((1+u).sqrt()-1),j*u.sqrt()


def credit(m,D,amount):
    # Lengths at inradius one for m <= 15 and at area pi for the tail.
    b,M,l = amount
    c,d,J = charges(m,D)
    loss = (c*M-d*l)/N-J
    return size(m)*(val(2*b)/N-max(val(0),loss,key=lambda x:x.hi)-cutoff(m))


def exceptions():
    ex = set(EXTRA)
    for m in range(5,16):
        for g in small_orders(m):
            ex.add(("7-27",m,"".join(map(str,g))))
    return ex


def discrete(left):
    data = read("discrete")
    check(set(data)=={k for k,ms in left.items() if min(ms)<16},"single-run families")
    ex = exceptions()
    count = nwit = 0
    overall = val(10)
    for key,(bodies,indices) in sorted(data.items()):
        k = int(key[0])
        e,group = graph(key)
        D = degree(e,range(k,8))
        check(set(indices)=={str(m) for m in left[key] if m<16},"finite sides")
        masses = [mass(q,e) for q in bodies]
        used = set()
        worst = val(10)
        n = 0
        for label,s in indices.items():
            m = int(label)
            words = (w for w in compositions(m,k) if all(tuple(w[i] for i in p)>=w for p in group))
            table = {}
            for i,w in zip(s,words,strict=True):
                check(type(i) is int,"integer index")
                if i==-2:
                    ex.remove((key,m,"".join(map(str,w))))
                    continue
                check(0<=i<len(bodies),"witness index")
                if i not in table:
                    table[i] = credit(m,D,masses[i]),supports(m,bodies[i])
                base,S = table[i]
                v = base-wall(m,w,S)
                if v.lo<worst.lo:
                    check(larger(v,".00008"),f"finite {key} {m} {w} {digits(v)}")
                    worst = v
                used.add(i)
                n += 1
        check(len(used)==len(bodies),"unused bodies")
        print(key,n,"ordinary placements",len(bodies),"witnesses, slack",digits(worst,9),flush=True)
        count += n
        overall = min(overall,worst,key=lambda x:x.lo)
        nwit += len(bodies)
    check(not ex and (count,nwit)==(975138,19925),"ordinary and special counts")
    print("Ordinary totals",count,nwit,"slack",digits(overall,10),flush=True)


def repeats():
    data = read("repeated")
    worst = val(10)
    count = nwit = 0
    for (m,j,idx),(bodies,indices) in zip(REPEATED,data,strict=True):
        e,missing = list(repeated(j,1,0))[idx]
        D = degree(e,missing)
        order = tuple(range(j+1))+(0,)+tuple(range(j+1,7))
        table = [(credit(m,D,mass(q,e)),supports(m,q)) for q in bodies]
        words = sorted(compositions(m,8),key=lambda w:sum(x*x for x in w))
        check(set(indices)==set(range(len(bodies))),"repeated body list")
        for w,i in zip(words,indices,strict=True):
            base,S = table[i]
            v = base-wall(m,w,[[s[k] for k in order] for s in S])
            worst = min(v,worst,key=lambda x:x.lo)
            count += 1
        nwit += len(bodies)
    check(larger(worst,".0009") and (count,nwit)==(4092,605),"repeated wall tests")
    print("Repeated totals",count,nwit,"slack",digits(worst,10),flush=True)


def wheels():
    data = read("wheels")
    worst = val(10)
    e,_ = graph("7-27")
    check(set(e)==set(MARKS),"wheel graph")
    for m in range(5,16):
        for j,g in enumerate(small_orders(m)):
            w,rows = data.pop(str(m)+"ab"[j])
            check(tuple(w)==g,"wheel order")
            arm,link = limits(m,j)
            for (lam,q),mark in zip(rows,MARKS,strict=True):
                base = credit(m,0,mass(q,e,mark,lam))
                bonus = Q((100-lam)*(link if 7 in mark else arm),10000)
                v = base+bonus-wall(m,w,supports(m,q))
                worst = min(v,worst,key=lambda x:x.lo)
    check(not data and larger(worst,".0004"),"wheel path tests")
    print("17 orders and 238 marked tests, slack",digits(worst,10),flush=True)


def conventions(key):
    if key=="gaps":
        return 1,[(1,6)]
    if key=="arms":
        return 2,[(0,6)]
    if key=="links":
        return 2,[(1,6)]
    sy = set()
    for p in graph(key)[1]:
        for i,j in enumerate(p):
            if i!=j:
                sy.add((i,j))
                break
    return 0,sorted(sy)


def sector(i,j):
    a,b = Q(i,256),Q(j,256)
    v,w = val(".9934"),val("1.014")
    return [tuple(c*z for c in unit(t)) for t,z in
            ((a,v),(b,v),(a,w),(b,w),((a+b)/2,w/unit((b-a)/2)[0]))]


def continuous(left):
    data = read("continuous")
    ordinary = {k for k,ms in left.items() if 16 in ms}
    check("7-27" in ordinary and set(data)==(ordinary-{"7-27"})|MODES,"continuous keys")
    check(sum(map(len,data.values()))==14735,"continuous body lists")
    H,G = 10**15,256
    def rounded(x):
        z = ((x.lo+x.hi)*H+R)//(2*R)
        check((z-1)*R<=x.lo*H and x.hi*H<=(z+1)*R,"trigonometric rounding")
        return z
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"turns"
        src = Path(__file__).with_name("eight_turns.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        path = Path(temp)/"supports"
        with path.open("w") as fo:
            margin = Q(1,32)+Q(1,10**8)
            print(1014*(H//1000),file=fo)
            for j in range(G+1):
                for dx in (-margin,margin):
                    print(*map(rounded,unit(Q(j,G)+dx)),file=fo)
                for v in sector(max(0,j-1),j):
                    print(*map(rounded,v),file=fo)
            print(len(data),file=fo)
            for key,bodies in sorted(data.items()):
                row = "7-27" if key in MODES else key
                e,_ = graph(row)
                k = int(row[0])
                D = 0 if key in MODES else degree(e,range(k,8))
                mode,sy = conventions(key)
                mark = {"arms":(0,6),"links":(0,7)}.get(key)
                bonus = Q({"arms":89,"links":81}.get(key,0)*44,10000)
                print(key,k,mode,len(sy),len(bodies),file=fo)
                for i,j in sy:
                    print(i,j,file=fo)
                for qs in bodies:
                    c = credit(16,D,mass(qs,e,mark,56))+bonus
                    print(c.lo*10**8//R,file=fo)
                    for q in qs[:k]:
                        print(len(q),*(v for p in q for v in p),file=fo)
        with path.open("r") as fi:
            subprocess.run([exe],stdin=fi,check=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part",choices=["graphs","finite","turns","all"],default="all")
    part = parser.parse_args().part
    left = verify()
    if part in ("finite","all"):
        repeats()
        wheels()
        discrete(left)
    if part in ("turns","all"):
        continuous(left)

