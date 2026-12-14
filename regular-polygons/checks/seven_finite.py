#!/usr/bin/env python3
"""Verify the critical lengths and fixed-order comparisons for 7 to 125 sides."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
import argparse
import json
import os
import re
import subprocess
import tempfile

from four_common import Q, R, val, sq, scale, check, digits, smaller
from seven_local import critical, drawing, records, RAD
from seven_many import directions, comparison

CUTOFF = (614407,611193,607529,606913,605463,600001,603916,603463,602592,602700)


PRINTED = (197582908127,227554899468,256917205544,286788344555,316201685883,
           343923048454,375018075034,404394174981,433496835611)


def cutoff(m):
    return val(CUTOFF[min(m,16)-7])/100000


def balanced(m):
    return tuple((i+1)*m//6-i*m//6 for i in range(6))


def orders(m):
    yield balanced(m)
    if m in (8,10,14) or m>=16 and m%6 in (2,3,4):
        for order in (1,2) if m>=16 else (1,):
            gaps = [q+Q(m,6) for q in directions(m%6,order)]
            check(all(s.denominator==1 for s in gaps),"integer order")
            yield tuple(map(int,gaps))


def least(w):
    return min(p[i:]+p[:i] for i in range(6) for p in (w,w[::-1]))


def tasks():
    for j in range(1,6):
        required = {least(tuple(int(i in a)+3 for i in range(6)))
                    for a in combinations(range(6),j)}
        check(set(orders(18+j))==required,"all balanced orders")
    table = json.loads(Path(__file__).with_name("seven-starts.json").read_text())
    for m in range(7,126):
        if m>=16 and m%6==0:
            continue
        for i,g in enumerate(orders(m)):
            key = str(m)+"abc"[i]
            yield m,i,g,table.pop(key)
    check(not table,"unassigned data")


def one(task):
    exe,m,i,g,(start,V) = task
    check(len(start)==18 and all(type(x) is int for x in start),"root box")
    check(len(V)==6 and all(len(r)==3 and all(type(x) is int for x in r) for r in V),
          "quadratics")
    z,L = critical(m,g,tuple(start))
    drawing(m,g,z)
    x,b = scale(m)
    P = m+L/(b*x)
    if i==0:
        check(smaller(L,cutoff(m)),"construction threshold")
        if m<16:
            k = PRINTED[m-7]
            check(P.within(Q(k,10**10),Q(k+1,10**10)),"printed value")
    if m>=16:
        comparison(m%6,i,(L-6)/(b.sqrt()*sq(2*x)))
    elif i:
        check(smaller(cutoff(m),L),"small alternative")
    pivots = []
    args = records(m,g,z,V,RAD,88,88,pivots)
    proc = subprocess.run([exe],input=args,text=True,check=True,stdout=subprocess.PIPE)
    rows = re.findall(r"(\d+) excluded, (\d+) global, (\d+) local",proc.stdout)
    check(len(pivots)==len(rows)==6,"sector count")
    return m,i,digits(P,13),min(pivots),[sum(map(int,r)) for r in zip(*rows)]


def run(jobs):
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"seven_sectors"
        src = Path(__file__).with_name("seven_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        work = [(exe,*row) for row in tasks()]
        check(len(work)==214,"layout count")
        totals = [0,0,0]
        pivot = R
        def report(results):
            nonlocal totals,pivot
            for m,i,P,value,counts in results:
                print(m,i,"perimeter",P,"boxes",counts,flush=True)
                totals = [x+y for x,y in zip(totals,counts)]
                pivot = min(pivot,value)
        if jobs==1:
            report(map(one,work))
        else:
            with ProcessPoolExecutor(max_workers=jobs) as pool:
                report(pool.map(one,work))
    check(pivot>Q(".38")*R,"reported fixed-order pivot")
    print("214 roots and drawings, 1284 sectors. Minimum pivot in millionths",pivot*10**6//R)
    print("Excluded, global and local totals",*totals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=1)
    run(parser.parse_args().jobs)
