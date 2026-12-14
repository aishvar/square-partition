#!/usr/bin/env python3
"""The remaining 141 six-region critical boxes and 705 sector comparisons."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os
import re
import subprocess
import tempfile

from four_common import PI, R, Q, sq, val, tan, larger, smaller, check, digits
from hexagon_six_local import critical, drawing, records, RAD
from six_angles import K, AREA
from six_reduction import cutoff, winning, read

# Tenths of the coefficients of d^2, du, u^2 in the cancelling quadratics.
V = {
     7: ((-2,12,3),(0,13,0),(2,12,-3),(-2,15,2),(2,15,-2)),
     8: ((-2,11,4),(1,13,0),(-1,13,0),(2,11,-4),(0,16,0)),
     9: ((-2,11,4),(2,11,-4),(1,14,-1),(0,16,0),(-1,14,1)),
    11: ((-2,14,2),(-1,13,2),(0,13,0),(1,13,-2),(2,14,-2)),
    12: ((-1,13,2),(0,13,0),(1,13,-2),(-1,14,1),(1,14,-1)),
    13: ((-1,13,2),(1,13,0),(-1,13,0),(1,13,-2),(0,15,0)),
    16: ((-1,13,1),(0,13,1),(0,13,0),(0,13,-1),(1,13,-1)),
    17: ((0,13,0),)*5,
}
V[21] = V[16]

# Integer parts of 10^10 times the reported perimeters.
PRINTED = (185270868503,213112101562,240641823273,266616706945,295854891566,
           323499076228,350934490885,378227856913,404511686253)


def tasks():
    small = read("wheels")
    large = read("starts")
    for m in range(7,126):
        if m>=16 and m%5==0:
            continue
        start = small[str(m)][1] if m<16 else large.pop(str(m))
        yield m,False,start
        if m>=16 and m%5 in (2,3):
            yield m,True,large.pop(str(m)+"a")
    check(not large,"unassigned starting data")


def one(task):
    exe,m,adj,start = task
    gaps = winning(m)
    if adj:
        gaps = tuple(sorted(gaps))
    check(len(start)==15 and all(type(s) is int for s in start),"center specification")
    z,L = critical(m,gaps,tuple(start))
    drawing(m,gaps,z)
    P = m+L/tan(PI/m)
    if not adj:
        check(smaller(L,cutoff(m)),"threshold")
    if m<16:
        k = PRINTED[m-7]
        check(P.within(Q(k,10**10),Q(k+1,10**10)),"printed perimeter")
    else:
        S = (tan(PI/m)*m/PI).sqrt()
        score = ((L-5)/S-2*K*AREA.sqrt())/sq(2*PI/m)
        check(score.within(".24",".26") if adj else
              score.within(".13",".135") if m%5 in (1,4) else score.within(".14",".15"),
              "score")
    v = V.get(m,((0,12,0),)*5) if not adj else ((0,12,0),)*5
    pivots = []
    args = records(m,gaps,z,v,RAD,92,84,pivots)
    proc = subprocess.run([exe],input=args,text=True,check=True,stdout=subprocess.PIPE)
    rows = re.findall(r"(\d+) excluded, (\d+) global, (\d+) local",proc.stdout)
    check(len(pivots)==len(rows)==5,"sector count")
    return m,adj,digits(P,12),min(pivots),[sum(map(int,r)) for r in zip(*rows)]


def run(jobs):
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"six_sectors"
        src = Path(__file__).with_name("hexagon_six_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        work = [(exe,*row) for row in tasks()]
        check(len(work)==141,"order count")
        pivot = R
        totals = [0,0,0]
        def report(results):
            nonlocal pivot,totals
            for m,adj,P,value,counts in results:
                print(m,"adjacent" if adj else "spaced",P,"boxes",counts,flush=True)
                pivot = min(pivot,value)
                totals = [x+y for x,y in zip(totals,counts)]
        if jobs==1:
            report(map(one,work))
        else:
            with ProcessPoolExecutor(max_workers=jobs) as pool:
                report(pool.map(one,work))
    check(pivot>Q(".45")*R,"reported local pivot")
    print("141 roots and drawings, 705 sectors. Minimum pivot in millionths",pivot*10**6//R)
    print("Excluded, global and local totals",*totals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=1)
    run(parser.parse_args().jobs)
