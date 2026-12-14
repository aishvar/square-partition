#!/usr/bin/env python3
"""Eight-region stationary comparisons for 5 to 125 sides."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import os
import re
import subprocess
import tempfile

from four_common import Q, R, val, scale, smaller, sq, check, digits
from eight_cuts import read, cutoff, size
from eight_reduction import small_orders, limits
from eight_local import critical, drawing, records, RAD, P, AREA, RHO
from eight_many import directions, comparison

PRINTED = (146471610074,178834631447,207768404143,243335750084,275395021479,
           307055317863,338621575899,370116072902,401402311335,431102401566,
           464232028120)


def orders(m):
    if m<16:
        yield from small_orders(m)
        return
    j = m%7
    for i in range((0,1,3,4,4,3,1)[j]):
        g = [v+Q(m,7) for v in directions(j,i)]
        check(all(x.denominator==1 for x in g),"integer order")
        yield tuple(map(int,g))


def tasks():
    table = read("starts")
    for m in range(5,126):
        for i,g in enumerate(orders(m)):
            key = str(m)+"abcd"[i]
            yield m,i,g,table.pop(key)
    check(not table,"unused data")


def one(task):
    exe,m,i,g,inputs = task
    check(len(inputs)==1+int(m<16),"layout data")
    start = inputs[0]
    check(len(start)==21 and all(type(x) is int for x in start),"root box")
    if m<16:
        V = inputs[1]
        slope = 130
    else:
        special = (m,i)==(16,2)
        V = [[0,900 if special else 1050,0,0,0,0,0]]*7
        slope = 130 if special else 125
    check(len(V)==7 and all(len(r)==7 and all(type(x) is int for x in r) for r in V),
          "polynomial coefficients")
    check(len(g)==7 and sum(g)==m and min(g)>=0,"gap list")
    z,L = critical(m,g,tuple(start))
    x,b = scale(m)
    if m in (7,14):
        symmetric = [1-b.sqrt()*RHO,val(0)]*7+[P/b.sqrt()]*7
        check(all((u-Q(n,10**6)).norm()<Q(1,10**5) for u,n in zip(symmetric,start)),
              "explicit symmetric root in original box")
    length = m+L/(x*b)
    if not i:
        drawing(m,g,z)
        if m<16:
            check(smaller(L,size(m)*cutoff(m)),"construction")
            k = PRINTED[m-5]
            check(length.within(Q(k,10**10),Q(k+1,10**10)),"printed perimeter")
        else:
            check(smaller(L,b.sqrt()*size(16)*cutoff(16)),"construction")
    elif m<16:
        check(smaller(size(m)*cutoff(m),L),"alternative")
    if m>=16:
        comparison(m%7,i,((L-7)/b.sqrt()+2*P*AREA)/sq(2*x))
    arm,link = limits(m,i)
    lo,hi = {5:(-50,160),6:(-70,170)}.get(m,(-80,180))
    pivots = []
    text = records(m,g,z,V,RAD,link,arm,pivots,slope,lo,hi)
    p = subprocess.run([exe],input=text,text=True,capture_output=True)
    check(p.returncode==0,f"{m} order {i} {p.stdout} {p.stderr}")
    rows = re.findall(r"(\d+) excluded, (\d+) global, (\d+) local",p.stdout)
    check(len(rows)==len(pivots)==7,"sector count")
    return m,i,digits(length,13),min(pivots),[sum(map(int,r)) for r in zip(*rows)]


def run(jobs):
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"sectors"
        src = Path(__file__).with_name("eight_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        work = [(exe,*row) for row in tasks()]
        check(len(work)==272,"fixed-order count")
        totals = [0,0,0]
        pivot = 10*R
        def report(results):
            nonlocal totals,pivot
            for m,i,v,b,counts in results:
                tag = "comparison value" if i else "perimeter"
                print(m,i,tag,v,"boxes",counts,flush=True)
                totals = [x+y for x,y in zip(totals,counts)]
                pivot = min(pivot,b)
        if jobs==1:
            report(map(one,work))
        else:
            with ProcessPoolExecutor(max_workers=jobs) as pool:
                report(pool.map(one,work))
    check(pivot>Q(".28")*R,"fixed-order pivot")
    print("272 roots and 1904 sectors. Minimum pivot in millionths",pivot*10**6//R)
    print("Excluded, global and local totals",*totals)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=1)
    run(parser.parse_args().jobs)

