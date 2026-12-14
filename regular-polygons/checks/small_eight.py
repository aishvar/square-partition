#!/usr/bin/env python3
"""Eight areas in the pentagon and hexagon. Exclude the five ordinary completions."""
import json
import os
from itertools import product
from pathlib import Path
import subprocess
import tempfile

from four_common import PI, R, Q, val, check, tan, trig, digits, larger
from five_interior import unit
from eight_cuts import outside, rate, size, cutoff, degree
from eight_graphs import cycle, edge, graphs, relabel
from eight_reduction import EXTRA, graph, mass, exceptions
from shifted import (endpoint_test, evaluate, scale, rot, dot, cross, minus, plus, primitive)

ROOT = Path(__file__).parent
CASES = {(m,int(key[2:])):tuple(map(int,w)) for key,m,w in EXTRA}
TOP = {(5,26):15,(6,26):5,(5,52):50,(6,52):170}
ARMS = {26:(0,1,1,3,4,5,6),52:(0,1,2,3,4,5)}
LINKS = {26:((1,2,0,2),(2,0,0,7),(3,2,2,7),(4,3,3,7),(5,4,4,7),
             (6,5,5,7),(0,6,6,7)),
         52:((1,6,0,6),(6,0,0,7),(2,1,1,6),(3,2,2,6),(4,7,3,7),
             (7,3,3,6),(5,4,4,7),(0,5,5,7),(7,6,6,7))}


def threshold(m):
    return size(m)*cutoff(m)


def subgraphs(m,idx,w,e):
    k = len(w)
    # Class 24 is excluded by its own support test, including every subgraph.
    high = {f for key,n,u in exceptions() if n==m and int(key[0])==k and key!="7-24"
            for f,t in relabel(k,int(key[2:]),tuple(map(int,u))) if t==w}
    other = set(graphs(k,8))-high
    extra = sorted(set(e)-cycle(tuple(range(k))))
    possible = []
    for mask in range(1<<len(extra)):
        miss = {v for i,v in enumerate(extra) if (mask>>i)&1}
        if not any((set(e)-miss).issubset(g) for g in other):
            possible.append(miss)
    check(possible==([set(),{(0,2)}] if idx==26 else [set()]),"surviving deletions")
    print(m,idx,"possible deletions",possible)


def unshifted(m,idx,w,e,record):
    k = len(w)
    D = degree(e,range(k,8))
    U = outside(m)
    if idx==24 or TOP[m,idx]!=U:
        q = record["normal"]
        mass(q,e)
        g = evaluate(m,w,q,1,rate(m,D),U,threshold(m),0 if idx==24 else TOP[m,idx])
        check(larger(g,".00035"),"unmarked support")
        print(m,idx,"unmarked support margin",digits(g,10))
    if idx==24:
        return
    subgraphs(m,idx,w,e)
    check(D==4,"wall degree")
    paths = [edge((i-1)%k,i) for i in range(k)]+[edge(i,j) for _,_,i,j in LINKS[idx]]
    check(tuple(sorted(paths))==e,"path adjacency")
    margins = []
    for pair,(length,lam,q) in zip(paths,record["marks"],strict=True):
        check(type(length) is int and 0<length<100 and lam<100,"length cap")
        mass(q,e,pair,lam)
        result = evaluate(m,w,q,1,rate(m,D),U,threshold(m))+Q(length*(100-lam),10000)
        check(larger(result,".0007"),"marked support")
        margins.append(result)
    print(m,idx,len(margins),"marked supports, margin",digits(min(margins,key=lambda z:z.lo),9))


def normals(m,w):
    return [unit(Q(sum(w[:i]),m)) for i in range(len(w))]


def constraints(m,idx,w,record):
    k = len(w)
    N = normals(m,w)
    boxes = record["boxes"]
    count = 7 if idx==26 else 8
    check(len(boxes)==count,"junction count")
    zero = (val(0),val(0))
    for j,point in enumerate(boxes):
        check(len(point)==2,"coordinate pair")
        if idx==26 and j in (1,2):
            basis = ((1,0),(0,1))
        elif j<k:
            basis = (scale(-1,N[j]),rot(N[j]))
        else:
            n = scale(1 if j==6 else -1,unit(Q(w[0],2*m)))
            basis = (n,rot(n))
        for i,(a,b) in enumerate(point):
            check(type(a) is int and type(b) is int and -125<=a<b<=125,"coordinate range")
            offset = int(i==0 and j<k and not (idx==26 and j in (1,2)))
            if offset:
                check(a>=0,"wall distance")
            for sign,h in ((-1,a),(1,b)):
                coeff = [zero]*count
                coeff[j] = scale(sign,basis[i])
                yield coeff,sign*(offset-Q(h,100))
    if idx==52:
        # The transverse coordinate of vertex 7 is measured in the opposite frame.
        for sign in (-1,1):
            n = scale(sign,rot(unit(Q(w[0],2*m))))
            yield [zero]*6+[n,n],-Q(record["central"],50)


def shifted(m,idx,w,record):
    margins = []
    for (goal,c),row in zip(constraints(m,idx,w,record),record["shifts"],strict=True):
        margins.append(endpoint_test(m,w,normals(m,w),ARMS[idx],LINKS[idx],goal,c,row,
                                     rate(m,4),TOP[m,idx],threshold(m),8))
    worst = min(margins,key=lambda z:z.lo)
    check(larger(worst,".00012"),"shifted support margin")
    print(m,idx,len(margins),"shifted supports, margin",digits(worst,9))


def price_check(m,idx,width):
    check(larger(rate(m,4),width*size(m)*(val(TOP[m,idx])/1000).sqrt()),"surplus budget")


def fixed(m,w,rec):
    # Sector coordinates in the ordinary frames, Cartesian at A and Z.
    N = normals(m,w)
    p = [Q(x,100000) for x in rec["prices"]]+[Q(0)]
    check(len(p)==8,"prices")
    price_check(m,26,max(p)-min(p))
    corners = []
    unary = [[0]*4 for _ in range(7)]
    for j,(d,u) in enumerate(rec["boxes"]):
        z = [(val(x)/100,val(y)/100) for x,y in product(d,u)]
        if j not in (1,2):
            z = [plus(scale(1-x,N[j]),scale(y,rot(N[j]))) for x,y in z]
        corners.append(z)
    caps = [v[0] for v in rec["marks"]]
    for i,(j,n) in enumerate(zip(ARMS[26],N)):
        t = p[(i-1)%7]-p[i]
        check(abs(t)*caps[i]<=208,"arm length product")
        for z,P in enumerate(corners[j]):
            d = 1-dot(n,P)
            check(d.lo>=0 and abs(t)*d.norm()<=Q(".83"),"wall product")
            unary[j][z] += primitive(t,d)-(t*(1+d)*cross(n,P)/2).hi
    terms = []
    for r,((a,b,i,j),(x,y)) in enumerate(zip(LINKS[26],rec["projections"],strict=True)):
        check(type(x) is int and type(y) is int and x*x+y*y<=10**10,"support vector")
        n = (Q(x,100000),Q(y,100000))
        t = p[i]-p[j]
        check(abs(t)*caps[7+r]<=166,"link products")
        def term(P,Z):
            d = dot(n,minus(Z,P))/2
            check(abs(t)*max(0,d.hi)<=Q(".83")*R,"projected product")
            return 2*primitive(t,d)-(t*cross(P,Z)/2).hi
        terms.append((a,b,[[term(P,Z) for Z in corners[b]] for P in corners[a]]))
    start = sum(p[i]*(Q(m,8)-w[i]) for i in range(7))*tan(PI/m)
    # Only the second arm at vertex 1 can contribute a positive pure second derivative.
    sn,cs = trig(2*PI/m)
    t = p[1]-p[2]
    check(t>0 and sn.lo>0 and cs.lo>0,"ear orientation")
    low,high = rec["boxes"][1][1]
    error = t*sn*cs*Q(high-low,100)**2/8
    def cost(z):
        return sum(row[v] for row,v in zip(unary,z))+sum(table[z[i]][z[j]] for i,j,table in terms)
    delta = start-error+Q(min(map(cost,product(range(4),repeat=7))),R)-threshold(m)
    check(larger(delta,".065" if m==5 else ".032"),"one interior cell")
    print(m,"one interior cell, 16384 vertices, margin",digits(delta,10),flush=True)


def grid(x):
    return x.lo*(1<<50)//R,-(-x.hi*(1<<50)//R)


def twin(m,w,rec):
    cap = [v[0] for v in rec["marks"]]
    check(cap[6]==cap[7] and cap[10]==cap[11] and cap[14]<=87,"fork caps")
    pair = [cap[i] for i in (6,8,9,10,12,13)]
    low,high = (-160,70) if m==5 else (-133,16)
    D = rec["central"]
    check(type(D) is int and 0<D<=14 and low<=-D and D<=high,"interior prices")
    price_check(m,52,Q(high-low,100))
    # Primitive loss at the link between the interior pieces.
    z = Q(87,100)*Q(14,100)
    check(z<Q(".83") and larger(val(".12")*3*(1+(1-val(z*z)).sqrt()),Q(87,100)**3),
          "central arc loss")
    rows = rec["potentials"]
    thresholds = rec["thresholds"]
    check(len(rows)==len(thresholds)==6 and all(len(r)==11 for r in rows)
          and all(len(r)==2 for r in thresholds),"potential rows")
    check(all(type(a) is int for r in rows+thresholds for a in r),"integer data")
    check(sum(t[1] for t in thresholds)==0,"linear cancellation")
    total = Q(sum(t[0] for t in thresholds),10**5)
    check(larger(total,threshold(m)+Q(1,10000)),"two interior cells")
    print(m,"two interior cells, comparison sum",total,"margin",digits(val(total)-threshold(m),10),
          flush=True)
    boxes = rec["boxes"]
    for i in range(6):
        j = (i+1)%6
        s,c = trig(w[i]*PI/m)
        base = (Q(m,8)-w[i])*tan(PI/m)
        middle = boxes[6+i//3] if i%3==0 else [[0,0],[0,0]]
        limits = boxes[i]+boxes[j]+middle+[[-D,D]]
        yield [m,i,cap[i],cap[j],pair[i],50,low,high,*thresholds[i],
               *grid(base),*grid(c),*grid(s),*rows[i],*rows[j],
               *(v for t in limits for v in t)]


def main():
    tables = json.loads((ROOT/"small-eight.json").read_text())
    rows = []
    for (m,idx),w in sorted(CASES.items()):
        rec = tables.pop(str(m)+str(idx))
        e,_ = graph(f"{len(w)}-{idx}")
        unshifted(m,idx,w,e,rec)
        if idx==24:
            continue
        shifted(m,idx,w,rec)
        if idx==26:
            fixed(m,w,rec)
        else:
            rows.extend(twin(m,w,rec))
    check(not tables and len(rows)==12,"case list")
    text = "".join(" ".join(map(str,row))+"\n" for row in rows)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"sectors"
        subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++20",
                        ROOT/"small_eight_boxes.cpp","-o",exe],check=True)
        subprocess.run([exe],input=text,text=True,check=True)


if __name__=="__main__":
    main()

