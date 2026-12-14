#!/usr/bin/env python3
"""Check four triangular cells. Integer graph search and body witnesses."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

from four_common import I, Q, PI, val, larger, smaller, check, square, digits
from graphs import root_area, N, bitset
from six import subsets

V=tuple(range(4))
PAIRS=tuple(combinations(V,2))
LABELS=list(permutations(V))
ROOT3=val(3).sqrt()
AREA=3*ROOT3/4
SQ=AREA.sqrt()
B0=(2*PI*AREA/3).sqrt()
T=val("4.5211")
D0=val(".425")
TREE=([[0,1],[0,2],[1,2,3]],[[0,1],[0,2],[0,3],[1,3],[2,3]])


def scalars():
    r=1-val(1)/val(2).sqrt()
    t=1-val(1)/ROOT3
    f=lambda d,j: j*(1-d)+(1-j*square(1-d)).sqrt()-1
    p=6*ROOT3
    check(smaller((p/2+T)/(PI*AREA).sqrt()-4,".811"),"initial perimeter budget")
    check(larger(3*val(".325").sqrt()+val(".025").sqrt()-1,".811"),"largest piece")
    check(larger(f(D0,3),".77") and
          larger(ROOT3-1+f(D0-t,1),".77") and
          larger(val(2).sqrt()-1+f(D0-r,1),".77"),"large loss")
    check(smaller(2*(PI*AREA).sqrt()*val(".041"),".166"),"disk excess")
    check(larger(PI/(1+(1+PI/4).sqrt())-val(".5"),".84"),"wall coefficient")
    check(larger(val(".84")*p*p*p/square(3*(p+2*T)),".277"),"triangle wall cost")
    check(larger(B0,"1.649") and larger(1+val(2).sqrt(),"2.414"),"scale")
    check(larger(val(".48")*B0,".791"),"cost of discarded pieces")
    for d in val(".06"),val(".26"),D0:
        y=(2*d-square(d)).sqrt() if smaller(d,".3") else val("2.414")*d
        base=val("4.331")-2*SQ*val(".511")*d
        check(larger(base+val(".791")*y,T),"tree loss")
        if d.lo==val(".26").lo:
            check(larger(base+val(".791")*val("2.414")*d,T),"linear loss")
    check(larger(val(".791"),val("1.74")*AREA*val(".12").sqrt()),"area costs")
    check(larger(val(".791"),2*SQ*val(".81")*val(".06").sqrt()),"marked lengths")
    check(smaller(T-2*B0,"1.23") and larger(val(".791"),B0*val(".06").sqrt()),"link")


def edge(i,j):
    return 1<<PAIRS.index((min(i,j),max(i,j)))


def pair_list(e):
    return [p for i,p in enumerate(PAIRS) if e>>i&1]


def pattern(F,E):
    return tuple(map(bitset,F)),bitset(PAIRS.index(tuple(sorted(p))) for p in E)


@cache
def relabel(mask,p):
    return bitset(p[i] for i in V if mask>>i&1)


@cache
def perm(e,p):
    return sum(edge(p[i],p[j]) for i,j in pair_list(e))


@cache
def canonical(f,e):
    return min((tuple(sorted(relabel(w,p) for w in f)),perm(e,p)) for p in LABELS)


def connected(g,e):
    h=g&-g
    for _ in range(3):
        for i,j in pair_list(e):
            v=(1<<i)|(1<<j)
            if h&v:
                h|=v&g
    return g==h


def words(w=(0,)):
    if len(w)==1 or w[-1]!=w[0]:
        yield w
    if len(w)<6:
        for i in range(min(4,2+max(w))):
            if i!=w[-1]:
                yield from words(w+(i,))


def enumeration():
    graphs={e:[g for g in range(1,8) if connected(g,e) and connected(15^g,e)]
            for e in range(64) if connected(15,e)}
    count=0
    out=set()
    for w in words():
        v=w+w[:1]
        L=len(w) if len(w)>1 else 0
        for e,cuts in graphs.items():
            if any(i!=j and not edge(i,j)&e for i,j in zip(w,v[1:])):
                continue
            if any(sum(((g>>i)^(g>>j))&1 for i,j in zip(w,v[1:]))>2 for g in cuts):
                continue
            for b,c in combinations_with_replacement(range(L+1),2):
                f=tuple(map(bitset,(v[:b+1],v[b:c+1],v[c:L+1])))
                out.add(canonical(f,e))
                count+=1
    check(count==692 and len(out)==151,"graph count")
    print(count,"word, graph and placement choices,",len(out),"symmetry classes.")
    return out


def geometry(F,E,K,mark=None):
    check(len(K)==4 and len(F)==3 and all(F) and all(len(e)==2 for e in E),
          "bad body description")
    check(all(type(i) is int and i in V for g in F+E for i in g),"bad label")
    p=[root_area(q) for q in K]
    for i,j in E:
        check(i!=j,"loop")
        limit=2*N//5 if (i,j)==mark else N
        for x,y in K[i]:
            for X,Y in K[j]:
                check((x-X)**2+(y-Y)**2<=limit*limit,"interbody distance")
    normals=[(val(1),val(0)),(val("-.5"),ROOT3/2),(val("-.5"),-ROOT3/2)]
    support=sum(max((u*x+v*y).hi for i in wall for x,y in K[i])
                for wall,(u,v) in zip(F,normals))
    return (2*SQ*sum(p)-2*ROOT3*I(support,support))/N,val(max(p)+1)/N


def costs(valid):
    data=json.loads(Path(__file__).with_name("triangle-bodies.json").read_text())
    check([row[0] for row in data]==list(range(37)),"witness IDs")
    goal=canonical(*pattern(*TREE))
    table={}
    bases=[]
    for idx,F,E,K in data:
        mark,cap={35:((0,1),1),36:((1,3),"1.6")}.get(idx,(None,None))
        B,upper=geometry(F,E,K,mark)
        if mark:
            check((F,E)==TREE and smaller(upper,".81") and
                  larger(B+val(".6")*val(cap),T),"marked length bound")
            continue
        if idx==30:
            check((F,E)==TREE and larger(B,"4.331") and smaller(upper,".511"),
                  "tree mass estimate")
            continue
        bases.append(B.lo)
        check(larger(B,T),f"witness {idx} at zero loss")
        slope=val("1.649")*val("2.414")
        rate=next(k for k in range(481) if
                  larger(B+D0*(slope*k/1000-2*SQ*upper),T))
        f,e=pattern(F,E)
        for p in LABELS:
            for g in permutations(tuple(relabel(w,p) for w in f)):
                m=perm(e,p)
                table[g,m]=min(table.get((g,m),1000),rate)
    rates={}
    for f,e in valid:
        choices=[r for (g,m),r in table.items() if e&m==e and
                 all(x&y==x for x,y in zip(f,g))]
        if choices:
            rates[f,e]=min(choices)
        else:
            check((f,e)==goal,"uncovered pattern")
            rates[f,e]=480
    check(rates.get(goal)==480 and sum(k==480 for k in rates.values())==1,
          "expected one exceptional tree")
    print(len(bases),"ordinary bodies. Smallest base",digits(I(min(bases),min(bases)),8))
    return rates


def alternatives(f,e,j):
    ns=[i for i in V if i!=j and edge(i,j)&e]
    wallset=bitset(i for i in range(3) if f[i]>>j&1)
    for size in (3,4):
        for others in combinations(ns,size-1):
            labels=(j,)+others
            stars=[sum(edge(h,i) for i in labels if i!=h) for h in labels]
            for removed in subsets(stars[0]):
                fixed=e^removed
                for W in subsets(wallset):
                    for exclusive in subsets(W):
                        base=tuple(x^(1<<j) if exclusive>>k&1 else x
                                   for k,x in enumerate(f))
                        cases=[canonical(tuple(x|(1<<h) if W>>k&1 else x
                                      for k,x in enumerate(base)),fixed|star)
                               for h,star in zip(labels,stars)]
                        yield (size,min(2,bin(W).count("1"))),cases


def averages(rates):
    totals=Counter()
    worst=Counter()
    for f,e in rates:
        for j in V:
            for key,cases in alternatives(f,e,j):
                # Impossible choices cannot be actual recipients and cost 0.
                total=sum(rates.get(case,0) for case in cases)
                worst[key]=max(worst[key],total)
                totals[key]+=1
                check(total<=(2430,1720,995)[key[1]],"conditional sum")
    print("Conditional families",sum(totals.values()),"maxima in thousandths",dict(sorted(worst.items())))


if __name__=="__main__":
    scalars()
    averages(costs(enumeration()))
    print("Triangle. Graph, area, edge and averaging checks passed.")

