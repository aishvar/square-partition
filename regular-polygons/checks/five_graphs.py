#!/usr/bin/env python3
"""Five-region contact, length, assignment and area calculations.

No optimization package is used. The stored polygons are checked as
witnesses. All area, support, distance and rate tests use integers.
"""
from collections import defaultdict, Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import isqrt
from pathlib import Path

from four_common import (I,Q,R,PI,val,check,smaller,larger,tan,trig,
                         square,digits)
from five_boxes import CAP, PRICE
from five_local import root, WIN
from graphs import PAIRS, N, words, allowed, edge_mask, bitset, root_area
from six import subsets, subwalls

# Internal cutoff in the area-five scale, D bound, relative-perimeter
# coefficient, rate on the remaining trees, D bound for those trees,
# count before and after symmetries.
TABLE = {
    3: ("5.385",".43","1.447",445,".017",10577,1431),
    5: ("5.692",".32","1.941",250,".005",53404,4827),
    6: ("5.979",".39","2.046",340,".016",108094,8435),
    7: ("5.965",".35","2.118",320,".006",207032,13978),
    8: ("5.9914",".35","2.170",330,".004",378212,22735)
}
V = tuple(range(5))
TREE = [(0,2),(1,2),(0,1),(0,3),(3,4),(0,4),(1,4)]


@cache
def pars(m):
    T,D,b,rate,d,_,_ = TABLE[m]
    r = (val(5)/(m*tan(PI/m))).sqrt()
    return val(T),val(D),val(b),val(rate)/1000,val(d),r


def scalars(m):
    T,D,b,beta,d,r = pars(m)
    x = PI/m
    perimeter = 10*(val(1)/r)
    budget = (perimeter/2+T)/PI.sqrt()-5
    h,t = 1-val(1)/val(2).sqrt(),1-val(1)/val(3).sqrt()
    def f(d,j):
        return j*(1-d)+(1-j*square(1-d)).sqrt()-1
    check(larger(h,0) and smaller(h,D) and smaller(D,2*h),"breaks")
    lower = [f(h,1)+f(D-h,1)]
    if m!=3:
        check(smaller(D,t) and smaller(budget,val(3).sqrt()-1),"two branches")
        lower.append(f(D,2))
        check(all(larger(a,budget) for a in lower),"loss bound")
    else:
        check(smaller(budget,".915") and smaller(t,D) and smaller(D,".5"),"three branches")
        lower.extend((f(D,3),f(t,2)+f(D-t,1)))
        check(all(larger(a,".782") for a in lower),"triangle loss")
        excess = 2*PI.sqrt()*(budget-val(".782"))
        check(smaller(2*PI.sqrt()+excess,perimeter/2),"three walls")
        check(larger(PI/(1+(1+PI/4).sqrt())-val(".5"),".84"),"wall coefficient")
        check(larger(val(".84")*square(perimeter)*perimeter/square(2*(perimeter+2*T)),excess),
              "wall excess")
    check(larger(1+val(2).sqrt(),"2.414"),"linear cap")
    check(larger(2*PI,square(b)),"one wall")
    for j in range(1,m//2+1):
        v = PI/2-j*x
        scale = 8*square(r)
        I2 = scale if 2*j==m else scale*(v/tan(v)+tan(x)/x*v*(v-2*PI/5))
        check(larger(I2,square(b)),"regular cut profile")
    check(smaller(root(m,WIN[m])[1]*r,T),"sharp value vs cutoff")
    check(larger(beta*b*r,2*Q(PRICE[m],100)*(2*d).sqrt()),"moving area")
    check(smaller(d,h),"small loss")


def edge(i,j):
    return 1<<PAIRS.index((min(i,j),max(i,j)))


@cache
def perm(mask,p):
    return sum(edge(p[i],p[j]) for t,(i,j) in enumerate(PAIRS) if mask>>t&1)


@cache
def orders(B):
    groups = [tuple(i for i in V if B[i]==z) for z in sorted(set(B))]
    result = []
    for t in product(*(permutations(g) for g in groups)):
        order = sum(t,())
        result.append(tuple(order.index(i) for i in V))
    return result


@cache
def options(f):
    best,ps = None,set()
    for t in f,f[::-1]:
        for j in range(len(f)):
            g = t[j:]+t[:j]
            B = tuple(bitset(k for k,x in enumerate(g) if x>>i&1) for i in V)
            key = tuple(sorted(B))
            if best is None or key<best:
                best,ps = key,set()
            if key==best:
                ps.update(orders(B))
    return best,tuple(sorted(ps))


def canonical(f,e):
    key,ps = options(f)
    return key,min(perm(e,p) for p in ps)


def invert(key,m):
    return tuple(bitset(i for i in V if key[i]>>j&1) for j in range(m))


def enumeration(m):
    count = 0
    out = defaultdict(set)
    for w in words():
        edges = list(allowed(w))
        if not edges:
            continue
        r = len(w) if len(w)>1 else 0
        v = w+w[:1]
        for cuts in combinations_with_replacement(range(r+1),m-1):
            a = (0,)+cuts+(r,)
            f = tuple(bitset(v[i:j+1]) for i,j in zip(a,a[1:]))
            key,ps = options(f)
            out[key].update(min(perm(e,p) for p in ps) for e in edges)
            count += len(edges)
    size = sum(map(len,out.values()))
    check((count,size)==TABLE[m][-2:],"enumeration count")
    print(m,"sides.",count,"choices,",size,"classes.",flush=True)
    return out


def matches(table,f,e):
    for g in subwalls(f):
        key,ps = options(g)
        for p in ps:
            mask = perm(e,p)
            for b in table.get(key,()):
                if b&mask==b:
                    yield key,b


def tree(m,k):
    a,b,c,d = map(int,k)
    check(a+b+c+d<=m,"side steps")
    cuts = [0,a,a+b,m-c-d,m-c,m]
    f = [set() for _ in range(m)]
    for l,r,i in zip(cuts,cuts[1:],(1,2,0,3,4)):
        for j in range(l,r+1):
            f[j%m].add(i)
    return [sorted(w) for w in f],TREE


@cache
def normals(m):
    return [trig(2*j*PI/m)[::-1] for j in range(m)]


def body(m,f,e,K,mark=-1,discount=1000):
    check(len(f)==m and all(f) and len(K)==5,"label data")
    check(all(type(t) is int and t in V for a in list(f)+list(e) for t in a),"label")
    check(type(discount) is int and 0<=discount<=1000,"distance limit")
    for j,(i,h) in enumerate(e):
        check(i!=h,"loop")
        d = N*discount//1000 if j==mark else N
        for x,y in K[i]:
            for X,Y in K[h]:
                check((x-X)**2+(y-Y)**2<=d*d,"interbody distance")
    areas = [root_area(q) for q in K]
    # Precompute the directed-rounded coordinates of the normal vectors.
    support = sum(max(max(x*u.lo,x*u.hi)+max(y*v.lo,y*v.hi)
                      for i in w for x,y in K[i]) for w,(u,v) in zip(f,normals(m)))
    side = 2*pars(m)[5]*tan(PI/m)
    B = (2*sum(areas)-side*I(support,support))/N
    return B,val(max(areas)+1)/N


def ordinary(m,table,rows):
    T,D,b,beta,d,r = pars(m)
    rates = {}
    bases = []
    for f,e,K in rows:
        B,M = body(m,f,e,K)
        check(larger(B,T),"ordinary base")
        bases.append(B.lo)
        need = (T-B+2*M*D)*1000/(b*val("2.414")*D)
        rate = max(0,need.hi//R+1)
        check(rate<=500,"ordinary rate")
        for case in matches(table,tuple(map(bitset,f)),edge_mask(e)):
            if rates.get(case,1000)>rate:
                rates[case] = rate
    print(len(bases),"ordinary witnesses, minimum B",digits(I(min(bases),min(bases)),7))
    return rates


def special(m,table,rates,records):
    T,D,b,beta,d,r = pars(m)
    for k,proof in records.items():
        f,e = tree(m,k)
        ident = canonical(tuple(map(bitset,f)),edge_mask(e))
        check(ident not in rates and ident[1] in table.get(ident[0],()),"tree class")
        rates[ident] = TABLE[m][3]
        if (m,k)==(6,"2111"):
            # One virtual link in the sole quadrivalent tree.
            sub = canonical(tuple(map(bitset,f)),edge_mask(e[:5]+e[6:]))
            check(sub not in rates and sub[1] in table.get(sub[0],()),"quadrivalent class")
            rates[sub] = TABLE[m][3]
        caps = CAP[m,k]
        needed = {-1,0,1,2,6} if k[:2]==k[2:] else set(range(-1,7))
        check(len(proof)==len(needed) and set(j for j,_,_ in proof)==needed,"marked witnesses")
        if k[:2]==k[2:]:
            check(caps[:3]==caps[3:6],"symmetric caps")
        for j,limit,K in proof:
            B,M = body(m,f,e,K,j,limit)
            if j==-1:
                x = 1-val(1)/val(2).sqrt()
                for v in d,x:
                    check(larger(B-2*M*v+beta*b*(2*v-square(v)).sqrt(),T),"tree mass")
                for v in x,D:
                    check(larger(B-2*M*v+beta*b*(1+val(2).sqrt())*v,T),"linear mass")
            else:
                check(larger(beta*b*(2-d).sqrt(),2*M*d.sqrt()),"marked mass")
                check(larger(B+(1-val(limit)/1000)*r*caps[j]/100,T),f"length {m} {k} {j}")
    missing = {(key,e) for key in table for e in table[key]}-rates.keys()
    check(not missing,f"missing {len(missing)} classes: {list(missing)[:8]}")


def alternatives(f,e,j):
    ns = [i for i in V if i!=j and edge(i,j)&e]
    walls = bitset(i for i in range(len(f)) if f[i]>>j&1)
    for size in range(3,len(ns)+2):
        for others in combinations(ns,size-1):
            labels = (j,)+others
            stars = [sum(edge(h,i) for i in labels if i!=h) for h in labels]
            for removed in subsets(stars[0]):
                fixed = e^removed
                for W in subsets(walls):
                    for only in subsets(W):
                        base = tuple(x^(1<<j) if only>>k&1 else x for k,x in enumerate(f))
                        cases = [canonical(tuple(x|(1<<h) if W>>k&1 else x
                                                 for k,x in enumerate(base)),fixed|star)
                                 for h,star in zip(labels,stars)]
                        yield (size,min(2,bin(W).count("1"))),cases


def averages(m,rates):
    b = pars(m)[2]
    limits = ((2*PI.sqrt()/b).lo*1000//R,((2*PI).sqrt()/b).lo*1000//R,1000)
    count = Counter()
    worst = Counter()
    check(max(rates.values())<=500 and min(rates.values())>=0,"rates")
    for (key,e),rate in rates.items():
        if rate<=200:
            continue
        f = invert(key,m)
        for j in V:
            for z,cases in alternatives(f,e,j):
                total = sum(rates.get(case,0) for case in cases)
                worst[z] = max(worst[z],total)
                count[z] += 1
                check(total<=limits[z[1]],f"conditional {m} {z} {[(c,rates.get(c,0)) for c in cases]}")
    print("Conditional tests",sum(count.values()),"maxima",
          tuple(max(worst[i,j] for i in (3,4,5)) for j in (0,1,2)),"limits",limits)


def run(m):
    scalars(m)
    data = json.loads(Path(__file__).with_name(f"five-{m}.json").read_text())
    table = enumeration(m)
    rates = ordinary(m,table,data["ordinary"])
    special(m,table,rates,data["trees"])
    averages(m,rates)
    options.cache_clear()
    orders.cache_clear()
    perm.cache_clear()


if __name__=="__main__":
    import sys
    for m in TABLE:
        if not sys.argv[1:] or str(m) in sys.argv[1:]:
            run(m)

