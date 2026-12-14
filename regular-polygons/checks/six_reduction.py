#!/usr/bin/env python3
"""Contacts and fragmentation for six equal regions in a regular m-gon, m >= 7."""
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path
import json

from four_common import I, Q, R, PI, val, scale, square, tan, larger, smaller, check, digits
from five_interior import unit, arc, sector, dot, root, G
from graphs import root_area, N

# Internal length at inradius one. Last row covers every m >= 16.
CUTOFF = (555116,551369,548292,541371,545720,545275,544555,543740,540982,543040)
PROFILE = {35:938,47:1087,50:1120,100:1507,135:1679,147:1732,150:1745,153:1756,
           165:1795,200:1889,235:1953,247:1969,250:1972,253:1975,265:1986,300:1999}
J_LO = {0:0,50:218,53:224,65:287}
BASE = ((0,0),(302,2210),(380,2890))
BIG = ((30,960),(302,2820),(380,4330))
SIX = range(6)


def cutoff(m):
    return val(Q(CUTOFF[min(m,16)-7],100000))


def scalar():
    p = root(PI/6)
    check(larger(PI*root(6)/3,"2.565") and smaller(scale(7)[1]*PI/6,".562"),"scale")
    check(larger(val("1.58")/root(26),".309"),"square root credit")
    check(larger(2*val("2.565")+4*val("1.507"),2*cutoff(7)),"two interior labels")
    for m in range(7,17):
        a = scale(m)[1]*PI/6 if m<16 else PI/6
        check(smaller((6*a+cutoff(m))/root(PI*a)-6,".716"),"fragmentation")
    check(larger(2*root(".35")+root(".30")-1,".716"),"single large deficit")
    check(larger(root(2)+root(".15")+root(".85")-2,".716"),"total area loss")
    h = 1-val(1)/root(2)
    def branches(d):
        return 1-d+root(1-2*square(1-d)),root(".5")+root(2*(d-h)-square(d-h))
    check(all(larger(y-val(".38"),".716") for y in branches(val(".38"))),"D bound")
    for d,C in list(BASE[1:])+list(BIG):
        t = val(d)/1000
        j = val(".309" if (d,C) in BASE else ".395")
        c = val(".263" if (d,C) in BASE else ".395")
        if d<=302:
            check(larger(j*root(2*t-square(t)),Q(C,10000)),"first credit")
        if d>=302:
            check(all(larger(c*y,Q(C,10000)) for y in branches(t)),"second credit")
    for a,b in ((0,50),(50,53),(53,65)):
        for d in (a,b):
            x = val(d)/100
            t = val(".309")*root(x) if a<53 else val(".263")*(root(".5")+root(x-val(".5")))
            check(t.lo*1000>=J_LO[d]*R,"cut credit")
    check(larger(val(".393"),val("2.85")*val(".562")*root(".06")),"area payment")
    check(larger(val(".395")*root("1.97"),2*root(".562")*val("1.9")*root(".03")),
          "path payment")
    check(larger(PI*(Q(24,100)-Q(1,8)),".36") and
          smaller(PI*(Q(69,100)+Q(1,8)),"2.57"),"normal range")
    check(smaller(val(1)/unit(Q(1,32))[0],"1.021"),"outer radius")
    check(larger(val("1.58")*(1+root(2)),2*root(PI*val(".562"))),"retained loss")
    check(larger(p,".72"),"area")


def profile():
    check(smaller(scale(16)[1],"1.0131"),"many-side scale")
    # A concave v*cot(v) lies above its secants. Subtract the
    # interpolation error of the quadratic part on each subinterval.
    K = 192
    nodes = [(val(0),val(1))]
    for i in range(1,K):
        v = i*PI/(2*K)
        nodes.append((v,v/tan(v)))
    nodes.append((PI/2,val(0)))
    for z,h in PROFILE.items():
        cut = (Q(1,2)-Q(z,600))*PI
        target = val(Q(h*h,4000000))
        check(larger(PI*PI*z/1200,target),"one wall")
        for m in range(7,16):
            x,b = scale(m)
            for j in range(1,(m+1)//2):
                v = PI/2-j*x
                check(larger(v/tan(v)+b*v*(v-cut),target),f"profile {z} {m}")
        for b in (val(1),val("1.0131")):
            err = b*square(PI/(2*K))/4
            for i,(v,c) in enumerate(nodes):
                check(larger(c+b*v*(v-cut)-err,target),f"profile {z} at {i}")
    check(larger(val("1.120")*root(2),"1.58"),"discarded pieces")


def edge(i,j):
    return tuple(sorted((i,j)))


def cycle(w):
    return {edge(i,j) for i,j in zip(w,w[1:]+w[:1])}


# The incidence count of each edge in one row is at most two.
CUTS = ("1 1 2 23 45 34 5","1 1 01 3 45 34 234","1 1 2 012 45 4 234",
        "1 2 12 3 45 34 5","1 2 12 012 45 4 34")


def cut_bound(sets,missing=-1):
    worst = 100000
    for d,J in J_LO.items():
        for donor,receiver in permutations(SIX,2):
            total = 2*J
            for S in sets:
                z = 100*len(S)+d*((receiver in S)-(donor in S))
                if S==(missing,):
                    total += isqrt(2565**2*z//100)
                else:
                    total += PROFILE[min(z,600-z)]
            worst = min(worst,total)
    return worst


def repeated():
    bounds = []
    for i,row in enumerate(CUTS):
        j,t = (1,i) if i<3 else (2,i-3)
        w = (0,*range(j+1,6))
        e = cycle(tuple(range(j+1))) | cycle(w)
        e.update(edge(w[t],w[(t+r)%len(w)]) for r in range(2,len(w)-1))
        S = [tuple(map(int,s)) for s in row.split()]
        for a,b in e:
            check(sum((a in s)^(b in s) for s in S)<=2,"overused edge")
        bounds.append(cut_bound(S))
    missing = []
    for j in (1,2):
        S = [(i,) for i in range(1,6)]+[tuple(range(1,j+1)),tuple(range(j+1,6))]
        missing.extend(cut_bound(S,i) for i in range(1,6))
    check(min(bounds+missing)>11104,"repeated label")
    print("Repeated boundary labels, bounds on twice the length in thousandths:",
          bounds,"with an interior label",min(missing))



EXTRA = {"50":"05 15 25 35 45", "51":"02 24 05 25 45",
         "52":"02 03 05 35 45", "53":"02 05 25 35 45",
         "60":"02 24 04", "61":"02 03 04", "62":"02 03 35"}
MARKS = [edge(i,(i-1)%5) for i in range(5)]+[(i,5) for i in range(5)]


@cache
def graph(key):
    return cycle(tuple(range(int(key[0]))))|{tuple(map(int,s)) for s in EXTRA[key].split()}


@cache
def symmetries(key):
    k = int(key[0])
    E = graph(key)
    ret = []
    for j in range(k):
        for sign in (1,-1):
            p = [(j+sign*i)%k for i in range(k)]+[5]*(6-k)
            if all(edge(p[a],p[b]) in E for a,b in E):
                ret.append(tuple(p[:k]))
    return ret


def winning(m):
    return tuple((i+1)*m//5-i*m//5 for i in range(5))


def cases(m,key):
    k = int(key[0])
    for a in combinations_with_replacement(range(m+1),k-1):
        w = tuple(b-c for c,b in zip((0,)+a,a+(m,)))
        if any(w>tuple(w[i] for i in p) for p in symmetries(key)):
            continue
        if key!="50" or w!=winning(m):
            yield w


def mass(polys,key,mark=None):
    check(len(polys)==6,"body count")
    b = [root_area(poly) for poly in polys]
    check(mark is None or mark in graph(key),"missing mark")
    for i,j in graph(key):
        cap = N//2 if (i,j)==mark else N
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=cap*cap,"body distance")
    return sum(b),max(b)+1


@cache
def size(m):
    return root((PI if m==16 else PI*scale(m)[1])/6)


def credit(m,amount,mode):
    s,b = amount
    if mode in ("arms","links"):
        check(10*b<=19*N,"marked body too large")
        return 2*size(m)*s/N + val(".42" if mode=="arms" else ".46")
    rows = BIG if mode=="large" else BASE
    return min((2*size(m)*(1000*s-d*b)/(1000*N)+val(j)/10000 for d,j in rows),
               key=lambda v:v.lo)


def supports(m,polys):
    # Only integer upper endpoints of the support functions are needed.
    return [[max(max(x*c.lo,x*c.hi)+max(y*s.lo,y*s.hi) for x,y in q) for q in polys]
            for c,s in (unit(Q(j,m)) for j in range(m))]


@cache
def side(m):
    return 2*tan(PI/m)/N


def wall(m,w,sup):
    # Count a run on both end sides even at a zero gap or a full circuit.
    rows = [None]*m
    j = 0
    for i,g in enumerate(w):
        for z in range(j,j+g+1):
            t = z%m
            u = sup[t][i]
            if rows[t] is None or u>rows[t]:
                rows[t] = u
        j += g
    h = sum(rows)
    return I(h,h)*side(m)


def discrete(data):
    check(set(data)==set(EXTRA),"contact classes")
    for key,(polys,numbers) in data.items():
        amounts = [mass(q,key) for q in polys]
        used = set()
        worst = val(10)
        count = 0
        check(set(numbers)==set(map(str,range(7,16))),"discrete range")
        for m in range(7,16):
            T = cutoff(m)
            table = {}
            indices = numbers[str(m)]
            tuples = list(cases(m,key))
            check(len(tuples)==len(indices),"discrete coverage")
            for w,i in zip(tuples,indices):
                check(type(i) is int and 0<=i<len(polys),"witness index")
                if i not in table:
                    table[i] = credit(m,amounts[i],key),supports(m,polys[i])
                C,S = table[i]
                v = C-wall(m,w,S)-T
                check(larger(v,".000060"),f"discrete {m} {key} {w} {digits(v)}")
                worst = min(worst,v,key=lambda x:x.lo)
                used.add(i)
                count += 1
        check(len(used)==len(polys),"unused witness")
        print(key,count,"placements",len(used),"witnesses, slack",digits(worst,9),flush=True)


def wheels(data):
    check(set(data)==set(map(str,range(7,16))),"wheel range")
    for key,(w,start,bodies) in data.items():
        m = int(key)
        check(tuple(w)==winning(m) and len(start)==15 and len(bodies)==11,"special wheel")
        check(all(tuple(w)<=tuple(w[i] for i in p) for p in symmetries("50")),"wheel order")
        slacks = []
        for q,mark in zip(bodies,[None]+MARKS):
            mode = "large" if mark is None else "links" if 5 in mark else "arms"
            C = credit(m,mass(q,"50",mark),mode)
            slacks.append(C-wall(m,w,supports(m,q))-cutoff(m))
        v = min(slacks,key=lambda x:x.lo)
        check(larger(v,".014"),f"wheel {m} {digits(v)}")
        print(m,"wheel slack",digits(v,9),flush=True)


def continuous(bounds,polys,key,mode):
    mark = {"arms":(0,4),"links":(0,5)}.get(mode)
    C = credit(16,mass(polys,key,mark),mode)
    ranges = [(0,0)]+list(zip(bounds[::2],bounds[1::2]))
    k = len(ranges)
    margin = Q(1,32)+Q(1,10**8)
    rad = val(1)/unit(Q(1,32))[0]
    starts,ends = [],[]
    cost = val(0)
    for i,(l,r) in enumerate(ranges):
        a = Q(l,G)-margin
        b = Q(ranges[(i+1)%k][1],G)+(i==k-1)+margin
        check(a<b,"normal arc order")
        start,end,d = arc(polys[i],a,b)
        starts.append(start)
        ends.append(end)
        cost += rad*d
    for i,(l,r) in enumerate(ranges):
        x,y = (v-u for v,u in zip(ends[i-1],starts[i]))
        h = max(dot(p,(-y,x)).hi for p in sector(l,r,16))
        cost += I(h,h)
    return C-cost/N-cutoff(16)


def cover(mode,data):
    records = {tuple(u):q for u,q in data}
    check(len(records)==len(data),"duplicate boxes")
    key = mode if mode in EXTRA else "50"
    k = int(key[0])
    if mode=="large":
        sym = [(0,j) for j in range(1,5)]+[(1,4)]
    elif mode=="arms":
        sym = [(0,4)]
    elif mode in ("gaps","links"):
        sym = [(1,4)]
    else:
        sym = []
        for p in symmetries(key):
            if p!=tuple(range(k)):
                j = next(i for i,t in enumerate(p) if i!=t)
                sym.append((j,p[j]))
    worst = val(10)
    def step(bounds):
        nonlocal worst
        q = [(0,0)]+list(zip(bounds[::2],bounds[1::2]))+[(G,G)]
        if any(q[i][0]>q[j][1] for j in range(k) for i in range(j)):
            return
        gaps = [(b-c,d-a) for (a,c),(b,d) in zip(q,q[1:])]
        if any(gaps[i][0]>gaps[j][1] for i,j in sym):
            return
        if mode=="gaps" and 100*gaps[0][0]>=12*G and 200*gaps[0][1]<=69*G:
            return
        if mode in ("large","arms","links"):
            if any(200*a>69*G or 100*b<12*G for a,b in gaps):
                return
        if bounds in records:
            score = continuous(bounds,records.pop(bounds),key,mode)
            check(larger(score,".0001"),f"angular {mode} {bounds} {digits(score)}")
            worst = min(worst,score,key=lambda v:v.lo)
            return
        widths = [b-a for a,b in q[1:-1]]
        check(max(widths)>1,"uncovered angle box")
        i = 2*widths.index(max(widths))
        j = (bounds[i]+bounds[i+1])//2
        step(bounds[:i+1]+(j,)+bounds[i+2:])
        step(bounds[:i]+(j,)+bounds[i+1:])
    step((0,G)*(k-1))
    check(not records,"unused angular records")
    print(mode,len(data),"angular boxes, slack",digits(worst,9),flush=True)


def read(name):
    return json.loads(Path(__file__).with_name("six-"+name+".json").read_text())


def main():
    scalar()
    profile()
    repeated()
    wheels(read("wheels"))
    discrete(read("discrete"))
    data = read("continuous")
    check(set(data)==(set(EXTRA)-{"50"})|{"gaps","large","arms","links"},"angular range")
    for name,rows in data.items():
        cover(name,rows)


if __name__=="__main__":
    main()
