#!/usr/bin/env python3
"""Graph, fragmentation, saving and cut certificates for eight regions, m >= 5."""
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
import json

from four_common import Q, R, PI, check, larger, smaller, scale, square, tan, val
from eight_graphs import change, graphs, orbits
from seven_graphs import nodes

# The last column is uniform for all m >= 16. The area is eight.
LIMITS = (104014,104264,102207,105122,105453,105566,105649,105712,105701,105131,105801,106080)
RATES = (1940,2046,2118,2170,2210,2241,2267,2288,2305,2320,2333,2330)
ALL = set(range(8))
C = 2*PI.sqrt()
REPEATED = ((5,1,17),(5,1,34),(6,1,34),(5,2,8))


def read(key):
    return json.loads(Path(__file__).with_name("eight-"+key+".json").read_text())


def cutoff(m):
    return val(LIMITS[min(m,16)-5])/10000


def outside(m):
    """Return a cap on discarded area in thousandths."""
    return {5:181,6:170,7:71}.get(m,185)


def B(m):
    return val(RATES[min(m,16)-5])/1000


def wheel(m):
    return B(m)/3


def degree(e,missing):
    return max(sum(i in f for f in e) for i in ALL-set(missing))


@cache
def rate(m,D):
    return max(B(m)/val(50).sqrt(),min(B(m)/(D+1),C/8,key=lambda x:x.lo),key=lambda x:x.lo)


@cache
def size(m):
    """Multiply lengths by this to get inradius one, or area pi in the tail."""
    return (PI*(scale(m)[1] if m<16 else 1)/8).sqrt()


@cache
def profile(m,z):
    """A lower bound on relative perimeter at area z/1000."""
    check(0<z<=4000,"profile domain")
    a = (Q(1,2)-Q(z,8000))*PI
    x,b = scale(m)
    if m<16:
        values = [] if m%2 else [val(1)/b]
        for j in range(1,(m+1)//2):
            v = PI/2-j*x
            values.append(v/tan(v)/b+v*(v-a))
        f = min(values,key=lambda t:t.lo)
    else:
        vs,fs = nodes()
        f = min((u/b+v*(v-a) for v,u in zip(vs,fs)),key=lambda t:t.lo)-square(vs[1])/4
    return (32*f/PI).sqrt()


def scalars():
    for m in range(5,17):
        d = outside(m)
        U = val(d)/1000
        p = 16*(PI*scale(m)[1]/8).sqrt()
        L = cutoff(m)
        if m<7:
            knots = (710,710,410)
            budget = p*Q(".896")+2*L-16*val(12).sqrt().sqrt()+Q(".16")*(m-3)
        else:
            knots = (590,690,395)
            budget = p*Q(".925")+2*L-16*val(12).sqrt().sqrt()+Q(".10")
        def gain(x):
            pts = list(zip((0,160,500,750,1000),(0,*knots,0)))
            for (a,b),(c,f) in zip(pts,pts[1:]):
                if a<=x<=c:
                    return (b+Q((x-a)*(f-b),c-a))/1000
            raise ValueError("gain domain")
        check(smaller(budget,gain(d)+gain(1000-d)),"discarded area")
        I = profile(m,1000)
        T = B(m)
        check(larger(profile(m,d),T*U.sqrt()),"small cut")
        check(larger(T*(1+(1-U).sqrt()),C*U.sqrt()),"retained perimeter")
        check(larger(4*C+4*I,2*L),"four interior labels")
        W = wheel(m)
        check(larger(T/2,W) and larger(W,C/8) and larger(C,4*W),"conditional rates")
        check(larger(T,C/2) and larger(T,W+2*C/8+T/7),"wall rate sum")
        for k in range(5,9):
            check(larger(C,W+(k-1)*rate(m,k-1)),"interior rate sum")
        width = val({5:"2.10",6:"2.40",16:"2.82"}.get(m,"2.60"))
        a = size(m)
        check(larger(a*(W-width*a*U.sqrt()),".002"),"wheel price budget")
        if m==16:
            check(larger(a*(W-width*a*U.sqrt()),".010"),"tail budget")
        if m in (5,6):
            # The remaining repeated cases have exactly one interior label.
            A,H,K = [profile(m,1000*i-d) for i in (1,2,3)]
            loss = C*(1-(1-U).sqrt())
            check(larger(2*A+K+6*I+C-loss,2*L) and
                  larger(2*(A+H)+5*I+C-loss,2*L),"at most one repeated pair")


def complete(j,h,s):
    e = tuple(combinations(range(j+1),2))+tuple(combinations((0,)+tuple(range(j+1,8)),2))
    missing = tuple(range(j+1-s,j+1))+tuple(range(8-h+s,8))
    return e,missing


def repeated(j,h,s):
    """Two disk completions at a separator, orientations chosen independently."""
    def group(t,u,off):
        k = t+1-u
        labels = (0,)+tuple(range(off,off+t))
        check(k>=2,"nonempty wall group")
        for e in graphs(k,t+1):
            if all(change(e,(0,)+tuple(range(k-1,0,-1))+p)>=e for p in permutations(range(k,t+1))):
                yield change(e,labels),labels[k:]
    for (a,u),(b,v) in product(group(j,s,1),group(7-j,h-s,j+1)):
        yield tuple(sorted(a+b)),u+v


@cache
def cost(m,z,interior):
    x = 2*(PI*z/1000).sqrt() if interior else profile(m,min(z,8000-z))
    return x.lo*10**8//R


def test(e,missing,sides,terms):
    rows = [(set(map(int,name)),n) for name,n in terms]
    check(all(S and S<ALL and type(n) is int and n>0 for S,n in rows),"cut data")
    for i,j in e:
        check(sum(n for S,n in rows if (i in S)!=(j in S))<=2000000,"edge load")
    D = degree(e,missing)
    worst = 10**18
    for m in sides:
        for d in (0,outside(m)):
            J = rate(m,D)*(val(d)/1000).sqrt()
            base = (2*(J-cutoff(m))).lo*10**14//R
            for i,j in permutations(range(8),2):
                total = base
                for S,n in rows:
                    z = 1000*len(S)+d*((i in S)-(j in S))
                    if ALL-S<=set(missing):
                        total += n*cost(m,8000-z,True)
                    else:
                        total += n*cost(m,z,S<=set(missing))
                worst = min(worst,total)
                if not d:
                    break
    check(worst>4*10**11,f"cut margin {sides} {e} {worst}")
    return worst


def verify():
    scalars()
    data = read("cuts")
    margins = []
    def cover(key,e,missing,sides):
        left = set(sides)
        for ms,row in data.pop(key,[]):
            check(ms and set(ms)<=left and len(set(ms))==len(ms),"cut sides")
            left.difference_update(ms)
            margins.append(test(e,missing,ms,row))
        return sorted(left)
    sides = range(5,17)
    left = {}
    for k,classes,number in ((5,69,3570),(6,53,1008),(7,28,330),(8,12,132)):
        check(len(orbits(k))==classes and len(graphs(k,8))==number,"single-run census")
        for i,(e,_) in enumerate(orbits(k)):
            key = f"{k}-{i}"
            ms = cover(key,e,tuple(range(k,8)),sides)
            if ms:
                left[key] = ms
    repeats = []
    for h in range(4):
        for j in range(1,4):
            for s in range(h+1):
                if s>=j or h-s>=7-j:
                    continue
                key = f"R{j}{h}{s}"
                ms = cover(key,*complete(j,h,s),sides)
                if not ms:
                    continue
                check(h<=1,"at most one interior label")
                for i,(e,miss) in enumerate(repeated(j,h,s)):
                    for m in cover(key+"-"+str(i),e,miss,ms):
                        repeats.append((m,j,h,s,i))
    check(not data and sorted(repeats)==sorted((m,j,1,0,i) for m,j,i in REPEATED),
          "remaining repetitions")
    check(len(margins)==282 and sum(map(len,left.values()))==182,"cut counts")
    print("282 cut tests. Minimum margin in twice length, units 1e-9",min(margins)//10**5,
          flush=True)
    return left


if __name__=="__main__":
    print(verify())

