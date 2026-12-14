#!/usr/bin/env python3
"""The cut, component and graph tests for seven regions, m >= 7."""
from functools import cache
from itertools import combinations, permutations, product

from four_common import (Q, PI, R, val, scale, square, tan, check, larger, smaller)
from five_interior import root
from seven_finite import cutoff

# Total surplus d is in units of one target area. Credits are in lengths
# at inradius one. Entries are 100d and 10000J.
GENERAL = ((0,0),(52,1730),(68,2370))
DEGREE = ((0,0),(50,2077),(68,3323))
WHEEL = ((0,0),(8,958),(50,2396),(68,3834))


def edge(i,j):
    return (min(i,j),max(i,j))


def cycle(k):
    return {edge(i,(i+1)%k) for i in range(k)}


def permutations_of_boundary(k,n=7):
    for s in (1,-1):
        for a in range(k):
            for t in permutations(range(k,n)):
                yield tuple((a+s*i)%k for i in range(k))+t


def change(e,p):
    return tuple(sorted(edge(p[i],p[j]) for i,j in e))


@cache
def maximal(k,n):
    """Graph completion by inclusion, with at most two interior labels."""
    check(2<=k<=n<=7 and n-k<=2,"graph size")
    fixed = cycle(k)
    other = sorted(set(combinations(range(n),2))-fixed)
    forbidden = set()
    # Every path through zero, one or two interior vertices.
    paths = {}
    for i,j in combinations(range(k),2):
        paths[i,j] = []
        for r in range(n-k+1):
            for mids in permutations(range(k,n),r):
                v = (i,)+mids+(j,)
                paths[i,j].append((set(mids),frozenset(edge(a,b) for a,b in zip(v,v[1:]))))
    for a,b,c,d in combinations(range(k),4):
        for (s,P),(t,Q0) in product(paths[a,c],paths[b,d]):
            if not s.intersection(t):
                forbidden.add(P|Q0)
    # The exterior vertex and two interior vertices cannot have three
    # common neighbors, by nonplanarity of K_3,3.
    if n-k==2:
        for t in combinations(range(k),3):
            forbidden.add(frozenset((i,j) for i in t for j in (k,k+1)))
    bad = []
    for f in sorted(forbidden,key=len):
        if not any(s<=f for s in bad):
            bad.append(f)
    def legal(E):
        return not any(f<=E for f in bad)
    found = []
    def visit(i,E):
        if i==len(other):
            if all(e in E or not legal(E|{e}) for e in other):
                found.append(tuple(sorted(fixed|E)))
            return
        F = E|{other[i]}
        if legal(F):
            visit(i+1,F)
        visit(i+1,E)
    visit(0,set())
    return sorted(found)


@cache
def orbits(k):
    # Sort before taking the dihedral representatives. For six boundary
    # labels, put graphs with more spokes first.
    G = [e for e in maximal(k,7)
         if e==min(change(e,p) for p in permutations_of_boundary(k))]
    if k==6:
        G.sort(key=lambda e:(-sum(j==6 for i,j in e),e))
    return G


def graph(key):
    k,i = map(int,key.split("-"))
    return orbits(k)[i]


@cache
def symmetries(key):
    k = int(key[0])
    e = graph(key)
    return sorted({p[:k] for p in permutations_of_boundary(k) if change(e,p)==e})


def scalar():
    C = 2*PI/root(7)
    check(larger(C,"2.3748") and smaller(PI*scale(7)[1]/7,".482"),"scale")
    for m in range(7,17):
        a = PI*scale(m)[1]/7 if m<16 else PI/7
        check(smaller((7*a+cutoff(m))/root(PI*a)-7,".736"),"fragmentation")
    check(larger(3*root(".32")+root(".04")-1,".736"),"cap at .32")
    check(larger(root(2)+root(".18")+root(".82")-2,".736"),"two deficits")
    check(larger(root(3)+root(Q(1,75))+root(Q(74,75))-2,".736"),"three-piece cap")
    B = val("1.47")
    check(larger(B*(1+root(2)),2*root(PI*val(".482"))),"discarded components")
    check(larger(3*C+4*val("1.421"),2*cutoff(7)),"three missing labels")
    check(larger(C/7,".339") and larger(B/4,".339"),"wheel savings")
    check(larger(C/7,B/5),"degree credit")
    for rates in (GENERAL,DEGREE,WHEEL):
        for i,(k,j) in enumerate(rates):
            if not k:
                continue
            t = val(k)/100
            c = Q(j,10000)
            if rates==GENERAL:
                if k<=52:
                    check(larger(B/root(37)*root(t),c),"first saving")
                rate = B/7
                switch = 52
            else:
                rate = B/5 if rates==DEGREE else val(".339")
                switch = 50
                if k<=50:
                    check(larger(rate*root(t),c),"square root saving")
            if k>=switch:
                check(larger(rate*(root(".5")+root(t-val(".5"))),c),"split saving")
    check(larger(val(".339")-val("2.4")*val(".482")*root(".08"),".01"),"price allowance")
    check(larger(val(".339")*(1+root(".92")),2*root(".482")*val("1.6")*root(".08")),
          "marked test")
    check(smaller(val(".30")/PI,".096") and larger(5*val("2.3")/(12*PI),".305"),
          "normal gaps")


@cache
def nodes():
    K = 256
    vs = [i*PI/(2*K) for i in range(K+1)]
    fs = [val(1)]+[v/tan(v) for v in vs[1:-1]]+[val(0)]
    return vs,fs


@cache
def profile(m,z):
    """Lower integer millionths at z/100 area units. Row 16 covers the tail."""
    a = (Q(1,2)-Q(z,700))*PI
    if m<16:
        x,b = scale(m)
        values = [val(1)]
        for i in range(1,(m+1)//2):
            v = PI/2-i*x
            values.append(v/tan(v)+b*v*(v-a))
        lo = min(values,key=lambda t:t.lo)
    else:
        check(smaller(scale(16)[1],"1.0131"),"many sides")
        vs,fs = nodes()
        err = val("1.0131")*square(vs[1])/4
        lo = min((f+b*v*(v-a) for b in (val(1),val("1.0131"))
                  for v,f in zip(vs,fs)),key=lambda x:x.lo)-err
    return 2*root(lo).lo*10**6//R


@cache
def cut_value(m,z,inside):
    if not inside:
        return profile(m,min(z,700-z))
    a = (scale(m)[1]*PI if m<16 else PI)/7
    return 2*root(PI*a*z/100).lo*10**6//R


def cut_bound(e,missing,rows,sides):
    cuts = [set(map(int,r)) for r in rows.split()]
    check(all(1<=len(S)<=3 and S<=set(range(7)) for S in cuts),"cut size")
    for i,j in e:
        check(sum((i in S)!=(j in S) for S in cuts)<=2,"cut load")
    rates = DEGREE if all(sum(i in z for z in e)<=4 for i in set(range(7))-missing) else GENERAL
    worst = 10**8
    for m in sides:
        cost = int((cutoff(m).hi*2*10**6+R-1)//R)
        for d,j in rates:
            for i,l in permutations(range(7),2):
                total = 200*j
                for S in cuts:
                    z = 100*len(S)+d*((l in S)-(i in S))
                    total += cut_value(m,z,S<=missing)
                worst = min(worst,total-cost)
                if not d:
                    break
    check(worst>0,f"cut test {e} {rows} {worst}")
    return worst


def groups(j,off,inside):
    k = j+1-inside
    v = (0,)+tuple(range(off,off+j))
    for e in maximal(k,j+1):
        if change(e,(0,)+tuple(range(k-1,0,-1))+tuple(range(k,j+1)))<e:
            continue
        yield change(e,v)


def preliminary():
    scalar()
    sides = range(7,17)
    for m in sides:
        check(profile(m,50)**2*2>1470000**2 and profile(m,100)>1421000,
              "relative profile")
    for k,count,r in ((5,210,14),(6,84,11),(7,42,4)):
        check(len(maximal(k,7))==count and len(orbits(k))==r,"families")
    W = cycle(6)|{(i,6) for i in range(6)}
    check(set(graph("6-0"))==W,"wheel graph")
    for i in range(6):
        H = (W-{(i,6)})|{edge((i-1)%6,(i+1)%6)}
        check(tuple(sorted(H)) in maximal(6,7),"proper wheel")
    check(all(sum(i in z for z in graph("6-1"))<=4 for i in range(6)),"degree row")
    slacks = []
    used = set()
    for j,inside in ((1,0),(2,0),(3,0),(1,1)):
        for a,b in product(groups(j,1,0),groups(6-j,j+1,inside)):
            e = tuple(sorted(a+b))
            key = " ".join(str(i)+str(h) for i,h in e)
            used.add(key)
            slacks.append(cut_bound(e,{6} if inside else set(),REPEAT[key],sides))
    check(set(REPEAT)==used,"split rows")
    # With a missing label and both groups nontrivial, or with two
    # missing labels, a full graph inside each group suffices.
    for j in (1,2,3):
        e = list(combinations(range(j+1),2))+list(combinations([0]+list(range(j+1,7)),2))
        for l in (1,2):
            if j==1 and l==1:
                continue
            for h in combinations(range(1,7),l):
                rows = "1 2 3 4 5 6 "+("1 01","12 012","123 456")[j-1]
                slacks.append(cut_bound(e,set(h),rows,sides))
    check(min(slacks)>83000,"repeated cut margin")
    print("Repeated contacts ruled out. Minimum excess in millionths of twice the length",min(slacks))
    slacks = []
    for key,rows in SIMPLE.items():
        k,i = map(int,key.split("-"))
        slacks.append(cut_bound(graph(key),set(range(k,7)),rows,
                                sides if k==5 and i<8 else [16]))
    check(set(SIMPLE)=={f"5-{i}" for i in range(12)}|{f"6-{i}" for i in (4,7,8,9,10)},
          "simple rows")
    check(min(slacks)>14000,"ordinary cut margin")
    print("336 maximal graphs, 29 symmetry classes. Minimum ordinary cut excess",min(slacks))



REPEAT = {'01 02 03 04 05 06 23 34 45 56': '1 1 2 6 23 34 45 56',
    '01 02 03 04 06 23 34 45 46 56': '1 1 2 5 23 56 345 456',
    '01 02 03 05 06 23 34 35 45 56': '1 1 2 4 6 234 345 456',
    '01 02 03 06 23 34 35 36 45 56': '1 1 2 4 45 56 012 016',
    '01 02 03 06 23 34 36 45 46 56': '1 1 2 5 45 012 234 456',
    '01 02 04 06 23 24 34 45 46 56': '1 1 3 5 23 56 012 016',
    '01 02 06 23 24 25 26 34 45 56': '1 1 3 01 34 45 56 016',
    '01 02 06 23 24 26 34 45 46 56': '1 1 3 5 01 234 345 456',
    '01 02 06 23 25 26 34 35 45 56': '1 1 4 01 34 016 345 456',
    '01 02 03 04 05 06 12 34 45 56': '1 2 3 6 12 34 45 56',
    '01 02 03 04 06 12 34 45 46 56': '1 2 3 5 12 56 345 456',
    '01 02 03 06 12 34 35 36 45 56': '1 2 4 12 45 56 012 345',
    '01 02 03 04 05 06 12 23 45 56': '1 3 4 6 12 23 45 56',
    '01 02 03 04 06 12 23 45 46 56': '1 3 5 12 23 45 56 456',
    '01 03 04 05 06 12 13 23 45 56': '2 4 6 12 23 45 56 123',
    '01 03 04 06 12 13 23 45 46 56': '2 5 12 23 45 56 123 456',
    '01 02 03 04 05 06 23 26 34 36 45': '1 1 2 5 6 34 45 236',
    '01 02 03 04 05 06 23 34 36 45 46': '1 1 2 5 6 23 45 346',
    '01 02 03 05 06 23 26 34 35 36 45': '1 1 2 4 6 45 015 345',
    '01 02 03 05 06 23 34 35 36 45 56': '1 1 2 4 6 45 012 234',
    '01 02 03 05 06 23 34 36 45 46 56': '1 1 2 4 5 6 23 012',
    '01 02 03 05 23 34 35 36 45 46 56': '1 1 2 4 6 012 015 456',
    '01 02 05 06 23 24 25 26 34 45 56': '1 1 3 6 01 34 45 234',
    '01 02 05 06 23 24 26 34 45 46 56': '1 1 3 5 6 01 23 34',
    '01 02 05 06 23 26 34 36 45 46 56': '1 1 2 3 4 5 6 01',
    '01 02 05 23 24 25 26 34 36 45 46': '1 1 3 6 01 45 015 346',
    '01 02 05 23 24 25 26 34 45 46 56': '1 1 3 6 01 34 015 456',
    '01 02 05 23 25 26 34 36 45 46 56': '1 1 3 4 6 01 012 015'}
SIMPLE = {'5-0': '1 4 5 6 23 34 034',
    '5-1': '1 4 5 6 34 125 236',
    '5-2': '1 4 5 6 23 34 034',
    '5-3': '1 4 5 6 23 125 346',
    '5-4': '1 4 5 6 12 34 014',
    '5-5': '1 4 5 6 23 34 034',
    '5-6': '1 4 5 6 12 34 014',
    '5-7': '1 3 4 5 6 015 125',
    '5-8': '1 3 4 5 6 01 12',
    '5-9': '1 3 4 5 6 01 12',
    '5-10': '1 3 4 5 6 01 12',
    '5-11': '1 3 4 5 6 01 12',
    '6-4': '1 4 6 01 12 34 45',
    '6-7': '1 4 6 45 126 234 345',
    '6-8': '1 4 6 12 45 015 345',
    '6-9': '1 3 5 6 045 234 345',
    '6-10': '1 3 5 6 015 123 345'}

if __name__=="__main__":
    preliminary()
