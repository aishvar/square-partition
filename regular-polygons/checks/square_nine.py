#!/usr/bin/env python3
"""Nine equal areas in a square. Check the reduction to three contact diagrams.

Use small_cells.py for the starting component estimate. This program regenerates
the wall data and graph completions, and checks the proposed support polygons.
Run square_nine_local.py for the comparisons between the three remaining diagrams.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

from four_common import PI, Q, R, check, digits, larger, smaller, val
from five_interior import root
from graphs import DIRECTIONS, N, root_area
from regular_wall import C as H_HALF, R as H_GRID
from eight_graphs import (change, contacts, compositions, cycle, edge, graphs,
                          orbits, permutations_of_boundary, relabel, single)
from triangle_seven import blocks, dihedral, normalize, subsets
from shifted import endpoint_test, rot, scale


V = tuple(range(9))
RIM = cycle(tuple(range(8)))
B, W, C = root(PI), root(2*PI), 2*root(PI)
T, U, RAD = val("11.70289"), Q(".136"), val("1.5")
TOP = {i:6 for i in (84,86,88)}  # thousandths
PRICE = {i:(-240,240) for i in TOP}
WORD = {i:(0,1)*4 for i in TOP}
CAP = {84:(75,79,79,75,74,62,62,74,47,37,67,37,67,76,50,76),
       86:(80,80,75,72,72,72,72,75,48,48,69,65,43,80,43,65),
       88:(77,75,75,77,77,75,75,77,33,66,66,44,33,66,66,44)}
MISSING = {84:((0,2),(0,6),(2,4)),86:((3,8),(5,8)),88:((3,8),(7,8))}
NORMAL = tuple((val(x),val(y)) for x,y in DIRECTIONS)
WALL = contacts(4,WORD[86],range(8))


def graph(i):
    return orbits(8,9)[i][0]


def scalars():
    check(H_HALF**4<12*H_GRID**4,"hexagon constant")
    check(smaller(val(".896")*12+2*T-18*val(Q(H_HALF,H_GRID))+val(".16"),
                  Q("6.0775")*U),"component budget")
    check(larger(B*(1+root(1-U)),C*root(U)),"wall charges")
    check(larger(5*C+4*B,2*T) and larger(4*C+4*B+W,2*T),"wall count")
    check(larger(PI*(3-U),Q("2.999")**2) and smaller(PI*(2+U),9),"profile")
    for m in (Q(0),U):
        a,b,c = B*root(1-m),B*root(2-m),val("2.999")
        d = 1-root(1-m)
        check(larger(a+b,W) and larger(b+b,a+B) and larger(c,b),"gap costs")
        estimates = (a+B+c+4*B+4*W-W*d,3*(a+b)+4*B+2*W-W*d,
                     a+2*b+c+4*B+3*W-W*d,2*(a+b)+4*B+2*W+C-C*d,
                     a+b+4*B+W+3*C-C*d)
        for value in estimates:
            check(larger(value+2*B*root(m)/9,2*T+val(".09")),"separation test")
    for i in TOP:
        lo,hi = PRICE[i]
        check(larger(RAD*B/2,Q(hi-lo,100)*root(Q(TOP[i],1000))+val(".9")),
              "price allowance")


@cache
def diagram(i):
    """Rim labels counterclockwise, label 8 at the center.
    Each link crosses l -> r from its right side to its left side.
    """
    e = graph(i)
    faces = tuple(g for g in combinations(V,3) if set(combinations(g,2))<=set(e))
    check(len(faces)==8,"triangular faces")
    def positive(a,b,c):
        if c==8:
            check((b-a)%8!=4,"diameter")
            return (b-a)%8<4
        if b==8:
            return positive(c,a,b)
        return (b-a)%8<(c-a)%8
    def ends(a,b):
        return sorted((positive(a,b,c),j) for j,t in enumerate(faces)
                      if a in t and b in t for c in t if c not in (a,b))
    arms,links = [],[]
    for a in range(8):
        pair = ends((a-1)%8,a)
        check(len(pair)==1 and pair[0][0],"arm triangle")
        arms.append(pair[0][1])
    for l,r in e:
        if (l,r) not in RIM:
            q = ends(l,r)
            check([t[0] for t in q]==[False,True],"link direction")
            links.append((q[0][1],q[1][1],l,r))
    check(len(CAP[i])==len(e)==len(arms)+len(links),"path count")
    normal = [NORMAL[sum(WORD[i][:j])%4] for j in range(8)]
    basis = [[] for _ in faces]
    for a,u in zip(arms,normal):
        basis[a].append(u)
    for pair in basis:
        if not pair:
            pair.append(NORMAL[0])
        if len(pair)==1:
            pair.append(rot(pair[0]))
        check(len(pair)==2,"basis size")
    return normal,arms,links,basis


def special():
    for i in TOP:
        yield i,set(graph(i))
        for h in MISSING[i]:
            yield i,set(graph(i))-{h}


def deletions():
    good = {g for i in TOP for g,w in relabel(8,i,WORD[i],9) if w==WORD[i]}
    other = [set(g) for g in graphs(8,9) if g not in good]
    for i in TOP:
        e = set(graph(i))
        options = {d for d in subsets(e-RIM) if not any(e-set(d)<=g for g in other)}
        check(options=={()}|{(h,) for h in MISSING[i]},"surviving deletions")
        diagram(i)


def assignments():
    # With these four specific side sets the nine wall incidences are distinct.
    target = tuple(sum(1<<j for j,g in enumerate(WALL) if i in g) for i in V)
    check(len(set(target))==9,"distinct wall roles")
    allowed = {change(e,p) for _,e in special() for p in permutations_of_boundary(8,9)
               if p[0]%2==0}
    check(len(allowed)==22,"special orientations")
    def raised(w,e):
        if sorted(w)!=sorted(target):
            return False
        return change(e,tuple(target.index(t) for t in w)) in allowed
    maxima,counts = Counter(),Counter()
    for _,e in special():
        for i in V:
            neighbors = {a+b-i for a,b in e if i in (a,b)}
            for others in subsets(neighbors):
                if len(others)<2:
                    continue
                A = (i,)+others
                for removed in subsets(others):
                    fixed = e-{edge(i,j) for j in removed}
                    for touch in subsets(j for j,g in enumerate(WALL) if i in g):
                        for lost in subsets(touch):
                            w = list(target)
                            w[i] -= sum(1<<j for j in lost)
                            h = 0
                            for a in A:
                                y = w[:]
                                y[a] |= sum(1<<j for j in touch)
                                g = fixed|{edge(a,j) for j in A if j!=a}
                                h += int(raised(y,g))
                            s,k = len(touch),len(A)
                            check(h and (Q(h,2)+Q(k-h,9))**2<=(4,2,1)[s],"rate sum")
                            maxima[s,k] = max(maxima[s,k],h)
                            counts[s] += 1
    check(tuple(counts[i] for i in range(3))==(7380,8888,1408),"conditional census")
    print("Raised rates",sorted(maxima.items()),"trials",dict(counts),flush=True)



def words():
    # A single repeated label, or two repeats each cutting off a singleton.
    seen = set()
    for k in range(7,10):
        pool = []
        for h in range(2,k):
            w = list(range(k))
            w.insert(h,0)
            pool.append(w)
        if k==9:
            for j in range(3,k):
                w = [0,1,0]+list(range(2,k))
                w.insert(j+2,w[j])
                pool.append(w)
        for v in pool:
            w = min(normalize(v[i] for i in p) for p in dihedral(len(v)))
            if w not in seen:
                seen.add(w)
                yield w


def positions(w):
    G = [p for p in dihedral(len(w)) if normalize(w[j] for j in p)==w]
    for z in compositions(4,len(w)):
        if all(tuple(z[j] for j in p)>=z for p in G):
            yield z,contacts(4,z,w)



def components(parts):
    """Other labels after removal of i from the union of complete blocks."""
    g = [set() for _ in V]
    for w,t in parts:
        for i in w+t:
            g[i].update(w+t)
    check(all(i in g[i] for i in V),"missing vertex")
    answer = []
    for i in V:
        todo = set(V)-{i}
        groups = []
        while todo:
            u = {min(todo)}
            while (v:=set.union(*(g[j] for j in u))-{i})!=u:
                u = v
            todo -= u
            groups.append(tuple(sorted(u)))
        answer.append(tuple(groups) if len(groups)>1 else ((i,),))
    return tuple(answer)


@cache
def cut_term(size,rate,sign):
    z = size+sign*U
    if size>1:
        return min((B*root(min(z,9-z))).lo,3*R)
    return ((B,W,C)[rate]*root(z)).lo


@cache
def cut_bound(terms):
    worst = sum(cut_term(len(g),v,0) for g,v in terms)
    for i,j in permutations(V,2):
        z = (2*B*root(U)/9).lo
        for g,v in terms:
            z += cut_term(len(g),v,(i in g)-(j in g))
        worst = min(worst,z)
    return worst-(2*T).hi


def products(parts):
    for row in product(*(graphs(len(w),len(w+t)) for w,t in parts)):
        yield tuple(sorted(h for e,(w,t) in zip(row,parts) for h in change(e,w+t)))


def rates(f):
    return tuple(2-min(2,sum(i in side for side in f)) for i in V)


def supporter(body):
    # A witness can be used for several graphs. Check each required distance
    # on its first occurrence. All other quantities are independent of the graph.
    @cache
    def data(j):
        polys = body(j)
        check(len(polys)==9,"nine polygons")
        b = [root_area(q) for q in polys]
        h = tuple(tuple(max(a*x+c*y for x,y in q) for q in polys) for a,c in DIRECTIONS)
        return h,sum(b),max(b)+1,min(b)
    @cache
    def distance(j,i,l,discount):
        q = body(j)
        check(type(discount) is int and 0<=discount<=100,"discount")
        r = (discount*N//100)**2
        for x,y in q[i]:
            for u,v in q[l]:
                check((x-u)**2+(y-v)**2<=r,"cross distance")
    @cache
    def gross(j,high,bottom,top):
        h,s,b,l = data(j)
        rate = B/(2 if high else 9)
        def net(x):
            z = Q(x,1000)
            loss = b*(1-root(1-z))-l*(root(1+z)-1)
            return 2*(s-loss)/N+rate*root(z)-T
        return min(net(bottom).lo,net(top).lo),h
    def margin(j,f,e,high=False,bottom=0,top=136,mark=None,lam=100,cap=0):
        v,h = gross(j,high,bottom,top)
        check(mark is None and cap==0 or mark in e,"path index")
        for i,l in e:
            distance(j,i,l,lam if (i,l)==mark else 100)
        cost = sum(max(row[i] for i in g) for row,g in zip(h,f,strict=True))
        return v-3*cost*(R//N)+(RAD*Q((100-lam)*cap,10000)).lo
    check(R%N==0 and N%100==0 and U==Q(136,1000),"scales")
    return margin


def ordinary(rows,margin):
    supplied = {(k,i,tuple(w)):j for k,i,w,j in rows}
    check(len(supplied)==len(rows),"duplicate single placement")
    least,stats = R,Counter()
    counts = ((19152,295,4074),(4620,178,33612),(1287,91,26722),(429,27,11835))
    for k,(total,classes,size) in enumerate(counts,6):
        check((len(graphs(k,9)),len(orbits(k,9)))==(total,classes),"disk census")
        for i,e,w,f in single(4,k,9):
            if larger(sum((B,W,C)[a] for a in rates(f)),2*T):
                stats["cost"] += 1
                continue
            stats[k] += 1
            if k==8 and w==WORD.get(i):
                stats["exception"] += 1
                continue
            v = margin(supplied.pop((k,i,w)),f,e)
            check(v>R*75//1000000,f"single {k} {i} {w}")
            least = min(least,v)
        check(stats[k]==size,"single census")
    check(not supplied and stats["exception"]==3,"single coverage")
    print("Single runs",dict(stats),"minimum excess in billionths",10**9*least//R,flush=True)


def repeated(rows,margin):
    supplied = {}
    for w,h,z,ids in rows:
        p = tuple((tuple(a),tuple(b)) for a,b in h)
        supplied[tuple(w),p,tuple(z)] = ids
    check(len(supplied)==len(rows),"duplicate split")
    stats = Counter()
    least,smallest = R,R
    for w in words():
        stats["words"] += 1
        placements = list(positions(w))
        for p in blocks(w,tuple(range(max(w)+1,9))):
            stats["splits"] += 1
            groups = components(p)
            for z,f in placements:
                stats["placements"] += 1
                r = rates(f)
                cut = cut_bound(tuple((g,r[g[0]] if len(g)==1 else 0)
                                      for parts in groups for g in parts))
                if cut>R//2000:
                    smallest = min(smallest,cut)
                    continue
                ids = supplied.pop((w,p,z))
                stats["remaining"] += 1
                check(ids,"empty split record")
                for j,e in zip(ids,products(p),strict=True):
                    v = margin(j,f,e)
                    check(v>R*13//10**5,f"repeat {w} {z}")
                    least = min(least,v)
                    stats["tests"] += 1
    check(not supplied and tuple(stats[k] for k in
          ("words","splits","placements","remaining","tests"))==
          (13,25,6123,646,78066),"repeated cover")
    check(smallest>R*64//1000,"reported cut margin")
    print("Repeated runs",dict(stats),"minimum cut and support excesses in billionths",
          10**9*smallest//R,10**9*least//R,flush=True)


def paths(rows,margin):
    check(set(rows)==set(map(str,TOP)),"diagram list")
    least = {}
    for i,top in TOP.items():
        _,arms,links,_ = diagram(i)
        e = [edge(j,(j-1)%8) for j in range(8)]+[edge(l,r) for _,_,l,r in links]
        check(set(e)==set(graph(i)) and len(e)==len(set(e)),"path order")
        for j,(a,lam,h) in zip(range(-1,len(e)),rows[str(i)],strict=True):
            check(j==a,"marked index")
            if j<0:
                key = "mass"
                v = margin(h,WALL,e,True,top)
            else:
                key = "length"
                check(lam<100,"positive discount")
                v = margin(h,WALL,e,True,0,top,e[j],lam,CAP[i][j])
            check(v>(R*8//1000 if j<0 else R*15//10000),f"marked bound {i} {j}")
            least[key] = min(least.get(key,v),v)
    print("Path and mass excesses in billionths",{k:10**9*v//R for k,v in least.items()},flush=True)



def bounds(rows,i,body=None):
    normal,arms,links,basis = diagram(i)
    it = iter(rows[str(i)])
    out = []
    least = val(1)
    for j,pair in enumerate(basis):
        for n in pair:
            ends = []
            for sign in (-1,1):
                u,lim,c,z,h = next(it)
                check(type(u) is int,"coordinate endpoint")
                ends.append(Q(u,100))
                if body is not None:
                    goal = [(0,0)]*len(basis)
                    goal[j] = scale(sign,n)
                    v = endpoint_test(4,WORD[i],normal,arms,links,goal,-sign*ends[-1],
                                      (lim,c,z,body(h)),B/2,TOP[i],T/RAD,9)
                    least = min(least,v,key=lambda t:t.lo)
            check(ends[0]<ends[1],"position bounds")
            out.append(tuple(ends))
    check(next(it,None) is None,"extra coordinate")
    return out,least


def inputs():
    return json.loads(Path(__file__).with_name("square-nine.json").read_text())


def main():
    scalars()
    deletions()
    one,many,marks,coordinates,bodies = inputs()
    seen = set()
    def body(i):
        check(type(i) is int and 0<=i<len(bodies),"body address")
        seen.add(i)
        return bodies[i]
    check(set(coordinates)==set(map(str,TOP)),"position lists")
    margin = supporter(body)
    paths(marks,margin)
    low = min((bounds(coordinates,i,body)[1] for i in TOP),key=lambda v:v.lo)
    check(larger(low,".0007"),"position slack")
    print("Position bounds",sum(map(len,coordinates.values())),digits(low,10),flush=True)
    assignments()
    ordinary(one,margin)
    repeated(many,margin)
    check(len(seen)==len(bodies),"unused polygons")
    print(len(bodies),"lists checked.")


if __name__=="__main__":
    main()

