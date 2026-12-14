#!/usr/bin/env python3
"""Nine equal areas in an equilateral triangle. Check the contact reduction.

Run triangle_corners.py for the component bound and triangle_nine_local.py
for the final three comparisons. Only proposed polygon data, coordinate
limits and path discounts are supplied. We regenerate the contact lists.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

from four_common import PI, Q, I, R, check, digits, larger, smaller, val
from graphs import N, root_area
from six_reduction import supports, side
from eight_graphs import (change, contacts, compositions, cycle, edge, graphs,
                          orbits, relabel, single)
from triangle_seven import (subsets, normalize, dihedral, positions, blocks)
from shifted import endpoint_test, rot, scale
from five_interior import root
from regular_wall import C as H_HALF, R as H_GRID

V = tuple(range(9))
S3 = root(3)
RAD = root(S3)
B, W, C = root(2*PI/3), root(2*PI), 2*root(PI)
T, U = val("11.26012"), Q(".171")
# Rates in units of 1/180. The two baseline rates are 1/9 and 1/6.
LOW, BASE = 20, 30
WORD = {i:tuple(map(int,w)) for i,w in
        ((85,"01001001"),(87,"01001001"),(13,"010010010"))}
TOP = {85:34,87:35,13:1}
RATE = {85:90,87:75,13:72}
MISSING = {85:((0,2),(0,6)),87:((7,8),),13:()}
CAP = {85:(69,69,102,75,79,79,75,102,70,70,100,77,63,82,82,77),
       87:(69,68,86,80,71,85,91,105,63,89,68,71,68,60,81,64),
       13:(96,62,74,73,66,67,82,57,79,86,49,41,51,67,63)}
PRICE = {85:(-240,240),87:(-210,210),13:(-240,240)}
NORMAL = ((val(1),val(0)),(-val(1)/2,S3/2),(-val(1)/2,-S3/2))


def graph(i):
    return orbits(len(WORD[i]),9)[i][0]


def scalars():
    check(H_HALF**4<12*H_GRID**4,"hexagon constant")
    gain = 2*T+val(".8915")*6*S3*RAD-18*val(Q(H_HALF,H_GRID))-val(".36")
    check(smaller(gain,5*U) and U<Q(".22"),"component budget")
    check(larger(B*(1+root(1-U)),C*root(U)),"wall charges")
    check(larger(W,B) and larger(C,W) and larger(5*C+4*B,2*T)
          and larger(4*C+3*B+2*W,2*T),"wall count")
    for i in TOP:
        lo,hi = PRICE[i]
        check(larger(Q(RATE[i],180)*B*RAD,
                     Q(hi-lo,100)*root(Q(TOP[i],1000))+val(".005")),"price budget")


@cache
def diagram(i):
    """Orient the dual paths. Put the k rim labels on a counterclockwise
    regular k-gon and any extra label at its center. A link crossing the
    segment l -> r starts on its right and ends on its left.
    """
    w = WORD[i]
    k = len(w)
    e = graph(i)
    faces = tuple(g for g in combinations(V,3) if set(combinations(g,2))<=set(e))
    check(len(faces)==16-k,"dual triangles")
    def positive(a,b,c):
        if k==8 and c==8:
            check((b-a)%8!=4,"diameter")
            return (b-a)%8<4
        if k==8 and b==8:
            return positive(c,a,b)
        return (b-a)%k<(c-a)%k
    def ends(a,b):
        return sorted((positive(a,b,c),j) for j,t in enumerate(faces)
                      if a in t and b in t for c in t if c not in (a,b))
    arms,links = [],[]
    for a in range(k):
        pair = ends((a-1)%k,a)
        check(len(pair)==1 and pair[0][0],"arm triangle")
        arms.append(pair[0][1])
    for l,r in e:
        if (l,r) not in cycle(tuple(range(k))):
            q = ends(l,r)
            check([t[0] for t in q]==[False,True],"link direction")
            links.append((q[0][1],q[1][1],l,r))
    check(len(CAP[i])==len(e)==len(arms)+len(links),"path count")
    normal = [NORMAL[sum(w[:j])%3] for j in range(k)]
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


def deletions():
    for i in TOP:
        w = WORD[i]
        k = len(w)
        e = set(graph(i))
        outside = set(graphs(k,9))
        for j in TOP:
            if len(WORD[j])==k:
                outside.difference_update(g for g,t in relabel(k,j,WORD[j],9) if t==w)
        possible = {d for d in subsets(e-cycle(tuple(range(k))))
                    if not any((e-set(d)).issubset(g) for g in outside)}
        check(possible=={()}|{(h,) for h in MISSING[i]},"surviving deletions")
        diagram(i)


def words(w=(0,)):
    k,n = max(w)+1,len(w)
    if k>=5 and n>k and w[-1]!=0:
        if all(normalize(w[j] for j in p)>=w for p in dihedral(n)):
            yield w
    if n==16:
        return
    for i in range(min(k+1,9)):
        if i==w[-1]:
            continue
        # Earlier j,i,j would alternate with the appended i.
        if i<k and any(j in w[w.index(i)+1:] for j in w[:w.index(i)]):
            continue
        yield from words(w+(i,))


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
    return ((B,W,C)[rate]*root(min(z,9-z))).lo


@cache
def cut_bound(terms):
    gain = (2*B*root(U)/9).lo
    worst = sum(cut_term(len(g),v,0) for g,v in terms)
    for i,j in permutations(V,2):
        z = gain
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
        h = supports(3,polys)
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
    def gross(j,beta,bottom,top):
        h,s,b,l = data(j)
        rate = B*Q(beta,180)
        def net(x):
            z = Q(x,1000)
            loss = b*(1-root(1-z))-l*(root(1+z)-1)
            return 2*(s-loss)/N+rate*root(z)-T
        return min(net(bottom).lo,net(top).lo),h
    def margin(j,f,e,beta=None,bottom=0,top=171,mark=None,lam=100,cap=0):
        if beta is None:
            beta = BASE if all(a or sum(i in h for h in e)<=5
                               for i,a in enumerate(rates(f))) else LOW
        v,h = gross(j,beta,bottom,top)
        check(mark is None and cap==0 or mark in e,"path index")
        for i,l in e:
            distance(j,i,l,lam if (i,l)==mark else 100)
        cost = sum(max(row[i] for i in g) for row,g in zip(h,f,strict=True))
        return v-(I(cost,cost)*side(3)*RAD).hi+(RAD*Q((100-lam)*cap,10000)).lo
    check(R%N==0 and N%100==0 and U==Q(171,1000),"scales")
    return margin


def ordinary(rows,margin):
    supplied = {(k,i,tuple(w)):j for k,i,w,j in rows}
    check(len(supplied)==len(rows),"duplicate single placement")
    least,stats = R,Counter()
    counts = ((19152,295,5408),(4620,178,12744),(1287,91,9071),(429,27,3947))
    for k,(total,classes,size) in enumerate(counts,6):
        check((len(graphs(k,9)),len(orbits(k,9)))==(total,classes),"disk census")
        for i,e,w,f in single(3,k,9):
            if larger(sum((B,W,C)[a] for a in rates(f)),2*T):
                stats["cost"] += 1
                continue
            stats[k] += 1
            if w==WORD.get(i):
                stats["exception"] += 1
                continue
            v = margin(supplied.pop((k,i,w)),f,e)
            check(v>R*8//10000,f"single {k} {i} {w}")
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
                    check(v>R*27//10**5,f"repeat {w} {z}")
                    least = min(least,v)
                    stats["tests"] += 1
    check(not supplied and tuple(stats[k] for k in
          ("words","splits","placements","remaining","tests"))==
          (1203,5883,1187922,404,39174),"repeated cover")
    check(smallest>R*45//100,"reported cut margin")
    print("Repeated runs",dict(stats),"minimum cut and support excesses in billionths",
          10**9*smallest//R,10**9*least//R,flush=True)


def paths(rows,margin):
    check(set(rows)==set(map(str,TOP)),"diagram list")
    least = {}
    for i,top in TOP.items():
        _,arms,links,_ = diagram(i)
        k = len(WORD[i])
        wall = contacts(3,WORD[i],range(k))
        e = [edge(j,(j-1)%k) for j in range(k)]+[edge(l,r) for _,_,l,r in links]
        check(set(e)==set(graph(i)) and len(e)==len(set(e)),"path order")
        for j,(a,lam,h) in zip(range(-1,len(e)),rows[str(i)],strict=True):
            check(j==a,"marked index")
            if j<0:
                key = "mass"
                v = margin(h,wall,e,RATE[i],top)
            else:
                key = "length"
                check(lam<100,"positive discount")
                v = margin(h,wall,e,RATE[i],0,top,e[j],lam,CAP[i][j])
            check(v>(R*29//10000 if j<0 else R*129//10**5),f"marked bound {i} {j}")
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
                    v = endpoint_test(3,WORD[i],normal,arms,links,goal,-sign*ends[-1],
                                      (lim,c,z,body(h)),Q(RATE[i],180)*B,TOP[i],T/RAD,9)
                    least = min(least,v,key=lambda t:t.lo)
            check(ends[0]<ends[1],"position bounds")
            out.append(tuple(ends))
    check(next(it,None) is None,"extra coordinate")
    return out,least


def incidence(f):
    return tuple(sum(1<<j for j,g in enumerate(f) if i in g) for i in V)


def star(wall,i,A):
    return (wall[i],tuple(sorted(wall[j] for j in A if j!=i)),
            tuple(sorted(wall[j] for j in V if j not in A)))


def patterns():
    for idx,w in WORD.items():
        e = set(graph(idx))
        k = len(w)
        f = contacts(3,w,range(k))
        choices = MISSING[idx]
        for d in subsets(choices):
            if len(d)<=1:
                yield f,e-set(d),RATE[idx]


@cache
def wall_table(f):
    """All matching graphs for a specific unordered triple of wall sets."""
    target = incidence(f)
    out = defaultdict(lambda:BASE)
    for g,e,rate in patterns():
        for perm in permutations(g):
            send = incidence(perm)
            if sorted(send)!=sorted(target):
                continue
            keys = sorted(set(send))
            roles = [tuple(i for i in V if send[i]==k) for k in keys]
            images = [permutations([i for i in V if target[i]==k]) for k in keys]
            for row in product(*images):
                p = {i:j for u,x in zip(roles,row) for i,j in zip(u,x)}
                key = change(e,p)
                out[key] = max(out[key],rate)
    return out


def assignments():
    # For zero or one side, forget all edges except the star.
    stars = defaultdict(lambda:BASE)
    cases = []
    for idx,w in WORD.items():
        f = contacts(3,w,range(len(w)))
        for i in V:
            neighbors = {a+b-i for a,b in graph(idx) if i in (a,b)}
            for others in subsets(neighbors):
                if len(others)<2:
                    continue
                A = (i,)+others
                for perm in permutations(f):
                    key = star(incidence(perm),i,A)
                    stars[key] = max(stars[key],RATE[idx])
                cases.append((incidence(f),i,A))
    maxima = Counter()
    count = Counter()
    for wall,i,A in cases:
        check(wall[i].bit_count()<=2,"too many sides for a raised rate")
        for touch in (0,1,2,4):
            if wall[i]&touch!=touch:
                continue
            for lost in {0,touch}:
                fixed = list(wall)
                fixed[i] -= lost
                total = 0
                for a in A:
                    y = fixed[:]
                    y[a] |= touch
                    total += stars.get(star(y,a,A),BASE)
                j = int(touch!=0)
                maxima[j,len(A)] = max(maxima[j,len(A)],total)
                count[j] += 1
    # With two sides, retain all the other edges as well.
    for f,e,rate in patterns():
        for i in V:
            sides = {j for j,t in enumerate(f) if i in t}
            if len(sides)!=2:
                continue
            neighbors = {a+b-i for a,b in e if i in (a,b)}
            for others in subsets(neighbors):
                if len(others)<2:
                    continue
                A = (i,)+others
                for removed in subsets(others):
                    fixed = e-{edge(i,o) for o in removed}
                    for absent in subsets(sides):
                        walls = [set(t)-({i} if j in absent else set()) for j,t in enumerate(f)]
                        total = 0
                        for a in A:
                            full = fixed|{edge(a,o) for o in A if o!=a}
                            new = [g|({a} if j in sides else set()) for j,g in enumerate(walls)]
                            key = tuple(sorted(tuple(sorted(g)) for g in new))
                            total += wall_table(key).get(tuple(sorted(full)),BASE)
                        maxima[2,len(A)] = max(maxima[2,len(A)],total)
                        count[2] += 1
    check(9*LOW==180 and 6*BASE==180 and (9*BASE)**2<3*180**2
          and 2*max(RATE.values())==180,"baseline rate sums")
    for (j,d),v in maxima.items():
        check(v*v<=(6,3,1)[j]*180**2,"conditional rate sum")
    rows = [[maxima[j,d] for d in range(3,10)] for j in range(3)]
    check(rows==[[270,330,360,432,378,0,0],[237,267,270,300,294,0,0],
                 [180,165,0,0,0,0,0]],"printed rate maxima")
    check(count=={0:311,1:480,2:352},"conditional counts")
    print("Conditional trials",dict(count),"maxima",rows,flush=True)


def inputs():
    return json.loads(Path(__file__).with_name("triangle-nine.json").read_text())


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
    check(larger(low,".00024"),"position slack")
    print("Position bounds",sum(map(len,coordinates.values())),digits(low,10),flush=True)
    assignments()
    ordinary(one,margin)
    repeated(many,margin)
    check(len(seen)==len(bodies),"unused polygons")
    print(len(bodies),"lists checked.")


if __name__=="__main__":
    main()

