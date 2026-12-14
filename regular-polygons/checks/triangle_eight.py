#!/usr/bin/env python3
"""Eight equal areas in an equilateral triangle. Reduction to six diagrams.

Run triangle_corners.py for the initial mass bound. This checker regenerates
the graph and wall data. The input file only supplies proposed convex bodies,
path discounts, shifts and position bounds. See triangle_eight_local.py for
the critical points and the comparison on the resulting boxes.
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


V = tuple(range(8))
S3 = val(3).sqrt()
RAD = (val(8)/(3*S3)).sqrt()
B, W, C = (2*PI/3).sqrt(), (2*PI).sqrt(), 2*PI.sqrt()
T, U = val("9.8645"), Q(".22")
BASE = 125  # all rates are in thousandths
WORD = {i:tuple(map(int,w)) for i,w in
        ((17,"0100101"),(23,"0101001"),(24,"0100101"),(25,"0100101"),
         (26,"0100101"),(5,"01001001"),(6,"01001010"),(8,"01001010"))}
TOP = {24:1,25:220,26:20,5:220,6:80,8:10}
RATE = {17:250,23:250,24:430,25:480,26:480,5:480,6:480,8:480}
MISSING = {24:((0,5),),25:((0,2),(3,5)),26:((4,7),(6,7)),
           5:((0,3),(0,5)),6:((0,3),(0,5)),8:((0,3),(3,7))}
CAP = {24:(78,60,95,74,90,47,77,68,58,77,57,93,53,98),
       25:(92,88,109,101,109,88,92,80,112,99,80,99,112,110),
       26:(87,70,94,89,103,79,87,72,80,68,97,33,110,68),
       5:(81,81,111,108,93,93,108,111,103,73,73,103,95),
       6:(110,75,103,107,106,85,74,106,94,54,70,102,91),
       8:(106,70,94,110,109,78,65,100,79,58,98,52,84)}
PRICE = {25:(-138,43),24:(-168,132),26:(-170,140),5:(-42,140),
         6:(-143,156),8:(-165,175)}
NORMAL = ((val(1),val(0)),(-val(1)/2,S3/2),(-val(1)/2,-S3/2))


def graph(i):
    return orbits(len(WORD[i]))[i][0]


def scalars():
    check(larger(B*(1+(1-val(U)).sqrt()),C*val(U).sqrt()),"discarded costs")
    check(larger(4*C+4*B,2*T) and larger(3*C+3*B+2*W,2*T),"wall count")
    check(larger(W,B) and larger(C,W),"profile order")
    for i in TOP:
        lo,hi = PRICE[i]
        # Pay for the area error, retaining .001 bY/R in the normalized units.
        check(larger(Q(RATE[i]-1,1000)*B*RAD,
                     Q(hi-lo,100)*val(Q(TOP[i],1000)).sqrt()),"price budget")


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
    check(len(faces)==14-k,"dual triangles")
    def positive(a,b,c):
        if k==7 and c==7:
            return (b-a)%7<=3
        if k==7 and b==7:
            return (a-c)%7<=3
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
        outside = set(graphs(k,8))
        for j in TOP:
            if len(WORD[j])==k:
                outside.difference_update(g for g,t in relabel(k,j,WORD[j]) if t==w)
        possible = set()
        for d in subsets(e-cycle(tuple(range(k)))):
            h = e-set(d)
            if not any(h.issubset(g) for g in outside):
                possible.add(d)
                if k==7 and i==26 and d:
                    check(any(h<=set(g) and t==w for j in (24,25)
                              for g,t in relabel(k,j,WORD[j])),"ear completion")
        expected = {d for d in subsets(MISSING[i]) if k==8 or len(d)<=1}
        check(possible==expected,"surviving deletions")
        diagram(i)


def costs(f):
    return [(C,W,B,B)[sum(i in side for side in f)] for i in V]


def margin(polys,f,e,rate=BASE,bottom=0,top=220,mark=None,lam=100,cap=0):
    check(len(polys)==8 and (mark is None or mark in e),"support records")
    check(type(lam) is int and 0<=lam<=100 and N%100==0,"path discount")
    b = [root_area(q) for q in polys]
    for i,j in e:
        d2 = (lam*N//100 if (i,j)==mark else N)**2
        for x,y in polys[i]:
            for h,k in polys[j]:
                check((x-h)**2+(y-k)**2<=d2,"cross distance")
    sup = supports(3,polys)
    u = sum(max(row[i] for i in t) for row,t in zip(sup,f,strict=True))
    S = 2*val(sum(b))/N-I(u,u)*side(3)*RAD
    S += Q((100-lam)*cap,10000)*RAD
    def excess(v):
        z = val(Q(v,1000))
        loss = (max(b)+1)*(1-(1-z).sqrt())-min(b)*((1+z).sqrt()-1)
        return S-2*loss/N+Q(rate,1000)*B*z.sqrt()-T
    return min(excess(bottom),excess(top),key=lambda x:x.lo)


def ordinary(rows,body):
    supplied = {(k,i,tuple(w)):j for k,i,w,j in rows}
    check(len(supplied)==len(rows),"duplicate single placement")
    least,stats = {},Counter()
    for k in (6,7,8):
        size = 0
        for i,e,w,f in single(3,k):
            size += 1
            if larger(sum(costs(f)),2*T):
                stats["rates"] += 1
                continue
            if w==WORD.get(i) and i in TOP:
                stats["special"] += 1
                continue
            rate = RATE[i] if w==WORD.get(i) else BASE
            j = supplied.pop((k,i,w))
            v = margin(body(j),f,e,rate)
            check(larger(v,".001" if rate==BASE else ".0033"),f"single {k} {i} {w} {digits(v)}")
            stats[rate] += 1
            least[rate] = min(least.get(rate,v),v,key=lambda t:t.lo)
        check(size=={6:2412,7:1996,8:1015}[k],"single-run count")
    check(not supplied and stats["special"]==6 and stats[250]==2,"single-run coverage")
    print("Single runs",dict(stats),{r:digits(v,10) for r,v in least.items()},flush=True)



def words(w=(0,)):
    k,n = max(w)+1,len(w)
    if k>=5 and n>k and w[-1]!=0:
        if all(normalize(w[j] for j in p)>=w for p in dihedral(n)):
            yield w
    if n==14:
        return
    for i in range(min(k+1,8)):
        if i==w[-1]:
            continue
        # Earlier j,i,j would alternate with the appended i.
        if i<k and any(j in w[w.index(i)+1:] for j in w[:w.index(i)]):
            continue
        yield from words(w+(i,))


def components(parts):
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
        answer.extend(groups if len(groups)>1 else [(i,)])
    return tuple(answer)


@cache
def cut_term(size,rate,sign):
    z = size+sign*U
    return ((B,W,C)[rate]*val(min(z,8-z)).sqrt()).lo


@cache
def cut_bound(terms):
    worst = sum(cut_term(len(g),v,0) for g,v in terms)
    for i,j in permutations(V,2):
        z = (B*val(U).sqrt()/4).lo
        for g,v in terms:
            z += cut_term(len(g),v,(i in g)-(j in g))
        worst = min(worst,z)
    return worst-(2*T).hi


def products(parts,complete):
    if complete:
        yield tuple(sorted(set(h for w,t in parts for h in combinations(sorted(w+t),2))))
    else:
        for row in product(*(graphs(len(w),len(w+t)) for w,t in parts)):
            yield tuple(sorted(h for e,(w,t) in zip(row,parts) for h in change(e,w+t)))


def repeated(rows,body):
    supplied = {}
    for w,h,z,complete,ids in rows:
        p = tuple((tuple(a),tuple(b)) for a,b in h)
        supplied[tuple(w),p,tuple(z)] = complete,ids
    check(len(supplied)==len(rows),"duplicate split")
    stats = Counter()
    least,smallest = val(1),R
    for w in words():
        stats["words"] += 1
        placements = list(positions(w))
        for p in blocks(w,tuple(range(max(w)+1,8))):
            stats["splits"] += 1
            groups = components(p)
            for z,f in placements:
                stats["placements"] += 1
                r = [2-min(2,sum(i in side for side in f)) for i in V]
                cut = cut_bound(tuple((g,r[g[0]] if len(g)==1 else 0) for g in groups))
                if cut>R//2000:
                    smallest = min(smallest,cut)
                    continue
                complete,ids = supplied.pop((w,p,z))
                stats["remaining"] += 1
                check(type(complete) is bool and ids,"split record")
                for j,e in zip(ids,products(p,complete),strict=True):
                    v = margin(body(j),f,e)
                    check(larger(v,".00077"),f"repeated {w} {z} {digits(v)}")
                    least = min(least,v,key=lambda t:t.lo)
                    stats["complete" if complete else "product"] += 1
    check(not supplied and tuple(stats[k] for k in
          ("words","splits","placements","remaining","complete","product"))==
          (327,1150,159423,188,119,1760),"repeated cover")
    print("Repeated runs",dict(stats),"cuts above",10**9*smallest//R,
          "billionths, support",digits(least,10),flush=True)


def paths(rows,body):
    check(set(rows)==set(map(str,TOP)),"diagram list")
    least = {}
    for i,top in TOP.items():
        w = WORD[i]
        k = len(w)
        f = contacts(3,w,range(k))
        _,arms,links,_ = diagram(i)
        edges = [edge(j,(j-1)%k) for j in range(k)]+[edge(l,r) for _,_,l,r in links]
        check(set(edges)==set(graph(i)) and len(edges)==len(set(edges)),"path order")
        for j,(a,lam,h) in zip(range(-int(top<220),len(edges)),rows[str(i)],strict=True):
            check(j==a and lam<100,"marked index")
            if j<0:
                key = "mass"
                v = margin(body(h),f,edges,RATE[i],top)
            else:
                key = "length"
                v = margin(body(h),f,edges,RATE[i],0,top,edges[j],lam,CAP[i][j])
            check(larger(v,".0026" if j<0 else ".0014"),f"marked bound {i} {j} {digits(v)}")
            least[key] = min(least.get(key,v),v,key=lambda t:t.lo)
    print("Path and mass margins",{k:digits(v,10) for k,v in least.items()},flush=True)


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
                                      (lim,c,z,body(h)),Q(RATE[i],1000)*B,TOP[i],T/RAD,8)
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
        choices = MISSING[idx] if idx in TOP else e-cycle(tuple(range(k)))
        for d in subsets(choices):
            if idx not in TOP or k==8 or len(d)<=1:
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
    check(BASE*8<=1000 and 2*max(RATE.values())<=1000,"small conditional cases")
    for (j,d),v in maxima.items():
        check(v*v<=(6,3,1)[j]*10**6,"conditional rate sum")
    rows = [[maxima[j,d] for d in range(3,8)] for j in range(3)]
    check(rows==[[1440,1920,2400,2170,1230],[1440,1565,1335,1460,1230],
                 [985,855,0,0,0]],"printed rate maxima")
    print("Conditional trials",dict(count),"maxima",rows,flush=True)


def inputs():
    return json.loads(Path(__file__).with_name("triangle-eight.json").read_text())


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
    paths(marks,body)
    low = min((bounds(coordinates,i,body)[1] for i in TOP),key=lambda v:v.lo)
    check(larger(low,".00047"),"position slack")
    print("Position bounds",sum(map(len,coordinates.values())),digits(low,10),flush=True)
    assignments()
    ordinary(one,body)
    repeated(many,body)
    check(len(seen)==len(bodies),"unused polygons")
    print(len(bodies),"lists checked.")


if __name__=="__main__":
    main()

