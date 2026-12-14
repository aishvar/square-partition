#!/usr/bin/env python3
"""A honeycomb bound that charges fragmentation. Integer certificates."""
from collections import Counter
from itertools import product

from four_common import PI, Q, box, check, digits, larger, smaller, square, tan, val
from regular_wall import (R, C, H, GAMMA, PI_LO, Corner, WEIGHTS, ceil, grid,
                          lower, polygon, weights)

LAMBDA = grid(".104")
KNOTS = tuple((grid(x),grid(y)) for x,y in (
    (0,0),(".16",".71"),(".5",".71"),(".75",".41"),(1,0)))
TINY = {2:".145",3:".01",4:".005",5:".0035"}
LIMITS = {3:(".35","1.237"),4:(".157",".946"),5:(".13",".785")}
CUTOFF = {4:"6.56146",5:"6.29785"}


def gain(x):
    """Gain in grid units rounded up. The final endpoint tests are exact."""
    for (a,b),(u,v) in zip(KNOTS,KNOTS[1:]):
        if a<=x<=u:
            return b+ceil((v-b)*(x-a),u-a)
    raise ValueError("area outside [0,1]")


def scalar():
    check(lower(PI)==PI_LO and C**4<12*R**4<(C+1)**4,"constants")
    c = box(Q(C,R),Q(C+1,R))
    slopes = [Q(v-b,u-a) for (a,b),(u,v) in zip(KNOTS,KNOTS[1:])]
    check(slopes==sorted(slopes,reverse=True) and larger(2*c+slopes[-1],0)
          and smaller(2*c+slopes[0],"8.161"),"concave gain and increasing total")
    price = val("8.161")/2
    check(larger(PI.sqrt(),price*val(TINY[2]).sqrt()),"two-edge merger")
    ratio = 2*(val(2)/(3*val(3).sqrt())).sqrt()
    for n in range(3,6):
        check(larger(ratio,n*price*val(TINY[n]).sqrt()),"tiny merger")
    check(larger(2*(2*PI).sqrt(),"4.5"),"whole polygon")
    check(larger(Q(".896")*Q("4.5"),2*c+Q(".24")),"long wall")
    check(larger((2*PI.sqrt()-c)*Q("2.5"),2*c+Q(".32")),"negative sum")
    for x,y in KNOTS:
        a = Q(x,R)
        psi = 2*c*a+Q(y,R)
        check(larger(2*(PI*a).sqrt()+c/2,psi+Q(".708")),"positive sum")
        for t in (Q("-2.5"),Q(".5")):
            check(larger(2*(PI*(a+1-2*t)).sqrt()+c*t,psi+Q(".708")),"positive cap")
        for t in (Q("-2.5"),0):
            check(larger(2*(PI*(a-2*t)).sqrt()+c*t,psi-Q(".252")),"many edges")
    rho,K = weights(6,1)[12]
    check(rho>grid(".45") and K>grid("2.74"),"special weight")
    check(smaller(c*Q("2.02"),"3.76") and
          larger(2*val(Q("2.74")*Q(".97")).sqrt()+Q(".45")*Q("1.2"),"3.76")
          and 6>Q("1.2")**2*Q("3.76"),"interior hexagon")
    check(smaller(2*c/square(1+val(".97").sqrt()),".946")
          and larger(c+slopes[-1],Q(".946")/100),"local gain")
    for m,(limit,budget) in LIMITS.items():
        radius = (val(7)/(m*tan(PI/m))).sqrt()
        T = val("8.243") if m==3 else radius*val(CUTOFF[m])
        U = grid(limit)
        excess = val(".896")*14/radius+2*T-14*c+val(".16")*(m-3)
        check(smaller(excess,budget),"perimeter budget")
        check(Q(gain(U)+gain(R-U)-2,R)>Q(budget),"gain with two rounding units")
        print(m,"sides, excess at cutoff",digits(excess,8),"discarded area below",limit)


def accept(n,j,bounds):
    if n==6 and j==0 and bounds[0][0]>=grid(".99") and max(map(abs,bounds[1]))<=grid(".02"):
        return "local"
    cs = []
    for a,t,w in product(*bounds):
        p = ceil(H*a+gain(a)*R+GAMMA*(6-n-j)*R+LAMBDA*w-(C+(t<0))*t,R)
        cs.append(Corner(p,w,0,a-t,a,t))
    if all(max(v.p,0)**2<=4*PI_LO*(v.a+2*max(-v.t,0)) for v in cs):
        return "reflection"
    if all(max(v.p-v.w,0)**2*R<=4*PI_LO*v.t*v.t for v in cs):
        return "truncated sum"
    return polygon(n,j,cs)


def cover(n,j):
    low = grid(TINY.get(n,0))
    ws = (0,grid("4.5")) if j else (0,)
    todo = [((max(low,a),u),t,ws)
            for (a,_),(u,_) in zip(KNOTS,KNOTS[1:]) if u>low
            for t in ((-grid("2.5"),0),(0,grid(".5")))]
    counts = Counter()
    while todo:
        b = todo.pop()
        result = accept(n,j,b)
        if result:
            counts[result] += 1
            continue
        i = max(range(3),key=lambda h:WEIGHTS[h]*(b[h][-1]-b[h][0]))
        l,u = b[i]
        mid = (l+u)//2
        check(l<mid<u,f"unresolved box {n} {j} {b}")
        todo.extend(b[:i]+(p,)+b[i+1:] for p in ((l,mid),(mid,u)))
    return counts


if __name__=="__main__":
    scalar()
    total = 0
    for j in range(7):
        counts = Counter()
        for n in range(max(2,j+1),16):
            counts.update(cover(n,j))
        number = sum(counts.values())
        print(j,"wall edges,",number,"boxes",dict(counts))
        total += number
    check(total==2530,"box count")
    print("All",total,"boxes passed.")
