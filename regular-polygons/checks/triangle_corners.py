#!/usr/bin/env python3
"""Equilateral triangles. Extra cost at a 60-degree corner.

See triangle-corners.tex. All tests of the local inequality use integers.
The height of the optional isosceles triangle is only a suggestion.
"""
from collections import Counter
from itertools import product
from functools import cache
from math import isqrt

from four_common import Q, PI, box, check, larger, smaller, tan, val
from regular_wall import (C, H, PI_LO, R, STEPS, Corner, ceil, grid, lower,
                          polygon, weights)
from small_cells import TINY

GAMMA = grid(".088")
PRICE = grid(".1085")
BONUS = grid(".12")
KNOTS = [(grid(a),grid(v)) for a,v in
         ((0,0),(".22",".75"),(".5",".69"),(".78",".35"),(1,0))]
TIPS = {3:".12",4:".03",5:".013"}
LO,HI = grid("6.92820323"),grid("6.92820324")
TOP = grid(".108254")


def gain(x):
    for (a,b),(u,v) in zip(KNOTS,KNOTS[1:]):
        if a<=x<=u:
            return b+ceil((v-b)*(x-a),u-a)
    raise ValueError("area")


def scalars():
    check(C**4<12*R**4<(C+1)**4 and lower(PI)==PI_LO,"constants")
    check(LO**2<48*R**2<HI**2 and (16*TOP)**2>3*R**2,"triangle area")
    c = box(Q(C,R),Q(C+1,R))
    g,l,t = Q(GAMMA,R),Q(PRICE,R),Q(BONUS,R)
    slopes = [Q(v-b,u-a) for (a,b),(u,v) in zip(KNOTS,KNOTS[1:])]
    check(slopes==sorted(slopes,reverse=True) and larger(2*c+slopes[-1],c/2)
          and smaller(2*c+slopes[0],"8.161"),"slopes")
    check(-slopes[-1]<=Q("1.64"),"interior hexagon")
    b,w = (2*PI/3).sqrt(),(2*PI).sqrt()
    q = 1-c/(2*PI.sqrt())
    r = (val(8)/(3*val(3).sqrt())).sqrt()
    check(larger(6*r,"7.44") and larger(16*q/r,2*c+3*t)
          and larger(4*val(3).sqrt()*r*q,2*c+2*t),"several corners")
    for n,a in TINY.items():
        check(larger(PI.sqrt() if n==2 else b/n,Q("4.0805")*val(a).sqrt()),"small cell")
    for n,a in TIPS.items():
        check(larger(b/(n-2),Q("4.0805")*val(a).sqrt()),"small corner")
    check(larger(w*val("1.1").sqrt()+b,4) and larger(w*val(3).sqrt(),4),
          "separated walls")
    check(larger(8*q,2*c) and 2*g>t and larger(1-q,l),"long perimeter")
    check(larger((1-l)*Q("4.5"),2*c+max(3*g,g+t)),"long wall")
    check(larger((2*PI.sqrt()-c)*Q("2.5"),2*c+4*g),"negative sum")
    for x,y in KNOTS:
        a = val(Q(x,R))
        psi = 2*c*a+Q(y,R)
        check(smaller(psi,w*(a.sqrt()+a/val("1.1").sqrt())) or x==0,"merger")
        for p in (val("7.44"),val(8)):
            check(larger(p-l*Q("4.5")-c*p*p/(8*PI)+c*a/2,psi-2*g+t),"opposite side")
        for p in (val(4),val(8)):
            check(larger((1-l)*p+4*l-c*p*p/(8*PI)+c*a/2,psi),"two runs")
        allowance = max(4*g,max(3*g,g+t)+l*Q("4.5"))
        check(larger(2*(PI*a).sqrt()+c/2,psi+allowance),"large sum")
        for z in (Q("-2.5"),Q(".5")):
            check(larger(2*(PI*(a+1-2*z)).sqrt()+c*z,psi+allowance),"large cap")
        for z in (Q("-2.5"),0):
            f = 2*(PI*(a-2*z)).sqrt()+c*z
            check(larger(f,psi+max(-9*g,-11*g+t)+Q("4.5")*l),"many edges")
    for z in (Q("-2.5"),0):
        check(larger(2*(PI*(4-2*z)).sqrt()+c*z,
                     2*c+Q("4.5")*l+4*g),"large area")
    excess = val(1-l)*16/r+2*val("9.8645")-16*c-3*t
    check(smaller(excess,"1.086") and gain(grid(".22"))+gain(grid(".78"))==grid("1.1"),
          "eight-region budget")


def vertices(n,j,tip,bounds):
    z0 = sum(bounds[3])//2
    s = isqrt(R*R-LO*z0)
    for z in bounds[3]:
        # 1-sqrt(1-4 sqrt(3) z). Use an affine minorant, including its sign.
        deficit = R-ceil(R*R-LO*z+s*s,2*s)
        for a,t,w in product(*bounds[:3]):
            p = ceil(H*a+(gain(a)+GAMMA*(6-n-j)+tip*BONUS)*R+
                     PRICE*w-(C+(t<0))*t,R)
            x = a-t-ceil(z*w*w,R**2)
            yield Corner(p,w,deficit*w//R,x,a,t)


@cache
def height_ratio(n,i):
    v = PI*(1-Q((n-2)*(STEPS-i),n*STEPS))/2
    return lower(tan(v))


def extra(n,bounds,cs):
    """Add a triangle across the chord and discount both its new edges."""
    V = max(v.p-v.w for v in cs)
    if V<=0:
        return "empty"
    e = V
    xmin = min(v.x for v in cs)
    if xmin>0:
        pmax = max(v.p-v.d for v in cs)
        e = min(V,min(ceil((pmax-isqrt(4*K*xmin))*R,rho)
                      for rho,K in weights(n-1,1) if rho>0))
        if e<=0:
            return "empty"
    t0,z0 = sum(bounds[1])//2,sum(bounds[3])//2
    rows = []
    for v,(z,_,_,_) in zip(cs,product(bounds[3],*bounds[:3]),strict=True):
        d = isqrt(R*R-HI*z)*v.w//R
        loss = 6*R**2*t0*(2*v.t-t0)//(V*e*e)
        rows.append((v.p-v.w-loss,v.x,d,R*R-LO*z,v.w))
    d0 = sum(row[2] for row in rows)//len(rows)
    for i,(rho,K) in enumerate(weights(n,2)):
        if rho==0:
            continue
        # The trial height matters only to search efficiency.
        h = d0*height_ratio(n,i)//(2*R)
        check(h>=0,"trial height")
        for v,x,d,r,w in rows:
            a = x+d*h//(2*R)
            if a<0:
                break
            # Affine majorant in z for the sum of the lengths of the two legs.
            s = isqrt((R*R-LO*z0)*w*w+4*h*h*R**2)
            legs = ceil(r*w*w+4*h*h*R**2+s*s,2*s*R) if s else 0
            if 4*K*a*R**2<max(0,v*R+(R-rho)*legs)**2:
                break
        else:
            return "added triangle"


def accept(n,j,tip,bounds):
    if n==6 and j==0 and bounds[0][0]>=grid(".99") and max(map(abs,bounds[1]))<=grid(".02"):
        return "hexagon"
    cs = list(vertices(n,j,tip,bounds))
    if all(max(v.p,0)**2<=4*PI_LO*(v.a+2*max(-v.t,0)) for v in cs):
        return "reflection"
    if all(max(v.p-v.w,0)**2*R<=4*PI_LO*v.t*v.t for v in cs):
        return "truncation"
    if not tip:
        return polygon(n,j,cs)
    if all(3*max(v.p-v.w,0)**2<=2*PI_LO*v.a for v in cs):
        return "profile"
    if all(max(v.p-v.w,0)*2<=v.w for v in cs):
        return "chord"
    if all(max(v.p-v.w,0)**2<=2*PI_LO*(v.x+abs(v.t)) for v in cs):
        return "wall"
    v = polygon(n-1,1,cs)
    return v if v or n==3 else extra(n,bounds,cs)


def cover(n,j,tip):
    low = grid((TIPS if tip else TINY).get(n,0))
    ws = (0,grid("4.5")) if j else (0,)
    zs = (0,TOP) if tip else (0,)
    todo = [((max(low,a),u),t,ws,zs) for (a,_),(u,_) in zip(KNOTS,KNOTS[1:]) if u>low
            for t in ((-grid("2.5"),0),(0,grid(".5")))]
    stats = Counter()
    while todo:
        bounds = todo.pop()
        result = accept(n,j,tip,bounds)
        if result:
            stats[result] += 1
            continue
        i = max(range(4),key=lambda i:(10,14,5,62)[i]*(bounds[i][-1]-bounds[i][0]))
        a,b = bounds[i]
        h = (a+b)//2
        check(a<h<b,f"unresolved {n} {j} {tip} {bounds}")
        todo.extend(bounds[:i]+(s,)+bounds[i+1:] for s in ((a,h),(h,b)))
    return stats


def main():
    scalars()
    flat = [sum(sum(cover(n,j,0).values()) for n in range(max(2,j+1),15)) for j in range(7)]
    corner = [cover(n,2,1) for n in range(3,15)]
    check(flat==[290,744,489,303,187,105,67],"ordinary totals")
    check([sum(s.values()) for s in corner]==[1103,506,255,179,86,60,33,26,20,16,8,8],
          "corner totals")
    check(sum(s["added triangle"] for s in corner)==252,"auxiliary triangles")
    print("Flat certificates",flat)
    print("Corner certificates",[sum(s.values()) for s in corner])
    print("Added triangles",sum(s["added triangle"] for s in corner))


if __name__=="__main__":
    main()

