#!/usr/bin/env python3
"""Five areas in a regular polygon with m >= 9. Eliminate interior regions.

Uses the rational and 10^-44 interval operations of four_common.
The data contain proposed convex polygons only. No solver is needed.
"""
import json
from math import isqrt
from pathlib import Path
from functools import cache
from four_common import (val, Q, I, R, PI, box, sub, square, trig, tan, scale, high,
                         larger, smaller, check, digits)
from graphs import root_area, N

WALL = [(0,1),(1,2),(2,3),(3,0)]
WHEEL = WALL + [(0,4),(1,4),(2,4),(3,4)]
CHORD = WALL + [(1,3),(0,4),(1,4),(3,4)]
G = 512


def root(x):
    return val(x).sqrt()


def profiles():
    # Inradius one. I(az) at five interpolation knots.
    knots = [Q(".42"),Q(".50"),Q(1),Q("1.39"),Q(2)]
    goals = [val(t) for t in ("1.142","1.230","1.620","1.800","1.962")]
    def test(a,b,B,D,T):
        C = 2*root(PI*a)
        check(larger(D,"1.739") and larger(B,"1.620"),"uniform cut profile")
        check(smaller((5*a+T)/root(PI*a)-5,".687"),"fragmentation")
        check(larger(2*C+3*B,2*T),"two missing labels")
        for q in (".1",".5",".58"):
            y = root(q) if q!=".58" else root(".42")+root(".16")
            check(larger(C*root(1-val(q))+4*B+D*y,2*T),"one missing label")
    for m in range(9,16):
        x,b = scale(m)
        bounds = []
        for z,g in zip(knots,goals):
            ps = [val(4)]
            for j in range(1,(m+1)//2):
                v = PI/2-j*x
                ps.append(4*(v/tan(v)+b*v*(v-(Q(1,2)-z/5)*PI)))
            res = root(min(ps,key=lambda r:r.lo))
            check(larger(res,g),f"cut profile {m} {z}")
            bounds.append(res)
        test(PI*b/5,b,bounds[2],bounds[1]*root(2),val("4.860"))
    check(smaller(scale(16)[1],"1.0131"),"many sides")
    b = box(1,"1.0131")
    goals[1] = val("1.745")/root(2)
    goals[2] = val("1.622")
    terms = [((Q(1,2)-z/5)*PI,square(g)) for z,g in zip(knots,goals)]
    for v in sub(0,PI/2,16000):
        V = high(v)
        y = V/tan(V) if smaller(V,PI/2) else val("-1e-27")
        for offset,t in terms:
            check(larger(4*(y+b*v*(v-offset)),t),"many-side profile")
    for b in (val(1),val("1.0131")):
        test(PI*b/5,b,val("1.622"),val("1.745"),val("4.846"))


def scalar():
    check(larger(2*root(".42")+root(".16")-1,".687"),"single label cap")
    check(larger(root(2)+root(".11")+root(".89")-2,".687"),"total lost area")
    check(larger(val("1.739")/root(17),".421"),"savings")
    check(smaller(3*root(scale(9)[1]*PI/5)*root(".1")/(1+root(".9")),".421"),
          "error on bodies")
    check(larger(val("1.739")*(1+root(2)),2*root(PI*PI*scale(9)[1]/5)),
          "discarded vs full")
    # For a cut vertex the remaining labels have sizes 2+2 or 1+3.
    for M in [val(0),val(".61")]:
        check(larger(4*val("1.620")+2*val("1.800")-val("1.10")*M+
                     val(".842")*root(M), "9.720"),"two pairs")
    # On each of [0,.5], [.5,.58] split r=M-q at .031. Test all vertices.
    for j in [0,1]:
        for k in [0,1]:
            a,b = [(0,500),(500,580)][j]
            lo,hi = [(0,31),(31,610)][k]
            for t in {a,b,610-lo,610-hi}:
                if not a<=t<=b:
                    continue
                for w in {lo,hi,610-t}:
                    if not lo<=w<=hi or w+t>610:
                        continue
                    q,r = val(t)/1000,val(w)/1000
                    y = root(q) if not j else root(1-q)+root(2*q-1)
                    excess = val(".64")*(q-val(".5")) if j else 0
                    saved = val(".695")*(y+root(r)) if k else val(".869")*y
                    check(larger(val("10.062")-val(".78")*(2*q+r)-excess
                                 -val(".266")*(q+r)+saved,"9.720"),"singleton")


def mass(polys,edges):
    check(len(polys)==5,"body count")
    b = sum(min(root_area(q),3*N//2) for q in polys)
    for i,j in edges:
        for x,y in polys[i]:
            for u,v in polys[j]:
                check((x-u)**2+(y-v)**2<=N*N,"distance")
    return b


@cache
def unit(z):
    s,c = trig(2*PI*(z%1))
    return c,s


def dot(z,p):
    return z[0]*p[0]+z[1]*p[1]


def discrete(m,steps,polys):
    a = scale(m)[1]*PI/5
    walls = [[] for j in range(m)]
    j = 0
    for i,d in enumerate(steps):
        for k in range(j,j+d+1):
            walls[k%m].append(i)
        j += d
    cost = 0
    for j,F in enumerate(walls):
        c,s = unit(Q(j,m))
        cost += max((c*x+s*y).hi for i in F for x,y in polys[i])
    return (2*root(a)*mass(polys,WHEEL)-2*tan(PI/m)*I(cost,cost))/N


def support_point(q,theta):
    u = unit(theta)
    y = [dot(u,p) for p in q]
    i = max(range(len(q)),key=lambda j:y[j].lo)
    check(all(j==i or larger(y[i],v) for j,v in enumerate(y)),"support tie")
    return i


def arc(q,a,b):
    # Follow the support vertices in CCW order, advancing the normal
    # by at most one quarter turn at a time, including full circuits.
    i = support_point(q,a)
    start = q[i]
    dist = 0
    while a<b:
        a = min(b,a+Q(1,4))
        j = support_point(q,a)
        while i!=j:
            x,y = q[i]
            i = (i+1)%len(q)
            u,v = q[i]
            dist += root((x-u)**2+(y-v)**2)
    return start,q[i],dist


@cache
def sector(l,r,m):
    # Outer tangent intersection, plus inner and outer endpoints.
    a,b = Q(l,G),Q(r,G)
    check(0<=b-a<=Q(1,8),"sector width")
    sec = val(1)/unit(Q(1,2*m))[0]
    return [tuple(c*z for c in unit(t)) for t,z in (
        (a,1),(b,1),(a,sec),(b,sec),((a+b)/2,sec/unit((b-a)/2)[0]))]


def continuous(bounds,polys,chord):
    m = 9 if chord else 16
    rad = val(1)/unit(Q(1,2*m))[0]
    margin = Q(1,2*m)+Q(1,10**8)
    ranges = [(0,0)]+list(zip(bounds[::2],bounds[1::2]))
    starts,ends = [],[]
    cost = val(0)
    for i,(l,r) in enumerate(ranges):
        a = Q(l,G)-margin
        b = Q(ranges[(i+1)%4][1],G)+(i==3)+margin
        check(a<b,"normal arc order")
        start,end,d = arc(polys[i],a,b)
        starts.append(start)
        ends.append(end)
        cost += rad*d
    for i,(l,r) in enumerate(ranges):
        x,y = (v-u for v,u in zip(ends[i-1],starts[i]))
        h = max(dot(p,(-y,x)).hi for p in sector(l,r,m))
        cost += I(h,h)
    return (2*root(PI/5)*mass(polys,CHORD if chord else WHEEL)-cost)/N


def cover(data,chord):
    records = {tuple(u):q for u,q in data}
    check(len(data)==len(records),"duplicate angular boxes")
    worst = val(100)
    def step(bounds):
        nonlocal worst
        a,A,b,B,c,C = bounds
        if max(a,b)>C or a>B:
            return
        if not chord and (4*a>G or 2*a>B or a+b>C or a+c>G or b+c>G+A or 2*b>G):
            return
        if bounds in records:
            score = continuous(bounds,records.pop(bounds),chord)
            check(larger(score,"4.860" if chord else "4.846"),
                  f"angular bound {bounds} {digits(score)}")
            worst = min(worst,score,key=lambda v:v.lo)
            return
        w = [bounds[i+1]-bounds[i] for i in (0,2,4)]
        i = 2*w.index(max(w))
        check(max(w)>1,"uncovered angular box")
        j = (bounds[i]+bounds[i+1])//2
        step(bounds[:i]+(j,)+bounds[i+1:])
        step(bounds[:i+1]+(j,)+bounds[i+2:])
    step((0,G,0,G,0,G))
    check(not records,"unused angular box")
    print("chord" if chord else "wheel",len(data),"angular boxes, minimum",digits(worst,8))


def main():
    profiles()
    scalar()
    print("Profiles and scalar reductions passed.")
    values = json.loads(Path(__file__).with_name("five-interior.json").read_text())
    for m in range(9,16):
        data = {tuple(u):q for u,q in values[str(m)]}
        check(len(data)==len(values[str(m)]),"duplicate wheel key")
        worst = val(100)
        for a in range(m//4+1):
            for b in range(a,m//2-a+1):
                for c in range(a,m-a-2*b+1):
                    t = a,b,c,m-a-b-c
                    out = discrete(m,t,data.pop(t))
                    check(larger(out,"4.860"),"wheel on small polygon")
                    worst = min(worst,out,key=lambda v:v.lo)
        check(not data,"unused wheel")
        print(m,len(values[str(m)]),"wheel placements, minimum",digits(worst,8))
    cover(values["wheel"],False)
    cover(values["chord"],True)


if __name__=="__main__":
    main()
