#!/usr/bin/env python3
"""Reduction for partitions of regular polygons into four equal areas."""
from pathlib import Path
import json

from four_common import *
from graphs import N, root_area

CUT = {5:"4.119",6:"4.001",7:"4.0141",8:"3.952",9:"3.990",
       10:"3.957",11:"3.972",12:"3.952"}
SURVIVE = {
    5: {(1,2,1,1),(1,1,2,1)}, 6: {(2,1,2,1)}, 7: {(2,2,2,1)},
    8: {(2,2,2,2)}, 9: {(2,3,2,2),(2,2,3,2)}, 10: {(3,2,3,2)},
    11: {(3,3,3,2)}, 12: {(3,3,3,3)}
}
M = val(".54")


def profiles():
    check(smaller(scale(13)[1],"1.021"),"large polygon area")
    for m in CUT:
        x,b = scale(m)
        for j in range(1,(m+1)//2):
            for y,B in [(1,"1.73"),(Q(1,2),"1.85")]:
                area = tan(j*x)-j*tan(x)+P4*b*val(y)
                check(larger(2*(PI-2*j*x)*area,val(B)*val(B)*val(y)),
                      f"profile {m} {j} {y}")
    # v cot v decreases. Use the far endpoint for it, and the interval
    # itself in the quadratic term, where b enters affinely.
    for v in sub(0,PI/2,2000):
        V = high(v)
        t = V/tan(V) if smaller(V, PI/2) else val("-1e-28")
        for y,B in [(1,"1.74"),(Q(1,2),"1.90")]:
            r = t+box(1,"1.021")*v*(v-(2-y)*P4)
            check(larger(4*r,val(B)*val(B)*val(y)), "uniform cut estimate")


def fragmentation():
    def root(x):
        return val(x).sqrt()
    for A,T in [(scale(m)[1]*PI,val(t)) for m,t in CUT.items()]+[
            (PI,val("3.973")),(PI*val("1.021"),val("3.973"))]:
        check(smaller((A+T)/root(PI*A/4)-4,".590"),"initial fragmentation")
    E = lambda x: (1-val(x)).sqrt()+root(x)-1
    check(larger(2*root(".475")+root(".05")-1,".590"),"cap")
    check(larger(E(".5")+E(".04"),".590"),"two losses")
    check(larger(val(".6")*(1+root(".475")),1),"linear loss")
    check(larger(val("1.85")/root(10),".58") and
          larger(val("1.9")/root(10),".60"),"merge coefficients")
    check(larger(3*val("1.73")+PI,2*val("4.119")),"missing label")
    check(larger(val("1.85")*(1+root(2)),(PI*PI*scale(5)[1]).sqrt()),"original pieces")
    check(larger(4*val("1.73")+2*(1-M/2).sqrt()-2*val("1.73")*val(".6")*M+
                 val("1.16")*root(M),2*val("4.119")),"repeated run")


def patterns(m):
    # Ears in positions 0,2 and bridges in positions 1,3.
    for i in range(m//2+1):
        for k in range(i,m-i+1):
            for l in range((m-i-k)//2+1):
                yield i,m-i-k-l,k,l


@cache
def data(m):
    x,b = scale(m)
    return (P4*b).sqrt(), [(2*tan(x)*cos(2*x*i),2*tan(x)*sin(2*x*i))
                          for i in range(m)]


def witness(k, polygons):
    m = sum(k)
    check(len(polygons)==4,"need four bodies")
    p = [root_area(poly) for poly in polygons]
    for i,j in [(0,1),(1,2),(2,3),(3,0),(1,3)]:
        for x,y in polygons[i]:
            for X,Y in polygons[j]:
                check((X-x)**2+(Y-y)**2<=N*N,"body distance")
    root_a, normals = data(m)
    walls = [[] for _ in range(m)]
    j = 0
    for i,t in enumerate(k):
        for r in range(j,j+t+1):
            walls[r % m].append(i)
        j += t
    cost = 0
    for (u,v),wall in zip(normals,walls):
        cost += max((x*u+y*v).hi for i in wall for x,y in polygons[i])
    B = (2*root_a*sum(p)-I(cost,cost))/N
    c = 2*val(".60")*root_a*(max(p)+1)/N
    return B,c


def bodies():
    a = json.loads(Path(__file__).with_name("four-bodies.json").read_text())
    records = {tuple(k):q for k,q in a}
    count = 0
    for m,T in CUT.items():
        seen = set()
        for k in patterns(m):
            B,c = witness(k,records[k])
            for z in val(".05"), M:
                check(larger(B+val(".58")*z.sqrt()-c*z,T),f"large error {m} {k}")
            if not larger(B,T):
                seen.add(k)
            count += 1
        check(seen==SURVIVE[m],f"wall tuples for {m}: {seen}")
    check(len(a)==len(records)==count==558,"body count")


def large_errors():
    # Put x = 1-area/a. The axis shift is alpha-pi(1-x)/4.
    for lo,hi in [("-.54",0),(0,".5"),(".5",".54")]:
        for x in sub(lo,hi,1200):
            A = val(".93")-val(".66")*pos(x)
            K = 2*cos(A)
            cost = A-P4*(1-x)
            check(K.within("1.19","1.69") and cost.norm()<Q(".28"),"shift")
            check(smaller(val("1.08")*P4*P4/K,".57"),"bridge loss")
            p = (val("1.9")*(1-x).sqrt() if hi==".54"
                 else val("1.74")-val(".8")*pos(x))
            bound = 2-((K-1)*(2-p)+val("1.08")*square(cost))/K
            goal = val("1.936")-val(".475")*pos(x)-val(".100")*pos(-x)
            check(larger(bound,goal),f"ear estimate {digits(x)}")
    for z in val(".05"), M:
        for i,j in [(0,0),(1,0),(0,1),(1,1)]:
            loss = (val(".475")*i+val(".100")*j)*z+val("1.14")*square(z*(2-i-j)/2)
            check(larger(val("3.872")+val(".6")*z.sqrt()-loss,"3.973"),"large losses")


if __name__ == "__main__":
    profiles()
    fragmentation()
    bodies()
    large_errors()
    print("Four regions. Profiles, losses, all 558 body certificates and angular reduction passed.")

