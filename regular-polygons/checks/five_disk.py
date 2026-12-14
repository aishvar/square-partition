#!/usr/bin/env python3
"""Certified limiting five-arm configuration and local augmented inequality."""
from five_local import (Q, val, R, PI, check, around, trig, sq, F, half, variables,
                        inverse, mid, dot, positive, check_norm, digits)
from four_common import larger, smaller
from functools import cache

# (u,v,h,l,e,p,q), with angles in radians.
SEED = ".220688 .011157 -.109268 1.216563 1.452916 .462366 .191544".split()
J = Q("1.25")
K = Q("1.75")
T = Q(".8")
APPROX = """0.220687837857690 0.011156919668965 -0.109267536452046 1.216562750427572 1.452915946366025 0.462365912537306 0.191543842253814 0.695411085296258 2.416923321763699""".split()


def normal(t):
    s,c = trig(t.x)
    return t.chain(s,c,-s),t.chain(-c,s,c)


def data(l,e,b=1):
    return PI*b/5,l*b/2,e*b/2,*normal(l),*normal(l+e)


def symmetric(z):
    u,v,h,l,e,p,q = variables(z)
    return half(data(l,e),u,v,val(0),h,p,q)+(1+h)/2


@cache
def reference():
    seed = [val(x) for x in SEED]
    start = seed
    for _ in range(5):
        f = symmetric(start)
        B = inverse(f.h)
        start = [mid(x-dot(row,f.g)) for row,x in zip(B,start)]
    f = symmetric(start)
    B = inverse(f.h)
    tiny = Q("1e-24")
    check(all(dot(row,f.g).norm()<tiny/4 for row in B),"disk residual")
    z = [around(x,tiny) for x in start]
    large = [around(x,Q("1e-5")) for x in seed]
    check(all(x.lo<y.lo and y.hi<x.hi for x,y in zip(large,z)),"nested disk boxes")
    check_norm(B,symmetric(large).h)
    check_norm(B,symmetric(z).h)
    u,v,h,l,e,p,q = z
    X,Y,W,H,A,E,P,Q0 = variables([u,v,val(0),h,l,e,p,q])
    f = half(data(A,E),X,Y,W,H,P,Q0)
    alpha = -f.g[2]
    result = z+[alpha,f.x+(1+h)/2]
    for x,s in zip(result,APPROX):
        check((x-val(s)).norm()<Q("1e-14"),f"reference rounding {digits(x,15)} {s}")
    return result


def penalty(x):
    u,v,w,h,l,e = x
    return (7*sq(l)+11*sq(e)+7*l*e+10*(sq(u)+sq(v)+sq(w)+sq(h)))/100


def local(radius):
    a,b,d,l0,e0,p0,q0,alpha,g0 = reference()
    start = [a,b,val(0),d,l0,l0+e0]
    u,v,w,h,l,r = variables([around(x,k*radius) for k,x in zip([1,1,1,1,2,2],start)])
    e = r-l
    y = u-a,v-b,w,h-d,l-l0,e-e0
    rows = [[3239,1043,639,-468,-530,-1121],[287,-947,1644,-1203,-651,-304]]
    p,q = (t+dot(row,y)/1000 for t,row in zip((p0,q0),rows))
    bottom = (q-q0+(h-d)*J)*2
    check(max(p.x.norm(),(p-q).x.norm(),q.x.norm(),bottom.x.norm())<Q(".56"),
          "small pressures")
    slope = p*(PI/5-e/2)+q*(PI/5-l/2)
    check(larger(slope.x,"-.065"),"area coefficient")
    f = (half(data(l,e),u,v,w,h,p,q)+F(bottom,1+h)/2
         +w*(alpha+(h-d)*K-sq(w)*T)-penalty(y))
    return positive(f.h)/R


if __name__=="__main__":
    from pathlib import Path
    import re
    values = reference()
    header = Path(__file__).with_name("five_interval.hpp").read_text()
    limits = dict(re.findall(r"(\w+)=reference\((-?\d+)LL\)", header))
    for key,x in zip(("pi","u0","v0","h0","l0","e0","p0","q0","alpha","g0"),[PI,*values]):
        check((x-val(Q(int(limits[key]),10**15))).norm()<Q("1e-14"),"C++ center "+key)
    print("Disk reference",*(digits(x,14) for x in values))
    print("Local pivot",local(Q(".00025")))
