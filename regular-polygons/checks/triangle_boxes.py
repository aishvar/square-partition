#!/usr/bin/env python3
"""Closed-box cover for the triangular four-region estimate.

Only the trial price is chosen by floating point. Each acceptance test uses
integer intervals with directed rounding. The grid is not a sampling test.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import asin, sqrt
from triangle_local import solution, ROOT3, BETA, DEBIT, LIMIT, RADIUS, polynomials
from four_common import R, Q, val, box, larger, smaller, check, square, I, low, high, split
from six_local import COEFF


def coeffs(deg):
    # Coefficients of the loss in the primitive. The final term bounds
    # the entire remaining series since consecutive ratios are below .7.
    return [val(-COEFF[i]*(Q(10,3) if i==deg else 1)).hi for i in range(deg,0,-1)]


SETS = list(map(coeffs,(6,12,24,50)))
CUT=val(".6")
MAXS=val("1.6")
HALF=val(".58")


def lower_F(d,w):
    # d is nonnegative. Use only the upper endpoint of (wd)^2.
    z=square(w*d).hi
    check(0<=d.lo and 10*z<=7*R,"primitive domain")
    idx=0 if z*12<R else 1 if z*4<R else 2 if z*2<R else 3
    loss=0
    for c in SETS[idx]:
        loss=-(-(c+loss)*z//R)
    y=d.lo*(R-loss)//R
    return I(y,y)


def central(u,t):
    if u.lo<=0:
        return low(u)
    if u.lo<=LIMIT.lo:
        return lower_F(low(u),2*t)
    return lower_F(LIMIT,2*t)+(1-4*square(t*LIMIT)).sqrt()*(u-LIMIT)


def trial(r,s,t):
    # The derivative in p is G minus the sum of two signed caps.
    def h(w,d):
        y=w*d
        if abs(y)<1e-5:
            return d*d*y/3
        return (asin(y)-y*sqrt(1-y*y))/(2*w*w)
    a,b,t0,t1=map(lambda x:x/R,(r.hi,s.hi,t.lo,t.hi))
    tbar=(t0+t1)/2
    l=max(-.849999,-1.199999-t0,t1-.829999/a,-t0-.829999/b)
    u=min(.849999,1.199999+t0,t0+.829999/a,-t1+.829999/b)
    if l>u:
        return None
    r,s=(r.lo+r.hi)/(2*R),(s.lo+s.hi)/(2*R)
    G=3*sqrt(3)/4-(r*r+4*r*s+s*s)/(2*sqrt(3))
    for j in range(27):
        p=(l+u)/2
        if G>h(p-tbar,r)+h(p+tbar,s):
            l=p
        else:
            u=p
    return val(Q(round(10**10*(l+u)/2),10**10))


def admissible(r,s,p,t):
    return (p.norm()<=Q(".85") and p.norm()+t.norm()<=Q("1.20") and
            ((p-t)*r).norm()<=Q(".83") and ((p+t)*s).norm()<=Q(".83"))


def run():
    (r0,s0,u0,p0,t0),objective=solution()
    def shift(z):
        return I(max(CUT.lo,z.lo),max(CUT.hi,z.hi))-s0
    def price(z):
        return t0+BETA*shift(z)
    lim=price(box(0,MAXS))
    check(lim.within("-.533","-.312") and
          larger((1-4*square(lim*LIMIT)).sqrt(),".75"),"central derivative")
    check(smaller(val(".58")+DEBIT+2*BETA*(ROOT3-u0),"1.35"),"z cost")

    @lru_cache(maxsize=40000)
    def base(ir,js):
        r,s=I(ir,ir),I(js,js)
        u=(3-2*r-s)/ROOT3
        G,H=polynomials(r,s)
        return r,s,u,G,H

    @lru_cache(maxsize=40000)
    def vertex(ir,js,kz):
        r,s,u,G,H=base(ir,js)
        z=I(kz,kz)
        t=price(z)
        return (central(u,t)+t*H+HALF*square(s-z)+
                (-2*t*(u-u0)-DEBIT*shift(z))*(s-z))

    costs=tuple(map(val,(".35",".93","1.35")))
    def accept(B):
        r,s,z=B
        t=price(z)
        p=trial(r,s,t)
        if p is None or not admissible(r,s,p,t):
            return False
        penalty=sum(c*square(high(v)-low(v))/4 for c,v in zip(costs,B))
        target=objective.hi+penalty.hi
        for ir,js,kz in product(*[(v.lo,v.hi) for v in B]):
            r,s,u,G,H=base(ir,js)
            z=I(kz,kz)
            t=price(z)
            value=lower_F(r,p-t)+lower_F(s,p+t)+p*G+vertex(ir,js,kz)
            if value.lo<=target:
                return False
        return True

    count=Counter()
    todo=[(box(0,1),box(0,MAXS),z) for z in (box(0,CUT),box(CUT,MAXS))]
    while todo:
        B=todo.pop()
        r,s,z=B
        other=2*z-s
        if (smaller(other,0) or larger(other,MAXS) or
            larger(s-z,LIMIT) or larger(z-s,LIMIT)):
            count["outside"]+=1
        elif all((v-v0).norm()<=RADIUS for v,v0 in zip(B,(r0,s0,s0))):
            count["local"]+=1
        elif accept(B):
            count["global"]+=1
        else:
            i=max(range(3),key=lambda j:B[j].hi-B[j].lo)
            check(B[i].hi-B[i].lo>10**31, f"unresolved box {B}")
            for v in split(B[i]):
                todo.append(B[:i]+(v,)+B[i+1:])
    print("Triangle. Closed boxes covering the two strips",dict(count))


if __name__=="__main__":
    run()

