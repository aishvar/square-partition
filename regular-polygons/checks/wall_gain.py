#!/usr/bin/env python3
"""Sharper finite honeycomb bounds with a gain for disconnected labels.

Numerical certificates for wall-gain.tex. All choices of weights and signs
are verified on whole boxes. Only integer and rational arithmetic is used.
"""
from collections import Counter
from itertools import product
from math import comb

from four_common import Q, PI, box, check, larger, smaller, scale, val, tan, trig
from regular_wall import (R, C, H, PI_LO, Corner, WEIGHTS, ceil, grid, lower, polygon)
from small_cells import TINY

# gamma, lambda, mu and the rounded-up loss 2 pi mu - 6 gamma.
FLAT = (".088",".1085","0","0")
TURN = ((".0892",".075",".101",".100"),
        (".0892",".095",".137",".326"),
        (".0892",".104",".1575",".455"),
        (".0892",".1085",".180",".596"))
KNOTS = [(grid(x),grid(y)) for x,y in
         ((0,0),(".16",".59"),(".50",".69"),(".75",".395"),(1,0))]
HEX_KNOTS = [(x,grid(y)) for (x,_),y in zip(KNOTS,(0,".55",".62",".37",0))]
B = grid("2.04")

# Lower polynomials of the wall cap ratio. Case k=4 covers k>=4.
ANGLE = [(), ((1,8),(3,85),(5,2457),(7,93622),(9,4077700),(11,192175000)),
         ((1,9),(3,30),(5,276),(7,3240)), ((1,96),(3,163),(5,754)), ((1,10),)]
LOSS = [(), ((2,8),(4,160),(6,5376),(8,219648),(10,9957376)),
        ((2,675),(4,2275),(6,15300)), ((2,6),(4,18),(6,108)), ((2,6),(4,18))]
ANGLE_UNIT = (1,1,1,10,1)
LOSS_UNIT = (1,1,100,1,1)


def profiles():
    for m in (6,7,8):
        x,b = scale(m)
        goal = Q("2.04" if m==6 else "2.1")
        for j in range(1,m//2+1):
            v = PI/2-j*x
            f = val(1) if m==2*j else v/tan(v)
            check(larger(32*(f/b+v*(v-3*PI/8))/PI, goal**2), "small polygon cut")
    b = scale(9)[1]
    v = val(".92159")
    s,c = trig(v)
    f = v*c/(b*s)+v*(v-3*PI/8)
    df = (c/s-v/(s*s))/b+2*v-3*PI/8
    for x in (0,PI/2):
        check(larger(32*(f+(x-v)*df)/PI,Q("2.1")**2), "profile tangent")


def wall_constants():
    check(smaller(trig(PI/3)[0]/8,".109"), "one turn")
    check(smaller((PI/8).sqrt()*2/(12*val(3).sqrt()),".0604"), "two turns")
    check(smaller((PI/8).sqrt()*3/(12*val(8).sqrt()),".0555"), "three turns")
    check(Q(3,4)*Q("2.25")**2==Q(243,64)>Q("3.5"), "cosine correction")
    for k,w in enumerate((8,Q("4.5"),Q("3.2")),1):
        for degree,coef in ANGLE[k]:
            j = (degree-1)//2
            check(Q(coef,ANGLE_UNIT[k])<=k*w**degree*Q(comb(2*j,j),4**j*degree),
                  "angle coefficients")
    # Expand 1-sqrt(1-F) using 2D=F+D^2 and nonnegative coefficients.
    def series(f):
        a = [Q(0)]
        for j in range(1,len(f)):
            a.append((Q(f[j])+sum(a[l]*a[j-l] for l in range(1,j)))/2)
        return a
    coeff = series([x/2 for x in series([0,64,0,0,0,0])])
    for k in range(1,5):
        if k>1:
            coeff = series([0,Q("13.5") if k==2 else 12,0,0])
        for degree,v in LOSS[k]:
            check(Q(v,LOSS_UNIT[k])<=coeff[degree//2],"wall deficits")


def small_counts():
    # Use the inradius formulas and certified side-one table floors from the companion proofs.
    from six_angles import K, AREA
    from six_finite import PRINTED as six
    from seven_finite import PRINTED as seven
    check(larger(2*(6*PI).sqrt()*Q(".0435"),".352"),"three to five sides")
    check(larger(5+2*K*AREA.sqrt(),"5.3"), "large polygon sixths")
    check(larger((val("15.68")-6)*tan(PI/6),"5.3"),"hexagon sixths")
    y = (6*tan(PI/6)).sqrt()
    for n,a,table in ((6,Q("5.3"),six),(7,Q("5.99"),seven)):
        for m,p in enumerate(table,7):
            check(larger(tan(PI/m)*(Q(p,10**10)-m),a),"small-count values")
        c = box(Q(C,R),Q(C+1,R))
        check(larger(c*val(n).sqrt(),2*Q(".935")*y) and
              larger(Q(".935")*y*y+a,c*val(n).sqrt()*y),"small-count comparison")


def scalar():
    check(C**4<12*R**4<(C+1)**4 and lower(PI)==PI_LO,"constants")
    c = box(Q(C,R),Q(C+1,R))
    for l,g,t in ((KNOTS,Q("2.1"),Q(".90")),(HEX_KNOTS,Q("2.04"),Q(".95"))):
        slopes = [Q(v-b,u-a) for (a,b),(u,v) in zip(l,l[1:])]
        check(slopes==sorted(slopes,reverse=True) and larger(2*c+slopes[-1],c/2)
              and smaller(2*c+slopes[0],"8.161"),"gain slopes")
        check(larger(2*g*val(t).sqrt(),"3.97"), "two complementary components")
        for x,y in l[1:]:
            a=val(Q(x,R))
            check(smaller(2*c*a+Q(y,R),g*(a.sqrt()+a/val(t).sqrt())), "merger gain")
    check(all(y>=z for (_,y),(_,z) in zip(KNOTS,HEX_KNOTS)),"hexagon comparison")
    mu = Q(".1085")
    gam = Q(".0892")
    q = 1-c/(2*PI.sqrt())
    check(larger((1-mu)*Q("4.5"),2*c+3*gam),"long wall")
    check(larger((1-mu)*4+q*PI.sqrt(),2*c+3*gam),"clipped sum, long wall")
    check(larger((2*PI.sqrt()-c)*Q("2.5"),2*c+4*gam),"negative sum")
    check(larger(8*q,2*c) and larger(1-q,mu),"large perimeter")
    for p in (val("3.97"),val(8)):
        check(larger((1-mu)*p+mu*Q("3.97")-c*p*p/(8*PI)+c/2,2*c),"multiple walls")
    for x,y in KNOTS:
        a=Q(x,R)
        psi=2*c*a+Q(y,R)
        check(larger(2*(PI*a).sqrt()+c/2,psi+3*gam+4*mu),"positive sum")
        for t in (Q("-2.5"),Q(".5")):
            check(larger(2*(PI*(a+1-2*t)).sqrt()+c*t,psi+3*gam+4*mu),"positive cap")
        for t in (Q("-2.5"),0):
            check(larger(2*(PI*(a-2*t)).sqrt()+c*t,psi-9*Q(".088")+Q("4.5")*mu),
                  "many edges")
    for t in (Q("-2.5"),0):
        check(larger(2*(PI*(4-2*t)).sqrt()+c*t,2*c+3*gam+Q("4.5")*mu),"large cell")
    check(larger((1-mu)*2*(8*PI).sqrt(),2*c+6*gam),"isolated wall")
    for g,l,p,z in TURN:
        check(smaller(2*PI*Q(p)-6*Q(g),z),"turn allowance")
    check(larger(2*(8*PI).sqrt(),10) and larger(Q(".0435")*10,Q(".176")*2),
          "universal estimate")
    wall_constants()
    profiles()
    small_counts()


def gain(x):
    for (a,b),(u,v) in zip(KNOTS,KNOTS[1:]):
        if a<=x<=u:
            return b+ceil((v-b)*(x-a),u-a)
    raise ValueError("area outside the knots")


def vertices(n,j,case,bounds,row):
    gamma,lam,price = row
    z0=sum(bounds[3])//2
    for z in bounds[3]:
        def tangent(terms,unit):
            return sum(d*z0**(i-1)*(i*z-(i-1)*z0)//R**(i-1) for i,d in terms)//unit
        charge=price*tangent(ANGLE[case],ANGLE_UNIT[case])
        deficit=tangent(LOSS[case],LOSS_UNIT[case])
        for a,t,w in product(*bounds[:3]):
            p=ceil(H*a+(gain(a)+gamma*(6-n-j))*R+lam*w-charge-(C+(t<0))*t,R)
            x=a-t-ceil(z*w*w,R**2)
            yield Corner(p,w,deficit*w//R,x,a,t)


def accept(n,j,case,bounds,row):
    if case>=2:
        z=bounds[3][0]
        cap = grid(".0604")*(R**2-7*z*z//2) if case==2 else grid(".0555")*R**2
        if z*R**3>cap*bounds[2][1]:
            return "cap"
    if n==6 and j==0 and bounds[0][0]>=grid(".99") and max(map(abs,bounds[1]))<=grid(".02"):
        return "local"
    cs=list(vertices(n,j,case,bounds,row))
    if case and all(max(v.p-v.w,0)**2*R<=B**2*v.a for v in cs):
        return "profile"
    if all(max(v.p,0)**2<=4*PI_LO*(v.a+2*max(-v.t,0)) for v in cs):
        return "reflection"
    if all(max(v.p-v.w,0)**2*R<=4*PI_LO*v.t*v.t for v in cs):
        return "truncation"
    if case and all(max(v.p-v.w,0)**2<=2*PI_LO*(v.x+abs(v.t)) for v in cs):
        return "wall"
    return polygon(n,j,cs)


def cover(n,j,case,row):
    lo=grid(TINY.get(n,0))
    ws=(0,grid("4.5")) if j else (0,)
    zs=(0,grid(".109" if case==1 else ".16")) if case else (0,)
    todo=[((max(lo,a),u),t,ws,zs) for (a,_),(u,_) in zip(KNOTS,KNOTS[1:]) if u>lo
          for t in ((-grid("2.5"),0),(0,grid(".5")))]
    counts=Counter()
    while todo:
        b=todo.pop()
        z=accept(n,j,case,b,row)
        if z:
            counts[z]+=1
            continue
        i=max(range(4),key=lambda i:WEIGHTS[i]*(b[i][-1]-b[i][0]))
        l,u=b[i]
        mid=(l+u)//2
        check(l<mid<u,f"unresolved {n} {j} {case} {b}")
        todo.extend(b[:i]+(s,)+b[i+1:] for s in ((l,mid),(mid,u)))
    return sum(counts.values())


def verify():
    scalar()
    expected = (
        (273,598,422,290,186,103,67),
        (318,422,1497,2094,1565,1493),
        (318,508,1454,2060,1635,1562),
        (318,552,1720,1828,1631,1564),
        (318,597,1429,1654,1537,1496))
    total = 0
    for spec,counts in zip((FLAT,*TURN),expected,strict=True):
        row=tuple(map(grid,spec[:3]))
        choices=[(j,0) for j in range(7)] if spec==FLAT else [(0,0)]+[(1,k) for k in range(5)]
        totals=[sum(cover(n,j,k,row) for n in range(max(2,j+1),15)) for j,k in choices]
        check(tuple(totals)==counts,"terminal box counts")
        total += sum(totals)
        print("lambda",spec[1],"boxes",totals,"total",sum(totals),flush=True)
    check(total==31509,"total count")
    print("All",total,"terminal boxes and scalar checks passed.")


if __name__=="__main__":
    verify()

