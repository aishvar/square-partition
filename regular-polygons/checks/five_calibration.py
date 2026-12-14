#!/usr/bin/env python3
"""A global five-leaf comparison, allowing unequal areas and any wall choices.

The reference data give positions and lengths, not estimates of the optimum.
The signed-area and geodesic inequalities are in the companion note.
"""
import json
from functools import cache
from itertools import combinations
from pathlib import Path
from four_common import (Q,I,R,PI,val,check,larger,smaller,poly,square,digits,
                         trig,tan,sinc)
from five_metric import A_COEF, CAP_COEF, derivative


def constants():
    x = PI/9
    t = tan(x)
    c = x/t
    check(larger(c,".959") and smaller(t,".365") and larger(c.sqrt(),".979"),
          "angular and radial ranges")
    check(smaller((c*(1+square(t))).sqrt(),"1.0423") and smaller((t/x).sqrt(),"1.022"),
          "circumradius and scale")
    r = val(".9")
    f = r/(1-square(r))
    D = (1+square(r))/square(1-square(r))
    R0 = val("1.0423")
    check(smaller(f+D*(R0-r),R0/(square(R0)-1)),"tangent on exterior")
    k = val(".55")/(1-square(".55"))
    check(smaller(k,".8") and smaller(square(val(".8")/f),".03"),"momentum")
    def integr(z):
        return (val(1)/f-val(1)/(f+D*(val(z)-r)))/D
    p = val(1)/r+2*r-r*square(r)/3-val(8)/3
    lo,hi = integr(".979"),integr("1.0423")
    check(larger(lo,val("1.016")*p) and smaller(val("1.016")*hi-p,".0013"),
          "angular continuation")
    check(smaller(val(1)/val(".97").sqrt(),"1.016")
          and smaller(val(1)/(val(".97").sqrt()*(1+val(".97").sqrt())),".513"),
          "square-root coefficients")
    check(larger(lo/2,val(".513")*p) and
          smaller(val(".0423")+val(".513")*square(".8")*hi,".045"),"length continuation")
    check(larger(val(".979")/(1+(1+square(".365")).sqrt()),".47"),"wall radius")
    C = val(".85")/(val(".45")*square(".45"))
    check(smaller(C,10) and smaller(val("1.25")*val(".85"),"1.063"),"shifted remainder")
    check(smaller(val(".25")+100*square(".041"),".47") and
          smaller(square(".041")+val(".0013")+100*square(".0013"),".0032"),
          "absorb the initial offset")
    check(Q(".35")**50/(1-Q(".35"))<Q("1e-21"),"series tails")


def cap(z,coefs=CAP_COEF):
    # cap(z) and asin(z). Signed power series with interval tails.
    v = square(z)
    check(smaller(v,".35"),"circle parameter")
    err = val("1e-21").hi
    return z*(poly(coefs[:50],v)+I(-err,err))


def direction(angle):
    s,c = trig(angle)
    return c,s


def cross(X,Y):
    return X[0]*Y[1]-X[1]*Y[0]


def plus(X,v,t):
    return X[0]+v[0]*t,X[1]+v[1]*t


def position(X,angle):
    """Outward ray in physical coordinates. Return momentum and phase."""
    r2 = square(X[0])+square(X[1])
    e = direction(angle)
    k = cross(X,e)/(1-r2)
    # N = (X+e)/(1+conj(X)*e), the right-angle point on the unit circle.
    a,b = 1+X[0]*e[0]+X[1]*e[1],cross(X,e)
    x,y = X[0]+e[0],X[1]+e[1]
    q = square(a)+square(b)
    N = (a*x+b*y)/q,(a*y-b*x)/q
    d = (square(N[0]-X[0])+square(N[1]-X[1])).sqrt()
    u = -k*d
    theta = cap(u,A_COEF)
    check(theta.norm()<1,"turn")
    L = d/sinc(theta)
    omega = cross(X,N)+square(d)*cap(u)
    return angle+2*theta-omega,L,k,r2.sqrt()


def reference(row):
    w,h,t,B,C = [val(Q(z,10**6)) for z in row]
    Z = w,h
    T = t-PI/2
    cells = [position(Z,T)]
    rz = square(w)+square(h)
    for j,length in enumerate((B,C),1):
        check(larger(length,0) and smaller(rz.sqrt()+length,".9"),"inner link")
        theta = T+2*j*PI/3
        k = cross(Z,direction(theta))/(1-rz)
        u = -k*length
        check(u.norm()<1,"short link")
        d = length*sinc(u)
        X = plus(Z,direction(theta+u),d)
        phase = cross(Z,X)+square(d)*cap(trig(u)[0])
        for a in (-1,1):
            b,L,p,r = position(X,theta+2*u+a*PI/3)
            cells.append((b-phase,L,p,r))
    beta,ls,ks,rs = zip(*cells)
    check(all(smaller(r,".55") for r in rs),"reference radius")
    d = B+C+sum(ls)-val(".0032")*sum(square(r/(1-square(r))) for r in rs)
    c = tuple(val("1.063")/((1-r)*square(1-r)) for r in rs)
    return d,beta,ks,c


def simplexes():
    for n in range(1,5):
        for donors in combinations(range(5),n):
            receivers = sorted(set(range(5))-set(donors))
            for steps in combinations(range(3),n-1):
                s = []
                i = j = 0
                for t in range(4):
                    s.append(tuple(Q(int(h==receivers[j])-int(h==donors[i]))
                                   for h in range(5)))
                    if t in steps:
                        i += 1
                    else:
                        j += 1
                yield tuple(s)


@cache
def angles(a):
    out = [val(0)]
    for v in a[:4]:
        out.append(out[-1]+2*(1+v)*PI/5)
    return out


@cache
def gain(d):
    first = val(".421")*val(max(Q(".012"),d)).sqrt()
    if d<=Q(".5"):
        return first
    second = val(".3478")*(val(".5").sqrt()+val(d-Q(".5")).sqrt())
    # Use the first curve through .53, the second from .53 onwards.
    # At the shared endpoint use the smaller lower value.
    knot = Q(".53")
    if d==knot:
        return min(first,second,key=lambda x:x.lo)
    return first if d<knot else second


def compare(row,ang,penalty):
    d,b,k,c = row
    diff = [x-y for x,y in zip(ang,b)]
    mean = sum(g*t for g,t in zip(diff,c))/sum(c)
    term = d+sum(p*(g-mean)-t*square(g-mean) for g,t,p in zip(diff,c,k))
    return min(term,5+val("1.022")*(term-5),key=lambda x:x.lo)+penalty


def verify():
    rows,program = json.loads(Path(__file__).with_name("five-references.json").read_text())
    ref = [reference(row) for row in rows]
    @cache
    def test(i,d,v):
        q = compare(ref[i],angles(tuple(d*x for x in v)),gain(d))
        check(larger(q,"4.860"),f"reference {i} {d} {v} {digits(q)}")
        return q.lo
    grid = list(map(Q,("0",".012",".16",".34",".50",".53",".61")))
    worst,n,cnt = 10*R,0,0
    for s in simplexes():
        for a,b in zip(grid,grid[1:]):
            stack = [(a,b,s)]
            while stack:
                l,u,S = stack.pop()
                v = program[n]
                n += 1
                if v>=0:
                    cnt += 1
                    worst = min(worst,min(test(v,d,z) for d in (l,u) for z in S))
                elif v==-1:
                    h = (l+u)/2
                    stack.extend([(l,h,S),(h,u,S)])
                else:
                    i,j = divmod(-v-2,4)
                    check(0<=i<4 and i!=j,"simplex split")
                    mid = tuple((x+y)/2 for x,y in zip(S[i],S[j]))
                    for t in (i,j):
                        stack.append((l,u,S[:t]+(mid,)+S[t+1:]))
    check(n==len(program),"unused branch")
    check(worst>val("4.8607").hi, "quoted global bound")
    print(len(ref),"reference trees,",cnt,"prisms, minimum",worst/R)
    initial = reference([0,-109268,0,251431,251431])
    local = min(compare(initial,angles(tuple(d*t for t in z)),val(".421")*val(d).sqrt()).lo
                for d in (Q(0),Q(".012")) for s in simplexes() for z in s)
    check(local>val("4.8294").hi,"quoted local bound")
    print("All errors below .012, minimum",local/R)


if __name__=='__main__':
    constants()
    derivative()
    verify()
