#!/usr/bin/env python3
"""Finite honeycomb bound for regular polygons. No external packages.

All box coordinates and rounded coefficients are multiples of 10^-8.
The initial transcendental constants use the 10^-44 interval routines.
The same inequality has to hold at all vertices of an accepted box.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt
from typing import NamedTuple

from four_common import PI, Q, R as UNIT, box, check, cos, larger, smaller, tan, trig, val

R = 10**8
PI_LO = 314159265
C = 186120971                     # floor(R * 12**(1/4))
H = 2*(C+1)                       # round H up
GAMMA = 8*R//100
PRICE = 1559*R//10000
LAST = 16
STEPS = 24
WEIGHTS = (10,14,5,40)


def ceil(n, d):
    return -(-n//d)


def grid(x):
    y = Q(x)*R
    check(y.denominator == 1, "non-grid input")
    return y.numerator


def lower(x):
    return x.lo*R//UNIT


@cache
def weights(N, j):
    """Pairs (rho, K) rounded down for j equally weighted chords."""
    check(3 <= N < LAST and 1 <= j < N, "polygon weights")
    result = []
    for i in range(STEPS+1):
        if j==2 and i==STEPS:
            continue  # u=0 and v=pi/2 give K=0
        u = PI*(Q(STEPS-i,N)+i*max(0,Q(2-j,2*(N-j))))/STEPS
        v = (PI-(N-j)*u)/j
        s,c = trig(u)
        a,b = trig(v)
        rho = 1-b/c
        K = (N-j)*s/c+j*b*a/(c*c)
        # u and v are exact rational multiples of pi, 0 <= u <= v <= pi/2.
        r, k = max(0,lower(rho)), lower(K)
        check(0 <= r <= R and k>0, "profile constant")
        result.append((r,k))
    return tuple(result)


def scalars():
    check(lower(PI)==PI_LO, "pi")
    check(C**4 < 12*R**4 < (C+1)**4, "fourth root")
    c = box(Q(C,R),Q(C+1,R))
    g = Q(GAMMA,R)
    check(larger(PI/(c*c),".906"), "two-edge cutoff")
    check(larger(2*PI.sqrt()/5,c/10), "tiny interior cells")
    check(larger(2*(val(2)/(3*val(3).sqrt())).sqrt()/5,c/10), "tiny wall cells")
    check(larger(2*PI.sqrt()-c,(2*c+4*g)/Q("2.5")), "negative sum")
    check(larger(Q(".9")*Q("4.5"),2*c+4*g), "long wall")
    # Concave estimates in alpha and t. For a positive clipped edge use
    # alpha+1-2t. For the large-area case in the turning convention use 3.
    for alpha in (0,1):
        rhs = 2*c*alpha+3*g+Q(".45")
        check(larger(2*(PI*alpha).sqrt()+c/2,rhs), "positive sum")
        for t in (Q("-2.5"),Q(".5")):
            check(larger(2*(PI*(alpha+1-2*t)).sqrt()+c*t,rhs), "positive cap")
        for t in (Q("-2.5"),0):
            check(larger(2*(PI*(alpha-2*t)).sqrt()+c*t,
                         2*c*alpha-9*g+Q(".45")), "large edge count")
    for t in (Q("-2.5"),0):
        check(larger(2*(PI*(3-2*t)).sqrt()+c*t,2*c+3*g+Q(".45")), "large area")
    # One tangent covers m >= 7 and n >= 6 in the relative profile.
    b = tan(PI/7)/(PI/7)
    v = val(".792366")
    s,d = trig(v)
    value = v*d/(b*s)+v*v-v*PI/3
    slope = (d/s-v/(s*s))/b+2*v-PI/3
    for t in (val(0),PI/2):
        check(larger(24*(value+slope*(t-v))/PI,4), "relative profile")
    # Multiple wall incidences and the isolated outer cycle.
    q = 1-c/(2*PI.sqrt())
    check(larger(8*q,2*c), "large perimeter")
    for p in (4,8):
        check(larger(val(".9")*p+Q(".4")-c*p*p/(8*PI)+c/2,2*c), "multiple wall edges")
    check(larger(Q(".9")*2*(6*PI).sqrt(),2*c+6*g), "isolated outer cycle")
    # Angular estimates for one or more complete turns inside the wall path.
    check(smaller(trig(2*PI/7)[0]/8,".098"), "single corner")
    check(smaller(val(1)/(2*PI),".16"), "wall cap")
    check(smaller((PI/6).sqrt()*3/(12*val(8).sqrt()),".064"), "at least three corners")
    check(smaller((PI/6).sqrt()*2/(12*val(3).sqrt()),".0697"), "two corners")
    check(smaller(PI/7,".45"), "side angle")
    # For y=x^2, (1-y/2+y^2/24)^3 <= (1-.7y)^2 on 0 <= x <= .45.
    # The difference divided by y is bounded below by the indicated sum.
    y = Q(".45")**2
    check(Q(".1")-Q(".385")*y-Q(7,192)*y**3-Q(1,13824)*y**5>0,
          "cosine power")
    check(Q(".7")*Q("2.25")**2 > Q("3.5"), "two-corner correction")
    check(Q(8**3,6)>85 and Q(3*8**5,40)>2400, "one-corner angle")
    check(Q("4.5")**3/3>30 and (30-Q(3,6)*Q("3.2")**3)*Q(".16")**2<Q(".6")
          and 30*Q(".16")**2<1, "many-corner angle")
    # The local box at the only possible equality for an interior hexagon.
    rho, K = weights(6,1)[12]
    check(rho>grid(".45") and K>grid("2.74"), "special chord")
    check(smaller(c*Q("2.02"),"3.76"), "local perimeter")
    check(larger(2*val(Q("2.74")*Q(".97")).sqrt()+Q(".45")*Q("1.2"),"3.76"),
          "local edge length")
    check(6>Q("1.2")**2*Q("3.76"), "local chord loss")
    check(smaller(2*c/((1+val(".97").sqrt())*(1+val(".97").sqrt())),1),
          "local quadratic")
    # Final constants, including the reduction to small counts.
    check(smaller(2*PI*Q(PRICE,R),".98"), "total turn")
    check(larger(Q(".06")*2*(6*PI).sqrt(),".50"), "universal wall gain")
    check(larger(Q(".90")*Q(".964"),val(3).sqrt()/2), "small counts")
    print("Elementary constants, weighted chords and relative profile passed.")


class Corner(NamedTuple):
    p: int     # upper bound on the perimeter threshold
    w: int     # wall length
    d: int     # lower tangent to the wall chord deficit
    x: int     # lower bound on area of the joined chords
    a: int     # capped area
    t: int     # signed internal sum


def corners(bounds,N,j,case):
    """case = 0 for flat marks, 1 or 2 for the turning estimates."""
    z0 = sum(bounds[3])//2
    for a,t,w,z in product(*bounds):
        charge = deficit = 0
        if case:
            # Tangents to the convex powers at z0. Keep charge in units R^-2.
            charge = PRICE*(8 if case==1 else 9)*z
            charge += PRICE*(85 if case==1 else 30)*z0*z0*(3*z-2*z0)//R**2
            if case==1:
                charge += PRICE*2400*z0**4*(5*z-4*z0)//R**4
            deficit = (8 if case==1 else 6)*w*z0*(2*z-z0)//R**2
        p = ceil(H*a+GAMMA*(6-N-j)*R+(R//10)*w-charge-(C+(t<0))*t,R)
        x = a-t-ceil(z*w*w,R**2)
        yield Corner(p,w,deficit,x,a,t)


def polygon(N,j,cs):
    """Check one common weighted polygon inequality across the box."""
    xmin = min(c.x for c in cs)
    if N==2:
        return "two edges" if xmin>0 else None
    if xmin<0 or N>=LAST:
        return None
    opts = weights(N,max(1,j))

    def proves(data):
        for rho,K in opts:
            if all(4*K*x*R**2>=max(0,R*p-rho*w-(R-rho)*d)**2
                   for p,w,d,x in data):
                return True
        return False

    if proves([c[:4] for c in cs]):
        return "chords"
    pmax = max(c.p for c in cs)
    V = max(c.p-c.w for c in cs)
    # The same inequality with a single distinguished internal edge bounds
    # each internal path's length, before taking the chord deficit.
    e = min(ceil((pmax-isqrt(4*K*xmin))*R,rho)
            for rho,K in weights(N,1) if rho)
    if min(e,V)<=0:
        return "empty"
    e = min(e,V)
    t0 = (min(c.t for c in cs)+max(c.t for c in cs))//2
    data = []
    for p,w,d,x,a,t in cs:
        loss = 6*R**2*t0*(2*t-t0)//(V*e*e)
        data.append((p-loss,w,d,x))
    if proves(data):
        return "chords with internal loss"


def accept(N,j,case,bounds):
    if case==2:
        z = bounds[3][0]
        # The right side of the cap bound decreases with z.
        upper = max(grid(".064")*R**2,grid(".0697")*(R**2-7*z*z//2))
        if z*R**3 > upper*bounds[2][1]:
            return "cap exclusion"
    if N==6 and j==0 and bounds[0][0]>=grid(".99") and max(map(abs,bounds[1]))<=grid(".02"):
        return "local"
    cs = list(corners(bounds,N,j,case))
    if case and all(max(0,c.p-c.w)**2 <= 4*R*c.a for c in cs):
        return "relative profile"
    if all(max(c.p,0)**2<=4*PI_LO*(c.a+2*max(-c.t,0)) for c in cs):
        return "reflection"
    if all(max(c.p-c.w,0)**2*R<=4*PI_LO*c.t*c.t for c in cs):
        return "truncated sum"
    if case and all(max(c.p-c.w,0)**2<=2*PI_LO*(c.x+abs(c.t)) for c in cs):
        return "wall reflection"
    return polygon(N,j,cs)


def cover(N,j,case):
    low = grid(".906") if N==2 else grid(".01") if N<=5 else 0
    ws = (0,grid("4.5")) if j else (0,)
    zs = [(0,), (0,grid(".098")), (0,grid(".16"))][case]
    todo = [((low,R),ts,ws,zs) for ts in ((-grid("2.5"),0),(0,grid(".5")))]
    counts = Counter()
    while todo:
        b = todo.pop()
        result = accept(N,j,case,b)
        if result:
            counts[result] += 1
            continue
        i = max(range(4),key=lambda i:WEIGHTS[i]*(b[i][-1]-b[i][0])
                if b[i][-1]>b[i][0]+1 else 0)
        u,v = b[i][0],b[i][-1]
        m = (u+v)//2
        check(u<m<v,f"unresolved box N={N}, j={j}, case={case}, {b}")
        todo.extend(b[:i]+(part,)+b[i+1:] for part in ((u,m),(m,v)))
    return counts


if __name__=="__main__":
    scalars()
    total = 0
    for case,j in [(0,j) for j in range(7)]+[(1,1),(2,1)]:
        counts = Counter()
        for N in range(max(2,j+1),LAST+1):
            counts.update(cover(N,j,case))
        num = sum(counts.values())
        total += num
        print("case",case,"j",j,"boxes",num,dict(counts))
    print("All",total,"boxes passed.")

