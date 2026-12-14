#!/usr/bin/env python3
"""Global check of the half-wheel inequality, standard Python only.

All tests accepting a box use exact integers. Binary floating point is
used only to suggest two prices and two slopes. The mathematical tests
are valid for *any* proposed values passing the indicated checks.
Coordinates, price proposals, and the lower bounds use units of 10^-18.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import asin, hypot, isqrt, sqrt

import six_local as loc
from six_local import check


R = 10**18
R2 = R*R
# floor the reference constants checked by rational interval arithmetic
def fixed(x):
    return int(Q(x)*R)


def reference(x):
    a = x.lo*R//loc.UNIT
    check(x.hi*R <= (a+1)*loc.UNIT, "reference interval")
    return a


ROOT, VALUE = loc.root_box()
loc.model(ROOT, VALUE)
CENTRE, PARAMS = loc.data(ROOT)
P, M, N0, A0, T0 = map(reference, PARAMS)
ORIGIN = tuple(map(reference, CENTRE))
A, Z = ORIGIN[:2]
S = reference(loc.S)
H = S//2
# Each estimated constant has error at most 1/R, including H.
check(H*loc.UNIT <= loc.H.lo*R <= loc.H.hi*R <= (H+1)*loc.UNIT, "half side")
TARGET = fixed("3.600684093823")
check(VALUE.hi*R < TARGET*loc.UNIT, "target")
# The 10^-12 reserve exceeds the reference and rounding errors.
GOAL = TARGET + 10**6
WEIGHT = (10,14,12,18,14,12,16)
CUT = fixed("1.95")
KINK = fixed(".4")
CAP1, CAP2 = fixed("1.26"), fixed(".88")
MINU, MAXU, MAXL = fixed("1.309"), fixed("2.45"), fixed(".545")
LC = fixed(".0019")
LOCAL = Q(".002")
check(LC+2 < R*LOCAL, "local inclusion")
loc.positive(loc.local_hessian(ROOT, LOCAL))


def side(z):
    return N0+9*(min(z,CUT)-Z)//10


# Lower bounds for d G((td)^2) using an integer upper bound for 1-G.
BITS = 55
UNIT = 1 << BITS


def coefficients(n):
    b = Q(1,6)
    table = []
    for k in range(1,n+1):
        # Sum the entire remaining tail into the last coefficient. The
        # ratios are below 1 and the evaluation argument is at most .7.
        term = b*UNIT*(Q(10,3) if k == n else 1)
        table.append(-(-term.numerator//term.denominator))
        b *= Q((2*k-1)*(2*k+1),(2*k+2)*(2*k+3))
    return table[::-1]


SHORT, MEDIUM, LONG = (coefficients(k) for k in (8,15,34))


@lru_cache(maxsize=100000)
def F(d, t):
    """Lower bound for F_t(d) or its linear extension for d < 0."""
    if d <= 0:
        return d
    z = ((t*d)**2 << BITS)//(R2*R2)+1
    check(10*z <= 7*UNIT, "primitive domain")
    loss = 0
    for coeff in SHORT if z <= UNIT//12 else MEDIUM if z <= UNIT//3 else LONG:
        loss = ((loss+coeff)*z >> BITS)+1
    return (d*(UNIT-loss)) >> BITS


# The following three routines only propose numbers for the proof.
def trial_F(d,t):
    z = d*t
    if abs(z) < .0001:
        return d*(1-z*z*(1/6+z*z/40))
    z = min(.999,max(-.999,z))
    return (asin(z)/t+d*sqrt(1-z*z))/2


def deriv(d,t):
    z = d*t
    if abs(z)<.001:
        return -d*d*z*(1/3+z*z*(.1+3/56*z*z))
    return (d*sqrt(max(0.,1-z*z))-trial_F(d,t))/t


def trial_prices(l,r,m):
    a,z,w,x,y,u,v = (t/R for t in m)
    s,h,p0,M0 = S/R,H/R,P/R,M/R
    def curv(d,t):
        return d**3*(1/3+(d*t)**2*(.30+(d*t)**2*.60))
    def clip(x,lo,hi):
        return max(lo,min(hi,x))
    t3 = min(1.78,.824/max(.0001,s-l[5]/R))
    t4 = min(1.60,.824/max(.0001,h-l[4]/R))
    t5 = min(.90,.412/max(.0001,r[0]/R))
    pl,pu = max(-.9,M0-1.26,p0-t5),min(1.30,M0+1.26,p0+t5)
    ql,qu = max(-.9,M0-1.65,side(r[1])/R-t3),min(1.30,M0+1.65,side(l[1])/R+t3)
    ca,cb = 1-(a+x)*(y-w)/2-x*(h-y),1-(x+u)*(v-y)/2-s*(h-v)+x*(h-y)
    p,q,n = p0,clip(0.,ql,qu),side(m[1])/R
    i,j = min(.63,hypot(x-a,y-w)/2),min(.44,hypot(u-x,v-y)/2)
    for _ in range(3):
        d = deriv(h-y,p-q)
        j1 = ca+deriv(a,2*(p-p0))+d+2*deriv(i,p-M0)
        j2 = cb+deriv(s-u,q-n)-d+2*deriv(j,q-M0)
        b = curv(h-y,p-q)
        h1 = 2*curv(a,2*(p-p0))+b+2*curv(i,p-M0)+.02
        h2 = curv(s-u,q-n)+b+2*curv(j,q-M0)+.02
        den = h1*h2-b*b
        p = clip(p+(j1*h2+j2*b)/den,pl,pu)
        q = clip(q+(j2*h1+j1*b)/den,ql,qu)
        if abs(p-q)>t4:
            diff = t4 if p>q else -t4
            q = clip((h1*(p-diff)+h2*q)/(h1+h2),max(ql,pl-diff),min(qu,pu-diff))
            p = q+diff
    p = clip(p0+.55*(p-p0),pl,pu)
    q = clip(.55*q,max(ql,p-t4),min(qu,p+t4))
    return round(p*R), round(q*R)


def radii(l,r,i,j,k,o,cap):
    x0,x1,y0,y1 = l[k]-r[i],r[k]-l[i],l[o]-r[j],r[o]-l[j]
    lo2 = max(0,x0,-x1)**2+max(0,y0,-y1)**2
    hi2 = max(x0*x0,x1*x1)+max(y0*y0,y1*y1)
    # Round to even integers so that half chords are exact.
    return (isqrt(lo2)//2)*2, min(cap,(isqrt(hi2)//2+1)*2)


def plane(span,t,x,y):
    """Affine lower bound for 2 F_t(|x,y|/2), with arbitrary slope."""
    l,r = span
    if l==r:
        return 0,0,2*F(l//2,t)
    # Suggest a slope near the secant and midpoint direction.
    ratio = 2*(trial_F(r/(2*R),t/R)-trial_F(l/(2*R),t/R))/((r-l)/R)
    k = ratio*R/max(1.,hypot(x,y))
    a,b = round(k*x),round(k*y)
    # Rigorous from here. Use the chord endpoints and concavity.
    length = isqrt(a*a+b*b)+1
    c = min(2*F(d//2,t)-((d*length)//R+1) for d in (l,r))
    return a,b,c


def prices_ok(l,r,p,q):
    # Reserves of 1000 units absorb
    # all reference rounding before checking the analytic limits.
    if not (-9*R//10 <= min(p,q) <= max(p,q) <= 13*R//10):
        return False
    e = 1000
    if 100*(abs(p-P)+e)>91*R or 100*abs(p-q)>161*R:
        return False
    if 100*(abs(p-M)+e)>127*R or 100*(abs(q-M)+e)>166*R:
        return False
    if 200*(abs(p-P)+e)*r[0] > 83*R2 or 100*abs(p-q)*(H+e-l[4])>83*R2:
        return False
    for z in l[1],r[1]:
        d = abs(q-side(z))+e
        if 100*d > 179*R or 100*d*(S+e-l[5]) > 83*R2:
            return False
        if 100*(abs(side(z)-M)+e) > 58*R:
            return False
    return True


def certify(l,r,m,high,wp,pr):
    p,q = trial_prices(l,r,m)
    if not prices_ok(l,r,p,q):
        return False
    tx,ty,tc = plane(wp,p-M,m[3]-m[0],m[4]-m[2])
    ux,uy,uc = plane(pr,q-M,m[5]-m[3],m[6]-m[4])
    # Replace .84(u-z)^2 with its tangent at dl. Scale the scalar
    # expression by 2 R^3 throughout the vertex calculation.
    dl = m[5]-m[1]
    const = (2*(tc+uc+p+q)+M)*R2-2*q*S*H-168*R*dl*dl//100
    ends = (l,r)
    fa = [(F(a,2*(p-P))*R-2*tx*a)*R for a in (l[0],r[0])]
    fy = [2*R*(F(H-y,p-q)*R+(ty-uy)*y) for y in (l[4],r[4])]
    w0,w1 = l[2],r[2]
    gap = (r[1]-l[1])**2
    goal = GOAL*2*R2
    for z in l[1],r[1]:
        n = side(z)
        base = const+n*R2-336*R*z*dl//100
        vu = []
        for v in l[6],r[6]:
            # Subtract the positive part of the z^2 coefficient times
            # (width/2)^2. Round this nonnegative correction up.
            correction = 0 if high else (max(0,90*v+8*R)*gap+199)//200
            vu.append(2*R2*F(v,M-n)+2*(uy*R+(q-n)*S+(n-M)*z)*v-correction)
        ru = []
        for u in l[5],r[5]:
            ru.append(2*R2*F(S-u,q-n)+2*R*(ux+168*dl//100)*u)
        for ai,ep in enumerate(ends):
            a = ep[0]
            alpha = A0+(145*(a-A)+10*(min(z,CUT)-Z))//100
            tau = T0-(30*(a-A)+8*(min(z,CUT)-Z))//100
            for x in l[3],r[3]:
                b = (M-p)*(a+x)
                wm = 2*R*(alpha-ty)-b
                t0 = base+fa[ai]+2*((tx-ux)*R+(q-p)*H)*x+min(wm*w0,wm*w1)
                for ui,eu in enumerate(ends):
                    u = eu[5]
                    d = (M-q)*(x+u)
                    b1 = b-d-2*(q-p)*x
                    yterm = min(fy[0]+b1*l[4],fy[1]+b1*r[4])
                    vterm = min(vu[0]+d*l[6],vu[1]+d*r[6])
                    if t0+ru[ui]+yterm+vterm+2*R*tau*(u-z) < goal:
                        return False
    return True


def verify(high,wl,wr):
    first = (0,CUT if high else fixed("1.429"),wl,fixed(".429"),fixed(".374"),MINU,fixed("-.506"))
    last = (fixed(".8"),MAXU if high else CUT,wr,fixed("2.06"),fixed("1.225"),MAXU,fixed("1.225"))
    todo = [(first,last)]
    outside = local = proven = 0
    while todo:
        l,r = todo.pop()
        if (l[5] > 2*r[1]-MINU or r[5] < 2*l[1]-MAXU
                or max(l[5]-r[1],l[1]-r[5])>MAXL):
            outside += 1
            continue
        wp = radii(l,r,0,2,3,4,CAP1)
        pr = radii(l,r,3,4,5,6,CAP2)
        if wp[0]>wp[1] or pr[0]>pr[1]:
            outside += 1
            continue
        if all(max(hi-v,v-lo)<=LC for lo,hi,v in zip(l,r,ORIGIN)):
            local += 1
            continue
        m = tuple((x+y)//2 for x,y in zip(l,r))
        if certify(l,r,m,high,wp,pr):
            proven += 1
            continue
        _,i = max((w*(y-x),i) for i,(w,x,y) in enumerate(zip(WEIGHT,l,r)))
        check(r[i]-l[i]>10**10, f"uncertified box {l}, {r}")
        todo.append((l,r[:i]+(m[i],)+r[i+1:]))
        todo.append((l[:i]+(m[i],)+l[i+1:],r))
    print(f"high={int(high)} w=[{wl/R:g}, {wr/R:g}]: {outside} excluded, {local} local, {proven} certified.",flush=True)
    return outside,local,proven


if __name__ == "__main__":
    results = [verify(high,l,r) for high in (True,False)
               for l,r in ((fixed("-.886"),-KINK),(-KINK,KINK),(KINK,fixed("1.225")))]
    print("Half-wheel inequality passed. Excluded, local, certified:", *map(sum,zip(*results)))

