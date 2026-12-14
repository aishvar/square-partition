#!/usr/bin/env python3
"""Intervals for the symmetric six-region wheel and the local inequality.

No external packages. All endpoints are integers times 10^-44. This file
also exports the reference intervals checked again by the global search.
"""
from fractions import Fraction as Q
from math import isqrt

UNIT = 10**44
SEED = """0.407464909464173450010163436021657025
1.01448880455880896911416226794092284
0.669690129879524150293997221391469407
1.51818394412688011592347539694793482
0.388276066044237522383940264425851177
-0.176436766518109976463843818986824575
0.29078898818446529040411630096556295
0.470634908581129359681354207929029484""".split()
RADIUS = Q(1, 10**24)
SHORT = ".40746491 1.01448880 .66969013 1.51818394 .38827607 -.17643677 .29078899 .47063491".split()


def check(ok, message):
    if not ok:
        raise ValueError(message)


class I:
    """Closed interval with directed integer rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = val(x)
        return I(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = val(x)
        v = (self.lo*x.lo, self.lo*x.hi, self.hi*x.lo, self.hi*x.hi)
        return I(min(v)//UNIT, -(-max(v)//UNIT))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = val(x)
        check(x.lo*x.hi > 0, "division by interval containing zero")
        return self * I(UNIT**2//x.hi, -(-UNIT**2//x.lo))

    def sqrt(self):
        check(self.lo >= 0, "negative radicand")
        return I(isqrt(self.lo*UNIT), isqrt(self.hi*UNIT)+1)

    def norm(self):
        return Q(max(-self.lo, self.hi), UNIT)

    def middle(self):
        return Q(self.lo+self.hi, 2*UNIT)

    def within(self, a, b):
        return Q(a)*UNIT < self.lo <= self.hi < Q(b)*UNIT

    def __repr__(self):
        return f"[{self.lo}, {self.hi}] x 10^-44"


def val(x):
    if isinstance(x, I):
        return x
    check(isinstance(x, (int, Q, str)), "non-rational input")
    x = Q(x)*UNIT
    return I(x.numerator//x.denominator, -(-x.numerator//x.denominator))


def around(x, radius):
    return val(x)+I(-val(radius).hi, val(radius).hi)


class Jet:
    """Second-order chain and product rules, including every mixed derivative."""
    def __init__(self, x, grad, hess):
        self.x, self.g, self.h = x, grad, hess

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x+other, self.g, self.h)
        return Jet(self.x+other.x, [i+j for i,j in zip(self.g,other.g)],
                   [[i+j for i,j in zip(r,t)] for r,t in zip(self.h,other.h)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, [-x for x in self.g], [[-a for a in r] for r in self.h])

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, other):
        if not isinstance(other, Jet):
            x = val(other)
            return Jet(self.x*x, [a*x for a in self.g], [[a*x for a in r] for r in self.h])
        a, b, p, q = self.x, other.x, self.g, other.g
        indices = range(len(p))
        return Jet(a*b, [a*q[i]+p[i]*b for i in indices],
                   [[a*other.h[i][j]+b*self.h[i][j]+p[i]*q[j]+q[i]*p[j]
                     for j in indices] for i in indices])

    __rmul__ = __mul__

    def __truediv__(self, c):
        return self*(val(1)/c)

    def chain(self, y, dy, ddy):
        return Jet(y, [dy*p for p in self.g],
                   [[dy*a+ddy*p*q for a,q in zip(r,self.g)] for r,p in zip(self.h,self.g)])

    def sqrt(self):
        x = self.x.sqrt()
        return self.chain(x, val(1)/(2*x), val(-1)/(4*x*self.x))


S = val(6).sqrt()
H = S/2


def variables(box):
    n = len(box)
    return [Jet(x, [val(int(j == i)) for j in range(n)], [[val(0)]*n]*n)
            for i,x in enumerate(box)]


def sq(x):
    return x*x


# For z=(td)^2, F_t(d)=d G(z), with G=1-sum b_k z^k.
# The b_k are decreasing and below one. For |z| <= 1/4 the three tails
# after degree 80 have magnitude <= 2*81^2/4^79 < 10^-42.
COEFF = [Q(1), Q(-1, 6)]
for k in range(1, 80):
    COEFF.append(COEFF[-1]*Q((2*k-1)*(2*k+1), (2*k+2)*(2*k+3)))
POLYS = [[val(x) for x in COEFF]]
for _ in range(2):
    POLYS.append([k*x for k,x in enumerate(POLYS[-1]) if k])
check(Q(2*81**2, 4**79) < Q(1, 10**42), "tail")


def primitive(t, d):
    z = sq(t*d)
    check(z.x.norm() <= Q(1,4), "series outside local range")
    def horner(poly):
        y = poly[-1]
        for c in poly[-2::-1]:
            y = c+z.x*y
        return y+I(-100,100)
    return d*z.chain(*(horner(poly) for poly in POLYS))


def action(a,z,w,x,y,u,v,p,q,M,N,ref):
    A = (a+x)*(y-w)/2+x*(H-y)
    B = (x+u)*(v-y)/2+S*(H-v)-x*(H-y)
    C = z*v-(x+u)*(v-y)/2-(a+x)*(y-w)/2
    D = (S-z)*v
    R = (sq(x-a)+sq(y-w)).sqrt()
    J = (sq(u-x)+sq(v-y)).sqrt()
    F = primitive
    return (F(2*(p-ref),a)/2 + F(p-q,H-y) + F(q-N,S-u) + F(M-N,v)
            + 2*F(p-M,R/2) + 2*F(q-M,J/2)
            + p*(1-A)+q*(1-B)+M*(Q(1,2)-C)+N*(Q(1,2)-D))


def symmetric(box):
    a,x,y,u,v,p,M,N = variables(box)
    # The left spoke is straight; use a constant zero pressure difference.
    return action(a,u,0,x,y,u,v,p,0,M,N,p)


def inverse_midpoint(mat):
    n = len(mat)
    a = [[c.middle() for c in row]+[Q(int(j==i)) for j in range(n)]
         for i,row in enumerate(mat)]
    for i in range(n):
        scale = a[i][i]
        a[i] = [c/scale for c in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [[val(x) for x in row[n:]] for row in a]


def dot(row, col):
    return sum(x*y for x,y in zip(row,col))


def root_box():
    center = symmetric(list(map(val, SEED)))
    box = [around(x,RADIUS) for x in SEED]
    bounds = symmetric(box)
    pre = inverse_midpoint(center.h)
    # Use the interval midpoints as a fixed matrix of rational numbers.
    pre = [[val(x.middle()) for x in row] for row in pre]
    wider = [around(x,Q(1,10**7)) for x in SHORT]
    check(all(x.lo<y.lo<=y.hi<x.hi for x,y in zip(wider,box)), "nested boxes")
    large = symmetric(wider)
    for i,row in enumerate(pre):
        check(dot(row,center.g).norm() < RADIUS/4, "center residual")
        norm = sum((int(i==j)-dot(row,col)).norm() for j,col in enumerate(zip(*bounds.h)))
        check(norm < Q(1,2), "contraction")
        wide_norm = sum((int(i==j)-dot(row,col)).norm() for j,col in enumerate(zip(*large.h)))
        check(wide_norm < Q(1,2), "uniqueness on the displayed box")
    return box,bounds.x


def data(box):
    a,x,y,u,v,p,M,N = box
    D = (sq(x-a)+sq(y)).sqrt()
    alpha = y*(1-sq((p-M)*D/2)).sqrt()/D+(M-p)*(a+x)/2
    tau = (N-M)*v
    return [a,u,val(0),x,y,u,v], (p,M,N,alpha,tau)


def model(box, obj):
    a,x,y,u,v,p,M,N = box
    T = x+(1-(1-sq(p*(H-y))).sqrt())/p
    E = v+(1-(1-sq(N*(S-u))).sqrt())/N
    C = u+(1-(1-sq((M-N)*v)).sqrt())/(M-N)
    check(T.within(".987",".988") and E.within(".603",".604") and C.within("1.504","1.505"),
          "arc endpoints")
    for dx,dy,t in ((x-a,y,p-M),(u-x,y-v,M)):
        check((min(dx.lo,dy.lo)*2 > t.norm()*(sq(dx)+sq(dy)).hi),
              "arc turns past an axis")
    check(obj.within("3.60068409382249455167","3.60068409382249455168"), "objective")
    check((4+4*obj/S).within("9.87989250321382859599","9.87989250321382859600"), "unit perimeter")


def local_hessian(box, radius):
    center, (p0,M,N0,alpha0,tau0) = data(box)
    vs = variables([around(x,radius) for x in center])
    a,z,w,x,y,u,v = vs
    da,dz = a-center[0],z-center[1]
    shifts = [b-c for b,c in zip(vs,center)]
    p = p0+dot([-2,0,4,-4,2,0,1],shifts)/4
    q = dot([0,1,0,1,1,-1,3],shifts)/4
    N = N0+Q(9,10)*dz
    alpha = alpha0+Q(29,20)*da+dz/10
    tau = tau0-Q(3,10)*da-Q(2,25)*dz
    check(p.x.within("-.20","-.15") and q.x.within("-.02",".02") and
          N.x.within(".46",".48"), "local prices")
    ans = action(*vs,p,q,M,N,p0)+alpha*w+tau*(u-z)+Q(21,25)*sq(u-z)
    return ans.h


def positive(mat):
    # Symmetric elimination. Positive pivots imply positive definiteness.
    pivots = []
    while mat:
        p = mat[0][0]
        check(p.lo > 0, f"nonpositive pivot {p}")
        pivots.append(p.lo)
        mat = [[mat[i][j]-mat[i][0]*mat[0][j]/p for j in range(1,len(mat))]
               for i in range(1,len(mat))]
    return min(pivots)


if __name__ == "__main__":
    B, f = root_box()
    model(B,f)
    print("Symmetric root and objective verified.")
    print("Hessian pivot lower bound (millionths):",
          positive(local_hessian(B,Q(".002")))*10**6//UNIT)

