"""Interval tools shared by the four-way regular polygon checks.

The arithmetic in six_local works on an integer grid of step 10^-44.
Inputs other than interval endpoints are integers and decimal strings.
"""
from functools import cache
from fractions import Fraction as Q
from math import factorial
from six_local import check, I, UNIT as R, val, around, sq


def box(a, b):
    a, b = val(a).lo, val(b).hi
    check(a <= b, "empty interval")
    return I(a, b)


def hull(*t):
    return I(min(val(x).lo for x in t), max(val(x).hi for x in t))


def pos(x):
    return I(max(0, x.lo), max(0, x.hi))


def low(x):
    return I(x.lo, x.lo)


def high(x):
    return I(x.hi, x.hi)


def mid(x):
    m = (x.lo+x.hi)//2
    return I(m,m)


def split(x):
    return I(x.lo, mid(x).hi), I(mid(x).lo, x.hi)


def meets(x, y):
    return x.lo <= y.hi and x.hi >= y.lo


def larger(x, y):
    return val(x).lo > val(y).hi


def smaller(x, y):
    return larger(y, x)


def square(x):
    x = val(x)
    return I(0 if x.lo <= 0 <= x.hi else min(x.lo*x.lo,x.hi*x.hi)//R,
             (max(x.lo*x.lo,x.hi*x.hi)+R-1)//R)


def sub(a, b, n):
    a, b = val(a), val(b)
    for i in range(n):
        yield box(a+(b-a)*i/n, a+(b-a)*(i+1)/n)


def atan_unit(d):
    s = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(40))
    return box(s,s+Q(1,81*d**81))


PI = 16*atan_unit(5)-4*atan_unit(239)
P4, P3 = PI/4, PI/3
check(PI.within("3.1415926535897932384626433832795028841",
                "3.1415926535897932384626433832795028843"), "Machin")


def poly(C,z):
    v = C[-1]
    for x in C[-2::-1]:
        v = x+z*v
    return v


# Taylor through order 64, on arguments of magnitude at most 7.
# cos, sinc and (2t-sin(2t))/(4t^3). The last is used for |t| <= 1.
ERR = val("1e-32").hi
check(Q(7**65,factorial(65)) < Q("1e-32"),"Taylor error")
COS = [val(Q((-1)**j, factorial(2*j))) for j in range(33)]
SINC = [val(Q((-1)**j, factorial(2*j+1))) for j in range(33)]
CAP = [val(Q((-1)**j*2*4**j, factorial(2*j+3))) for j in range(27)]


@cache
def at(n):
    check(abs(n)<=7*R,"trigonometric argument")
    x = I(n,n)/8
    z = x*x
    s,c = x*poly(SINC,z)+I(-ERR,ERR),poly(COS,z)+I(-ERR,ERR)
    for _ in range(3):
        s,c = 2*s*c, c*c-s*s
    return s,c


def trig(x):
    """Enclose (sin,cos) by expansions about the midpoint."""
    x = val(x)
    m = mid(x)
    s,c = at(m.lo)
    h = (x-m).norm()
    if not h:
        return s,c
    rad = val(h*h/2).hi
    return s+(x-m)*c+I(-rad,rad), c-(x-m)*s+I(-rad,rad)


def sin(x):
    return trig(x)[0]


def cos(x):
    return trig(x)[1]


def tan(x):
    s,c = trig(x)
    return s/c


def sinc(x):
    check(x.norm()<=1,"sinc argument")
    return poly(SINC,square(x))+I(-ERR,ERR)


def cap(x):
    """(x-sin(x)cos(x))/(2sin(x)^2) including the value 0."""
    check(x.norm()<=1,"cap argument")
    p = poly(CAP,square(x))+I(-ERR,ERR)
    return x*p/square(sinc(x))


@cache
def scale(m):
    x = PI/m
    return x,tan(x)/x


def ear(psi,b):
    s,c = trig(psi)
    t = s/c
    beta = P3-psi
    h = cap(beta)
    d = (((P4-psi)*b+t)/(t+2*h)).sqrt()
    X = (1-d)/c
    p = sin(beta)/d
    E = X+2*d/sinc(beta)
    offset = -s*X+d*tan(beta/2)
    return E,X,p,offset,d,h


def digits(x, places=12):
    return tuple(round(v/R,places) for v in [x.lo,x.hi])

