#!/usr/bin/env python3
"""Verify the scalar inequalities for three regions in regular polygons.

All inputs are integers or decimal strings. Endpoints are rounded OUTWARD
onto a rational grid after arithmetic operations. No floating point is used.
"""
from fractions import Fraction as Q
from math import isqrt, factorial


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def f(x):
    return x if isinstance(x, Interval) else Interval(x)


class Interval:
    scale = 10**35

    def __init__(self, a, b=None):
        a, b = Q(a), Q(a if b is None else b)
        check(a <= b, "empty interval")
        self.a = Q((a * self.scale).__floor__(), self.scale)
        self.b = Q((b * self.scale).__ceil__(), self.scale)

    def __neg__(self):
        return Interval(-self.b, -self.a)

    def __add__(self, y):
        z = f(y)
        return Interval(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-f(y))

    def __rsub__(self, y):
        return f(y) - self

    def __mul__(self, y):
        z = f(y)
        ab = [x*w for x in (self.a, self.b) for w in (z.a, z.b)]
        return Interval(min(ab), max(ab))

    __rmul__ = __mul__

    def __truediv__(self, y):
        z = f(y)
        check(z.a * z.b > 0, "division across zero")
        return self * Interval(1/z.b, 1/z.a)

    def __rtruediv__(self, y):
        return f(y) / self

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "only natural exponents")
        v = f(1)
        for _ in range(n):
            v *= self
        return v

    def __lt__(self, y):
        return self.b < f(y).a

    def __gt__(self, y):
        return self.a > f(y).b


def sqrt(x):
    z = f(x)
    def floor_root(v):
        return isqrt(v.numerator * z.scale**2 // v.denominator)
    return Interval(Q(floor_root(z.a), z.scale), Q(1 + floor_root(z.b), z.scale))


def atan_unit(d):
    a = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(36))
    return Interval(a, a+Q(1, 73*d**73))


pi = 16*atan_unit(5) - 4*atan_unit(239)


def trig(x, start):
    # Taylor polynomial up to degree 32. The derivative of order 33 is <=1.
    z = f(x)
    total = f(0)
    for j, i in enumerate(range(start, 33, 2)):
        total += (-1)**j * z**i / factorial(i)
    err = max(abs(z.a), abs(z.b))**33 / factorial(33)
    return total + Interval(-err, err)


def sin(x):
    return trig(x, 1)


def cos(x):
    return trig(x, 0)


def tan(x):
    return sin(x)/cos(x)


def small(m, lower, upper, target):
    x = pi/m
    c = x/tan(x)
    q = (m+1)//3
    beta = 2*q*x
    e = beta - 2*pi/3
    b, s = -cos(beta), sin(beta)
    C = (e-sin(e)*cos(e))/(2*sin(e)**2)
    def test(y):
        return s*y*(1+b*e*y/2) + (1+b*e*y)**2*C/e - 1/(2*c)
    lo, hi = f(lower), f(upper)
    check(test(lo) < 0 < test(hi), "root bracket")
    def cost(y):
        X = e*y
        return 1-X+2*(1+b*X)*e/sin(e)
    # Cost is affine in y.
    check(cost(lo) < target and cost(hi) < target, "target at bracket ends")
    D = sqrt((s+b*e/c)/(s+2*b*C))
    X = (D-1)/b
    check(X/e > lower and X/e < upper, "closed-form root")
    print(f"{m} sides: {lower} < X*/epsilon < {upper}, L* < {target}.")


def main():
    check(pi > "3.14159265358979" and pi < "3.14159265358980", "Machin")
    small(5, ".276", ".277", "3.138")
    small(7, ".215", ".216", "3.066")
    x5, x7, x8 = pi/5, pi/7, pi/8
    c5 = x5 / tan(x5)
    check(c5 > ".864" and 1/c5 < "1.157", "pentagon c")
    check(1/cos(x5) < "1.237" and 2*x5/sin(2*x5) < "1.322", "frame bounds")
    check(2*x5/3 > ".418" and 2*x5/3 < ".42" and sin(2*x5/3) < ".407", "epsilon 5")
    check(2*x7/3 < ".30" and sin(2*x7/3) < ".295", "epsilon 7")
    check(sin(2*x8/3) < ".26", "epsilon 8")
    check(cos(x5) > ".80" and cos(x5) < ".81" and sin(x5) > ".587"
          and sin(x5) < ".59" and -cos(4*x7) > ".22", "side directions")
    check(sqrt(3)/2 > ".866" and sqrt(2)/2 > ".707", "sines")
    check(1/(3*(1-f(".42")**2/6)**2) < ".355", "area coefficient")
    check(f(".587")*".30"*(1+f(".8")*".418"*".15")+
          (1+f(".8")*".418"*".30")**2/3 > ".579", "location 5")
    check(f(".707")*".30"+f(1)/3 > ".528", "location 8+")
    check(f(".866")*".30"*(1-f(".15")**2)+(1-f(".15")*".30")**2/3 > ".537",
          "location 7+")
    check(1/(2*c5) < ".579" and tan(x8)/(2*x8) < ".528"
          and tan(x7)/(2*x7) < ".537", "area coefficient cutoffs")
    check(1+f(".81")*".42"*".30" < "1.103", "D upper")
    check(f(".3")+f("1.103")*tan(".21")/".42" < ".90", "arcs fit")
    check(f(".81")*tan(".42") < ".58", "arcs disjoint")
    check((sqrt(3)+".15")*".30"+f("2.206")/(6*(1-f(".42")**2/6)) < ".95",
          "uniform length expansion")
    check(3+f(".95")*(2*x8/3)**2 < "3.07", "target 8+")
    b = f("1.157")
    check(1-(b*pi/6)**2/(4*(b-4/pi**2)) > f("1.87")**2/4, "relative profile")
    check(sqrt(2*pi*sqrt(3)/3) > "1.87", "triangle profile")
    check(f("1.87")/(3*sqrt(".06")) > 4*pi/5, "divisible saving")
    check(f("1.87")*(2+sqrt(".94")+sqrt(".06")) > 6, "divisible cap")
    for threshold, h, arm in [("3.14", ".24", "1.52"), ("3.07", ".15", "1.35")]:
        check(f("1.87")*(2+sqrt(h)+sqrt(1-f(h))) > 2*f(threshold), "fragment cap")
        check(f(threshold)-f("1.87")*sqrt(1-f(h)) < arm, "arm length")
    check(2*pi*sqrt(f(".76")/3) > "3.14" and 2*sqrt(".76")*"1.87" > "3.14",
          "three-leaf reduction")
    check(f("1.87")/(3*sqrt(".24")) > "1.27", "saving")
    for c in (f(".864"), f(1)):
        check(c*(1-x5**2/6)-c*c/2 > ".42", "start projection")
    check(f("1.237")/2+f(".136")**2/".20" < ".72", "start shift")
    check(f(".339")/"1.52" > ".22" and f(".37")*".22"/".59" > ".137", "angle loss")
    check(f(".137")*".12"/".017" < ".97", "shift loss")
    check(f("1.7")*8*pi**2/27*".24" < "1.27", "angular correction")
    check(pi/(3*c5) < "1.213" and f(".71")*"1.213" < "1.27", "area prices")
    check(f(".407")/(1-f(".81")*".52") < ".71", "price 5")
    for b, s, w in [(".8", ".59", ".407"), (".5", "1", ".26")]:
        check(f(b)*sqrt(1-4*f(w)**2) > f(s)*w, "positive mismatch transverse loss")
    check(f(".295")/".955" < ".31" and sqrt(1-(f(".31")*"1.35")**2) > ".9",
          "negative mismatch price")
    check(f(".525")/".866" < ".61" and f(".493")*"1.35" < ".67", "height")
    check(f(2)/15+1/(5*sqrt(1-f(".67")**2)**3) < ".63", "pressure Hessian")
    check(f(".6")*f("1.3")**2-".5"-f(".345")*"1.3" > ".065", "positive middle bracket")
    check(f(".6")*".22"*"1.22"-f(".09")*(f(".63")*f("1.35")**3+
          f(".76")*f(".4")**3) > 0, "K right")
    check(f(".6")*".62"-f(".31")*".245"-f(".09")*(f(".63")*f("1.35")**3+".76") > 0,
          "K center")
    check(f(".6")*"1.22"-f(".31")*".845"-f(".09")*"1.39"*f("1.35")**3 > 0,
          "K left")
    print("All three-region cutoffs passed.")


if __name__ == "__main__":
    main()
