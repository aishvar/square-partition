#!/usr/bin/env python3
"""Outward rational checks for the small constants of the square proof."""
from fractions import Fraction as Q
from math import isqrt


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def arctan_unit(d, n=36):
    value = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    remainder = Q((-1)**n, (2*n+1)*d**(2*n+1))
    return min(value, value+remainder), max(value, value+remainder)


def root(x, plus=False):
    value = Q(x)
    unit = 10**36
    return Q(isqrt(value.numerator*unit*unit//value.denominator) + int(plus), unit)


def up(x):
    return root(x, True)


def show(name, x, y, lo, hi):
    require(Q(lo) < x <= y < Q(hi), name)
    print(f"{name} lies strictly between {lo} and {hi}.")


a, A = arctan_unit(5)
d, D = arctan_unit(239)
pi, PI = 16*a-4*D, 16*A-4*d              # Machin's identity
b, B = root(pi), up(PI)
c, C = root(2), up(2)
s, S = root(3), up(3)
v, V = root(5), up(5)
k, K = root(1+pi/3-S), up(1+PI/3-s)
T3, T5 = Q("2.812"), Q("5.595")
show("pi", pi, PI, "3.14159265", "3.14159266")
show("P3", 4+Q(4, 3)+pi/3+s/2, 4+Q(4, 3)+PI/3+S/2,
     "7.246556288314", "7.246556288315")
show("P5", 8+4*k/V, 8+4*K/v, "9.004225860854", "9.004225860855")
show("L3", 2/S+s*(pi/6+s/4), 2/s+S*(PI/6+S/4), "2.8116", T3)
show("L5", 2*v+2*k, 2*V+2*K, "5.59489", T5)
xlo, xhi = 2/S-S*(PI/6-s/4), 2/s-s*(pi/6-S/4)
require(xlo > 0 and xhi + S*(1-s/2) < s, "three model fits")
require((S-1)/(2*k) < v/2, "five model fits")


def fragmentation(n, side_hi, cutoff, params, lower):
    m, bound, cap_excess, dstar, extra, u, w, rho = map(Q, params.split())
    require((2*side_hi+cutoff)/b-n < bound, "fragment budget")
    f0 = 2*root(m)+root(1-2*m)-1
    require(f0 > cap_excess > bound and Q(1, 3) < m < Q(1, 2), "cap proof")
    rmin, rmax = 1-1/c, 1-1/C
    d0max = 1-root(m)
    require(rmax < d0max < dstar < 2*rmin, "endpoint order")
    def f(t):
        require(0 < t < rmin, "first branch")
        return root(2*t-t*t)-t
    # f(r) = sqrt(2)-1. On the first branch f is increasing.
    require(c-1+f(dstar-rmax) > extra > bound, "first extreme point")
    require(f0+f(dstar-d0max) > extra, "second extreme point")
    require(f0 > C*d0max, "linear saving at second endpoint")
    def g(t):
        return (1+c)*t+root(2*(1-t)/dstar-(1-t)**2)
    values = [b/n*root(2/(u*dstar)-1), b/(n-1)*(1+c)*w, b/n*g(u), b/n*g(w)]
    for val, claim in zip(values, map(Q, lower.split())):
        require(val > claim > rho, "saving table")
    print(f"Fragmentation and saving estimates passed for n = {n}.")


fragmentation(3, S, T3, ".49 .541 .5414 .315 .60 .65 .83 1.74",
              "1.749 1.775 1.783 1.789")
fragmentation(5, V, T5, ".43 .680 .6856 .350 .69 .63 .94 1",
              "1.007 1.005 1.037 1.010")

require(pi/6 > 25/(36*s), "Dido endpoint")
require(Q(".98")*pi > 3 and Q("1.74") > S, "three relative bound")
require(2*s > T3 and 2*s+b*c > 2*T3 and 2*Q("1.74") > B*C, "three exclusions")
require(T3 < Q("1.63")*s and S/2*(T3-Q(".7")*s) < 2*pi/3, "three path bounds")
require(1/(3*s) < Q(".193"), "G derivative")
require(1/(3*(s/2)*(1-Q(5, 12)+s/2*root(11)/6)) < Q(".37"), "G remainder")
require(Q(".193")/3+Q(".37")*(Q(1, 9)+Q(1, 576)) < Q(1, 9), "height margin")

require(6*K*(C-1)/b < Q(".80"), "retained wheel deficit")
require(T5-b/2*(1+2*c)+Q(".35")*(B/2*(C+1/c)-1) < Q("2.511"), "side path")
require(T5-2*b+Q(".35")*(B-1) < Q("2.321"), "other paths")
require(Q(".8")*Q("2.6") < 2*pi/3 and Q(".4")**2*10/4 < Q(".76")**2,
        "five path bounds")
u = Q(".76")**2
require(-Q(3, 20)+u/5+u*u/25 < 0, "polynomial primitive")
require(Q(1, 24)+Q("1.6")/400 < Q(1, 20), "middle remainder")
for t in (Q(".65"), Q(1)):
    require(b*t-Q(".4")*t*t+1-t > Q("1.32"), "ear lower endpoint")
    require(T5-Q(".4")*T5**2/pi+1-t > Q("1.32"), "ear upper endpoint")
print("All scalar checks passed.")
