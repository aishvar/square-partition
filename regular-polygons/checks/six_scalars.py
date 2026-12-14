#!/usr/bin/env python3
"""Outward rational arithmetic for the six-region reduction and the two cases."""
from fractions import Fraction as Q
from math import isqrt

from six import T, N, check


def root(x, upper=False):
    x = Q(x)
    n = 10**24
    return Q(isqrt(x.numerator*n*n//x.denominator)+int(upper), n)


# The elementary bounds for pi are also verified, more tightly, in pentagon.py.
pi, PI = Q("3.14159"), Q("3.14160")
b, B = root(pi), root(PI, True)
s, S = root(6), root(6, True)
m = Q(".325")
maxD = Q(".43")
budget = Q(".827")
target = Q(T,N)
check((2*S+target)/b-6 < budget, "fragment budget")
f0 = 3*root(m)+root(1-3*m)-1
check(f0 > Q(".868") and Q(1,4) < m < Q(1,3), "cap")
r,R = 1-root(Q(1,2),True), 1-root(Q(1,2))
t,U = 1-root(Q(1,3),True), 1-root(Q(1,3))
d,D = 1-root(m,True), 1-root(m)
check(R < t and U < d and D < maxD < 2*r, "order")
for high,excess,lower in [(R,root(2)-1,".782"),(U,root(3)-1,".845"),(D,f0,".881")]:
    u = maxD-high
    check(0 < u < r and excess+root(2*u-u*u)-u > Q(lower), "extreme point")

check(2*B*(budget-Q(".782")) < Q(".16"), "excess budget")
check(2*B+Q(".16") < Q("3.71") < 2*s, "no opposite sides")
check(pi/(1+root(1+PI/4,True))-Q(1,2) > Q(".84"), "wall coefficient")
check(Q(".84")*(4*s)**3/(2*(4*S+2*target))**2 > Q(".33"), "wall contribution")
c,h = Q("2.414"),Q("3.30")
check(1+root(2)>c, "first slope")
check(root(Q(4,3)) > c*r+h*(U-r), "slope to t")
check(2*root(m)+root(1-3*m) > c*r+h*(D-r), "slope to d0")
check(root(2/(maxD-r)-1) > Q("3.68") > h, "remainder")
z = Q(".293")
check(R < z and b*c*z > Q("1.253"), "first knot")
check(b*(c*z+h*(Q(".46")-z)) > Q("2.230"), "second knot")

# Tree estimates
check(Q(".48")*b*c > Q("2.05") > B, "tree loss")
check(Q(".48")*root(2*pi) > Q("1.2"), "tree price range")
check(target-3*b < Q("1.885") and target-2*b < Q("3.657"), "tree lengths")
check(target-(s+3*b+b*root(2))/2 < Q("2.065") < 2*pi/3, "wall length")
check(b/root(2,True) > S/2 and b*root(4-2*maxD)>S, "pair perimeter")
check(Q("3.657")-Q(".3")*Q("3.657")**2/pi > Q("1.77"), "fallback")
u = Q(".8")**2
check(1-u/2-Q(".22")*u*u > 0 and -Q(".19")+Q(".22")*u+Q(".22")**2*u*u <= 0,
      "polynomial primitive")
check(Q(".6")*Q("1.885")/2 < Q(".57") and
      (Q(1,6)+Q(".044")*Q(".57")**2)/4 < Q(1,20), "arm polynomial")

# Wheel loss, prices, lengths, and the bound on r-d
rho = Q(".43")*b*c
check(rho > Q("1.82") and Q("7.138")+(rho-Q("1.20"))/10 > target, "coarse wheel loss")
for z in [Q(".01"),Q(".1")]:
    check(Q("7.138")+Q(".43")*b*root(2*z-z*z)-Q("1.20")*z > target, "fine wheel loss")
check(Q(".43")*b > Q("2.2")*root(".02",True), "wheel prices")
for ell,t in [(".8","1.82"),(".85","1.61"),("1.14","1.79"),
              ("1.26","1.27"),(".88","1.66"),("1.09",".58")]:
    check(Q(t)*Q(ell) < 2*pi/3, "Dido length")
check(Q("1.26")*Q("1.27")/2 < Q(".83") and Q(".88")*Q("1.66")/2 < Q(".83"),
      "fixed endpoints")
check(root(1-(Q(".58")*Q(".545"))**2)/Q("1.09") > Q(".84"), "central chord")
check(Q("2.449")<s<S<Q("2.45"), "side bracket")
print("All six-region scalar checks passed.")
