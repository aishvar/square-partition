#!/usr/bin/env python3
"""Elementary derivative and metric constants in the five-leaf comparison."""
from functools import cache
from math import comb
from four_common import (Q, I, R, val, check, square, box, PI, trig, tan, larger,
                         smaller, poly, split, high, low, digits)

A_COEF = [val(Q(comb(2*j,j),4**j*(2*j+1))) for j in range(100)]
S_COEF = [2*j*a for j,a in enumerate(A_COEF) if j]
DS_COEF = [j*a for j,a in enumerate(S_COEF) if j]
CAP_COEF = [val(Q(comb(2*j,j),4**j*(2*j+3))) for j in range(100)]


def jet(r,z):
    a = r*z
    p2 = square(r)*(1-square(z))
    t = 1-square(r)
    g = 1+square(r)+2*a
    if not larger(g,".19"):
        return False
    v = p2/g
    if not smaller(v,".42"):
        return False
    # Coefficients of A and S are <= 1. Those of S' are <= j+1.
    # At v<=.42 all three tails starting at j=14 are below .0002.
    err = I(0,val(".0002").hi)
    A = poly(A_COEF[:14],v)+err
    S = poly(S_COEF[:14],v)+err
    DS = poly(DS_COEF[:14],v)+err
    Q0 = square(t)/g
    U = val(1)/(1+a)+a*S/g.sqrt()
    b = Q0*U
    if not larger(b,0):
        return False
    ba = Q0*(-2*U/g-val(1)/square(1+a)
             +(S*(1-a/g)-2*a*DS*(a+v)/g)/g.sqrt())
    D = t*A/g.sqrt()+val(".045")
    normal = a/(t*b)-D/square(b)
    tangent = val(2)/(t*b)+D*ba/(square(b)*b)
    return smaller((square(normal)+p2*square(tangent))*square((1-r)*square(1-r)),
                   square("1.70"))


def derivative():
    u = Q(".42")
    check(u**14*(15/(1-u)+u/(1-u)**2) < Q(".0002"),"series tail")
    queue = [(box(0,".55"),box(-1,1))]
    n=0
    while queue:
        r,z = queue.pop()
        if jet(r,z):
            n+=1
        else:
            check(max(r.hi-r.lo,z.hi-z.lo)>R//10**6,"second derivative")
            if 4*(r.hi-r.lo)>=z.hi-z.lo:
                queue.extend((t,z) for t in split(r))
            else:
                queue.extend((r,t) for t in split(z))
    print("Disk endpoint derivative,",n,"boxes")


if __name__=='__main__':
    derivative()
