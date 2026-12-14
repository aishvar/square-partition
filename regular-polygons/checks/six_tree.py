#!/usr/bin/env python3
"""Rational check of the six-leaf tree using the two product triangulations."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt

from graphs import check

COUNT = 20
SCALE = 10**7
SIDE_DOWN = isqrt(6*SCALE*SCALE)
MU = Q(3,5)
CORNERS = ((0,0),(1,0),(0,1),(1,1))


def down(x):
    return x.numerator*SCALE//x.denominator


@cache
def primitive(i,n,t):
    d = Q(i,n)
    z = 6*t*t*d*d
    check(z <= Q(16,25), "wall product")
    return Q(SIDE_DOWN,SCALE)*d*(1-z/6-Q(11,250)*z*z)


def ear(x,y,n,g):
    """Pick one valid bound on a whole junction square, then use all four vertices."""
    def value(t,X,Y,d):
        xy = Q(6*X*Y,d*d)
        if t is None:
            return Q(177,100)-abs(g-MU)/2+(g+MU)/2*(Q(3,10)-xy)
        return primitive(X,d,t-g)+primitive(Y,d,t-MU)+t*(1-xy)
    options = [None]
    for j in range((48 if g else 40)+1):
        t = Q(j,40)
        if max(6*(t-g)**2*(x+1)**2,6*(t-MU)**2*(y+1)**2) <= Q(16,25)*n*n:
            options.append(t)
    chosen = max(options,key=lambda t: value(t,2*x+1,2*y+1,2*n))
    return tuple(down(value(chosen,x+i,y+j,n)) for i,j in CORNERS)


def table(n,g):
    # The projection for a difference cell points toward its center.
    # At a grid vertex take the least of the four incident projections.
    arm = {}
    for x,y in product(range(-n,n+1),repeat=2):
        r2 = Q(6*(x*x+y*y),n*n)
        values = []
        for i,j in product((-1,1),repeat=2):
            dx,dy = 2*x+i,2*y+j
            dot = dx*x+dy*y
            check(dot>=0, "wrong sign for projection rounding")
            factor = isqrt(6*SCALE*SCALE//(dx*dx+dy*dy))
            values.append(factor*dot//n)
        upper = Q(isqrt(r2.numerator*SCALE*SCALE//r2.denominator)+1,SCALE)
        arm[x,y] = min(values)+down(-(MU-g)**2*r2*upper/20)

    wall = {}
    for x,y in product(range(n),repeat=2):
        for (i,j),val in zip(CORNERS,ear(x,y,n,g)):
            key = x+i,y+j
            wall[key] = min(wall.get(key,val),val)
    check(len(wall)==(n+1)**2, "junction vertices")
    # The trapezoid terms are signed. An integer floor is taken separately.
    trap = {(j,k):down(-3*MU*j*k/(n*n)) for j in range(-n,n+1) for k in range(2*n+1)}

    def best(a,b):
        return min(v+arm[a-x,b-y]+trap[a-x,b+y]+(trap[b-y,a+x] if g else 0)
                   for (x,y),v in wall.items())
    return {(a,b):best(a,b) for a,b in product(range(n+1),repeat=2)}


def main():
    n = COUNT
    side,far = table(n,0),table(n,MU)
    result = min(down(2*MU)+side[b,n-a]+side[a,n-b]+far[n-a,n-b]
                 for a,b in product(range(n+1),repeat=2))
    check(result > 72014000, "tree bound")
    print(f"Tree bound verified on {(n+1)**2} central vertices: {result}/{SCALE}.")


if __name__ == "__main__":
    main()
