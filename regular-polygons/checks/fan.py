#!/usr/bin/env python3
"""Rational subdivision proof of the inequality for one half of the fan.

A successful box supplies one admissible ear estimate and one supporting
plane for the positive Euclidean norm. Everything left is concave in each
variable separately. Failure to find a witness subdivides the box, and no
test based only on a midpoint can accept it. Python 3.9+, no packages.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt


# All input decimals are exact rationals. Columns give h0, h1, mu, c, v.
# The term that cancels across the two halves uses sigma = c - v*mu*h.
STRIPS = [
    tuple(map(Q, row.split())) for row in (
        "0     .8    .4   .535  0",
        ".8    1.2   .4   .866  1",
        "1.2   1.55  .36  .866  1",
        "1.55  2.25  .3   .866  1",
    )
]
SPAN = (Q(0), Q("2.25"))
SIDE = Q("2.236")           # strict lower bound for sqrt(5)
CUTOFF = Q("5.595")
CONSTANT = Q("1.32")
LIMIT = Q(".76")
GRID = tuple(Q(j, 50) for j in range(41))


def check(ok, message):
    if not ok:
        raise ValueError(message)


@cache
def sqrt_up(q):
    scale = 10**8
    a = isqrt(q.numerator * scale**2 // q.denominator)
    return Q(a + 1, scale)


@cache
def primitive(t, d):
    z = (t*d)**2
    return d * (1 - z/6 - z*z/25)


def admissible(t, xmax, ymax, mu):
    return (0 <= t <= Q(".8") and t*xmax <= LIMIT
            and abs(t-mu)*ymax <= LIMIT)


@cache
def ear(t, x, y, mu):
    if t is None:
        return CONSTANT
    phi = t if t <= Q(1, 2) else 1 - 1/(4*t)
    return primitive(t, x) + primitive(t-mu, y) - t*x*y + phi


@cache
def choose_t(X, Y, mu):
    # A heuristic which is rechecked before use.
    candidates = [None] + [t for t in GRID if admissible(t, X[1], Y[1], mu)]
    return max(candidates, key=lambda t: ear(t, sum(X)/2, sum(Y)/2, mu))


def plane(X, Y, W, H, mu, c, v):
    x, y, w, h = (sum(interval)/2 for interval in (X, Y, W, H))
    a, b = w-x, h-y
    if abs(a) + abs(b) <= X[1]-X[0] + Y[1]-Y[0]:
        # Close to the zero of the norm, use a subgradient that cancels
        # the first derivatives in w and h at the midpoint.
        a = c - v*mu*h + mu*(y+h)/2
        b = Q(1, 2) + mu*(w-x)/2 - v*mu*(2*w-SIDE)/2
        if a*a + b*b <= 1:
            return a, b
    upper = sqrt_up(a*a + b*b)
    return a/upper, b/upper


@cache
def loss(q, mu):
    return mu*mu*q*sqrt_up(q)/10


def certified(box, mu, c, v):
    X, Y, W, H = box
    t = choose_t(X, Y, mu)
    a, b = plane(*box, mu, c, v)
    check(t is None or admissible(t, X[1], Y[1], mu), "invalid ear parameter")
    check(a*a + b*b <= 1, "projection exceeds norm")
    for x, y, w, h in product(*box):
        sigma = c - v*mu*h
        check(1 + sigma >= 0, "wrong sign for replacement of side")
        dx, dy = w-x, h-y
        lower = (2*ear(t, x, y, mu) + 2*(a*dx + b*dy)
                 - loss(dx*dx + dy*dy, mu) - mu*dx*(h+y)
                 - sigma*(2*w-SIDE) + SIDE - h + mu)
        if lower < CUTOFF:
            return False
    return True


def verify_strip(lo, hi, mu, c, v):
    check(0 <= mu <= Q(".4"), "invalid pressure")
    todo = [(SPAN, SPAN, SPAN, (lo, hi))]
    accepted = 0
    while todo:
        box = todo.pop()
        if certified(box, mu, c, v):
            accepted += 1
            continue
        width, j = max((right-left, i) for i, (left, right) in enumerate(box))
        check(width >= Q(1, 512), f"failed to certify {box}")
        left, right = box[j]
        mid = (left + right)/2
        for part in ((left, mid), (mid, right)):
            todo.append(box[:j] + (part,) + box[j+1:])
    return accepted


def main():
    check(0 < SIDE and SIDE*SIDE < 5 < SPAN[1]**2, "side bounds")
    end = SPAN[0]
    total = 0
    for lo, hi, mu, c, v in STRIPS:
        check(end == lo < hi, "gap in height intervals")
        boxes = verify_strip(lo, hi, mu, c, v)
        print(f"Height [{lo}, {hi}], mu = {mu}, {boxes} certified boxes.")
        total += boxes
        end = hi
    check(end == SPAN[1], "incomplete height range")
    check(total == 1946, "number of boxes changed")
    print(f"Fan inequality passed on {total} boxes. Lower bound {CUTOFF}.")


if __name__ == "__main__":
    main()
