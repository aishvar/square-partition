#!/usr/bin/env python3
"""The equilateral triangle. Verify the critical arc model and a local estimate."""
from four_roots import invert, contraction, variables, primitive, dot
from four_common import (R, Q, val, larger, smaller, check, around,
                         square, mid, digits, sq)
from six_local import positive

ROOT3=val(3).sqrt()
AREA=3*ROOT3/4
SEED=list(map(val,".52038989 1.37489598 .16321608 -.36201162".split()))
RADIUS=Q(".005")
LIMIT=val(".615")
BETA=Q(".22")
DEBIT=Q(".15")


def phi(root):
    r,s,p,t=variables(root)
    u=(3-2*r-s)/ROOT3
    G,H=polynomials(r,s)
    return primitive(p-t,r)+primitive(p+t,s)+primitive(2*t,u)+p*G+t*H


def solution():
    guess=SEED
    for _ in range(4):
        f=phi(guess)
        B=invert(f.h)
        guess=[mid(v-dot(row,f.g)) for v,row in zip(guess,B)]
    f=phi(guess)
    B=invert(f.h)
    tiny=[around(v,Q("1e-24")) for v in guess]
    wide=[around(v,Q(".0000001")) for v in SEED]
    check(all(x.lo<z.lo<=z.hi<x.hi for x,z in zip(wide,tiny)),"root enclosure")
    h=phi(tiny)
    check(all(dot(row,f.g).norm()<Q("1e-24")/4 for row in B),"displacement")
    for H in (h.h,phi(wide).h):
        check(max(sum(v.norm() for v in row) for row in contraction(B,H))<Q(".5"),
              "root contraction")
    r,s,p,t=tiny
    u=(3-2*r-s)/ROOT3
    return (r,s,u,p,t),h.x


def geometry(star,value):
    r,s,u,p,t=star
    v=s-1
    check(u.within(".337",".338") and v.within(".374",".375"),"junction")
    check(r.within(".520",".521") and s.within("1.374","1.375"),"wall distances")
    check((p-t).within(".52",".53") and (p+t).within("-.20","-.19"),"wall prices")
    check(t.within("-.363","-.362"),"central pressure")
    def shift(w,d):
        return w*d*d/(1+(1-square(w*d)).sqrt())
    offset=(-u+ROOT3*v)/2+shift(p-t,r)
    foot=u-shift(p+t,s)
    check(offset.within(".22",".24") and foot.within(".52",".54"),"wall endpoints")
    check((v-shift(2*t,u)).within(".41",".43"),"link height")
    check((2*value).within("4.521044231012","4.521044231013"),"model length")
    check((3+2*value/ROOT3).within("5.6102261037929965","5.6102261037929966"),"unit perimeter")
    check(larger(2*value,4) and smaller(2*value,"4.5211"),"cutoff")
    print("Interface length at inradius one",digits(2*value,14))
    print("Full perimeter sum at side one",digits(3+2*value/ROOT3,14))


def polynomials(r,s):
    return (AREA-(r*r+4*r*s+s*s)/(2*ROOT3),
            (r*r-4*r*s-3*s*s+12*s-9)/(2*ROOT3))


def local(star,rad=RADIUS):
    r0,s0,u0,p0,t0=star
    r,s,z=variables([around(v,rad) for v in (r0,s0,s0)])
    u=(3-2*r-s)/ROOT3
    p=p0-Q("2.08")*(r-r0)-Q("1.03")*(s-s0)-Q(".20")*(z-s0)
    t=t0+BETA*(z-s0)
    check(p.x.norm()<Q(".30") and t.x.norm()<Q(".40") and
          z.x.within(".6","1.6") and u.x.within(0,".615"),"local parameters")
    check(((p-t)*r).x.norm()<Q(".83") and ((p+t)*s).x.norm()<Q(".83"),"local products")
    G,H=polynomials(r,s)
    f=(primitive(p-t,r)+primitive(p+t,s)+primitive(2*t,u)+p*G+t*H+
       Q(".58")*sq(s-z)+(-2*t*(u-u0)-DEBIT*(z-s0))*(s-z))
    return positive(f.h)


if __name__=="__main__":
    star,value=solution()
    geometry(star,value)
    print("Local elimination pivots exceed",local(star)*10000//R,"/10000.")

