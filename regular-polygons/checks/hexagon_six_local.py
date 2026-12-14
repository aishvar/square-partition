#!/usr/bin/env python3
"""Certify the six-region wheel, its drawing and the five local comparisons."""
from functools import cache
from itertools import combinations
from pathlib import Path
import os
import subprocess
import tempfile

from four_common import PI, R, Q, val, sq, trig, tan, smaller, check, around, mid
from five_local import (F, variables, dot, inverse, check_norm, TINY, positive,
                        cross, wall, tangent_triangle, separate, times, plus, rot)

GAPS = (1,1,1,1,2)
CAP = 95
START = (495249,-247809,574002,-95100,606226,0,574002,95100,495249,247809,
         -300706,-161882,-161882,-300706,-824472)
# Quadratic coefficients in tenths, in the order d^2, d*u, u^2.
V = ((-3,13,3),(-1,12,3),(0,10,0),(1,12,-3),(3,13,-3))
RAD = Q(".0005")
GRID = 1<<50


@cache
def data(m,g):
    t = tan(PI/m)
    s,c = trig(2*g*PI/m)
    return (Q(m,6)-g)*t,c,s


def geometry(a,z):
    b,c,s = a
    d,u,h,v = z
    x,y = (1-h)*c-v*s,(1-h)*s+v*c
    half = (sq(x-(1-d))+sq(y-u)).sqrt()/2
    G = b+((1+d)*u-(1+h)*v+(1-d)*y-u*x)/2
    return half,G


def pair(a,z,p,A,B,ref):
    e,G = geometry(a,z)
    A = A-(z[0]-ref[0])
    B = B-(z[2]-ref[2])
    return (F(2*(A-p),z[0])+F(2*(p-B),z[2]))/2+2*F(p,e)+p*G


def neighbors(x,i):
    j = (i+1)%5
    return x[2*i:2*i+2]+x[2*j:2*j+2]


def total(m,gaps,z):
    p = z[10:]
    ans = 0
    for i,g in enumerate(gaps):
        e,G = geometry(data(m,g),neighbors(z,i))
        ans += F(p[i-1]-p[i],z[2*i])+2*F(p[i],e)+p[i]*G
    return ans


@cache
def critical(m,gaps,start):
    ctr = [val(Q(n,10**6)) for n in start]
    large = [around(x,Q(".00001")) for x in ctr]
    for _ in range(4):
        f = total(m,gaps,variables(ctr))
        B = inverse(f.h)
        ctr = [mid(x-dot(row,f.g)) for x,row in zip(ctr,B)]
    f = total(m,gaps,variables(ctr))
    B = inverse(f.h)
    check(all(dot(row,f.g).norm()<TINY/4 for row in B),"Newton residual")
    small = [around(x,TINY) for x in ctr]
    check(all(b.lo<c.lo<=c.hi<b.hi for b,c in zip(large,small)),"critical enclosure")
    a = total(m,gaps,variables(small))
    check_norm(B,a.h)
    check_norm(B,total(m,gaps,variables(large)).h)
    return small,a.x


def drawing(m,gaps,z):
    check(sum(gaps)==m and min(gaps)>0,"wall order")
    sides = [sum(gaps[:i]) for i in range(5)]
    N = [trig(2*k*PI/m)[::-1] for k in range(m)]
    X = [plus(times(1-z[2*i],N[k]),times(z[2*i+1],rot(N[k])))
         for i,k in enumerate(sides)]
    p = z[10:]
    arcs = []
    offsets = []
    def add(i,j,A,B,t,k=None):
        tri = tangent_triangle(A,B,t)
        for a,x in enumerate(tri):
            for r,n in enumerate(N):
                if not (a==0 and k==r):
                    check(smaller(dot(n,x),1),"arc containment")
        arcs.append(((i,j),tri))
    for i,k in enumerate(sides):
        t = p[i-1]-p[i]
        H,u = wall(X[i],N[k],t)
        check(u.norm()<Q(tan(PI/m).lo,R),"wall fit")
        offsets.append(u)
        add(i+5,i,H,X[i],t,k)
        j = (i+1)%5
        add(j,i,X[j],X[i],p[i])
    for r,s in combinations(arcs,2):
        check(separate(r,s),f"arc separation {r[0]}, {s[0]}")
    return X,offsets


def potential(v,d,u):
    a,b,c = v
    return (a*d*d+b*d*u+c*u*u)/10


def local(a,ref,p,A,B,v,w,radius,arm,link):
    t = variables(ref+[p])
    f = pair(a,t[:4],t[4],A,B,ref)
    coeff = [val(Q(round(-1000*(x/f.h[4][4]).middle()),1000)) for x in f.h[4][:4]]
    x = variables([around(y,radius) for y in ref])
    d,u,h,r = [b-c for b,c in zip(x,ref)]
    price = p+dot(coeff,[d,u,h,r])
    q = price.x
    check(q.within("-1.65","1.2"),"price range")
    e = geometry(a,[v0.x for v0 in x])[0]
    S = A-d.x
    T = B-h.x
    for t0,y,cap in ((2*(S-q),x[0].x,arm),(2*(q-T),x[2].x,arm),(q,e,link)):
        check((t0*y).norm()<Q(".83") and t0.norm()*cap<208,"local curve bounds")
    g = pair(a,x,price,A,B,ref)+potential(v,d,u)-potential(w,h,r)
    return positive(g.h),f


def enclosure(x):
    return f"{x.lo*GRID//R} {-(-x.hi*GRID//R)}"


def records(m,gaps,z,V,radius,cap,arm=None,pivots=None):
    arm = cap if arm is None else arm
    p = z[10:]
    lines = []
    for i,g in enumerate(gaps):
        j = (i+1)%5
        a = data(m,g)
        A,B = (p[i-1]+p[i])/2,(p[i]+p[j])/2
        ref = neighbors(z,i)
        pivot,f = local(a,ref,p[i],A,B,V[i],V[j],radius,arm,cap)
        if pivots is None:
            print("Sector",i,"pivot at least",pivot*10**6//R,"millionths.",flush=True)
        else:
            pivots.append(pivot)
        lines.append(" ".join(map(str,(cap,arm,radius*GRID//1))))
        lines.extend(map(enclosure,(*a,A,B,*ref,f.x,*f.g[:4])))
        lines.append(" ".join(map(str,(*V[i],*V[j]))))
    return "\n".join(lines)+"\n"


def global_test(inputs):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"sectors"
        src = Path(__file__).with_name("hexagon_six_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++20",src,"-o",exe],check=True)
        subprocess.run([exe],input=inputs,text=True,check=True)


def verify():
    z,L = critical(6,GAPS,START)
    P = 6+L/tan(PI/6)
    check(L.within("5.59120912228576","5.59120912228577"),"internal length")
    check(P.within("15.68425827554153","15.68425827554154"),"side-one perimeter")
    check(smaller(L*val(3).sqrt().sqrt(),"7.35846"),"threshold")
    drawing(6,GAPS,z)
    print("Hexagon critical point, perimeter and drawing verified.",flush=True)
    return records(6,GAPS,z,V,RAD,CAP)


if __name__=="__main__":
    global_test(verify())
