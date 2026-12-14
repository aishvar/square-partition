#!/usr/bin/env python3
"""The seven-leaf tree in a unit-inradius equilateral triangle."""
from functools import cache
from itertools import combinations
from pathlib import Path
import os
import subprocess
import tempfile

from four_common import Q, R, val, smaller, larger, check, digits, around, mid, sq
from five_local import (F, TINY, variables, inverse, check_norm, positive, times,
                        plus, dot, wall, tangent_triangle, separate)
from seven_local import GRID, enclosure

SEED = (557265,381921,75598,74953,14932,-164880,355208,-591662,-653391,-260480,
        551463,809039,471844,397681,248786,126332)
S3 = val(3).sqrt()
AREA = 3*S3/7
NORMAL = [(val(1),val(0)),(val("-.5"),S3/2),(val("-.5"),-S3/2)]
SIDES = (0,0,1,1,1,2,2)
ARMS = (3,0,0,1,4,4,3)
LINKS = ((0,1,0,2),(1,2,0,3),(2,3,0,5),(4,2,3,5))
CAPS = (100,73,110,111,106,73,96,93,61,93,91)
# Each factor uses four position variables, u,s,t and a corner price where present.
POINTS = ((0,1,2,3),(2,3,4,5),(6,7,4,5),(8,9,4,5))
OUTER = (1,0,6,4)
SLOPES = ((5,120),(-110,40),(-80,-85))
RANGES = ((30,102),(28,103),(-50,93))
POLYS = ((-6,492,1),(-86,-181,-31),(181,141,-724))
LOCAL = Q(".00005")


def coordinates(z,k):
    return [z[i] for i in (*POINTS[k],11,12,14)]+([z[9+OUTER[k]]] if k!=1 else [])


def factor(k,z,test=False):
    x,y,h,v,u,s,t = z[:7]
    def arm(j,q):
        c,b = NORMAL[SIDES[j]]
        d = 1-c*x-b*y
        if test:
            check(larger(d.x,0) and (q.x*d.x).norm()<Q(".83") and
                  q.x.norm()*CAPS[j]<208,"local arm limits")
        return F(q,d)-q*(1+d)*(c*y-b*x)/2
    if k==1:
        cost = arm(3,u-s)
        w = s
    else:
        p = z[7]
        if test:
            check(p.x.norm()<Q("2.2"),"corner price")
        i,j = ((1,2),None,(6,0),(4,5))[k]
        l,r = ((0,u),None,(t,0),(s,t))[k]
        cost = (AREA-S3)*p+arm(i,l-p)+arm(j,p-r)
        w = r-l
    d = (sq(x-h)+sq(y-v)).sqrt()/2
    if test:
        check(w.x.norm()*CAPS[7+k]<208 and (w.x*d.x).norm()<Q(".83"),"local link limits")
    return cost+2*F(w,d)+w*(x*v-y*h)/2


def action(z):
    return AREA*(z[11]+z[12]+z[14])+sum(factor(i,coordinates(z,i)) for i in range(4))


@cache
def critical():
    center = [val(Q(x,10**6)) for x in SEED]
    big = [around(x,Q(".00001")) for x in center]
    for _ in range(4):
        f = action(variables(center))
        A = inverse(f.h)
        center = [mid(x-dot(row,f.g)) for x,row in zip(center,A)]
    f = action(variables(center))
    A = inverse(f.h)
    check(all(dot(row,f.g).norm()<TINY/4 for row in A),"Newton residual")
    z = [around(x,TINY) for x in center]
    check(all(a.lo<b.lo<=b.hi<a.hi for a,b in zip(big,z)),"root enclosure")
    obj = action(variables(z))
    check_norm(A,obj.h)
    check_norm(A,action(variables(big)).h)
    return z,obj.x


def drawing(z):
    X = [z[i:i+2] for i in range(0,10,2)]
    p = [val(0)]+z[10:]
    arcs = []
    def add(i,j,A,B,t,side=None):
        tri = tangent_triangle(A,B,t)
        for a,u in enumerate(tri):
            for h,n in enumerate(NORMAL):
                if a!=0 or h!=side:
                    check(smaller(dot(u,n),1),"arc containment")
        arcs.append(((i,j),tri))
    for i,(j,k) in enumerate(zip(ARMS,SIDES)):
        t = p[i-1]-p[i]
        H,off = wall(X[j],NORMAL[k],t)
        check(off.norm()<Q(S3.lo,R),"side fit")
        if i and k==SIDES[i-1]:
            check(smaller(prev,off),"wall order")
        prev = off
        add(i+5,j,H,X[j],t,k)
    for i,j,k,l in LINKS:
        add(i,j,X[i],X[j],p[k]-p[l])
    for a,b in combinations(arcs,2):
        if separate(a,b):
            continue
        n = plus(a[1][2],times(-1,b[1][2]))
        check(max(dot(n,x).hi for x in b[1])<min(dot(n,x).lo for x in a[1]),
              f"triangle separation {a[0]} {b[0]}")


def policy(k,a,ref):
    out = []
    for i,((u,v),(lo,hi)) in enumerate(zip(SLOPES,RANGES)):
        if (i==0 and k>1) or (i>0 and k==0):
            out.append(ref[4+i]+0*a[0])
        else:
            x,y = a[:2] if i==0 and k==1 else a[2:]
            z = ref[4+i]+(u*x+v*y)/100
            check(z.x.within(Q(lo,100),Q(hi,100)),"unclipped local policy")
            out.append(z)
    return out


def potential(k,d):
    a,b,x,y = d
    def poly(j,x,y):
        l,m,n = POLYS[j]
        return (l*x*x+m*x*y+n*y*y)/1000
    if k==0:
        return poly(0,x,y)
    if k==1:
        return -poly(0,a,b)-poly(1,x,y)-poly(2,x,y)
    return poly(k-1,x,y)


def local(k,ref):
    f = factor(k,variables(ref))
    def estimate(points,slopes=None):
        z = variables(points)
        d = [v-r for v,r in zip(z,ref[:4])]
        args = z[:4]+policy(k,d,ref)
        if k!=1:
            args.append(z[4] if slopes is None else ref[7]+dot(d,slopes))
        return factor(k,args,True)+potential(k,d)
    slope = []
    if k!=1:
        A = estimate(ref[:4]+[ref[7]])
        slope = [Q(round(1000*(-m/A.h[4][4]).middle()),1000) for m in A.h[4][:4]]
    H = estimate([around(x,LOCAL) for x in ref[:4]],slope).h
    # Subtract .001 times the squared displacement.
    for i in range(4):
        H[i][i] -= val(".002")
    return positive(H),f


def records(z):
    rows = [str(LOCAL*GRID//1)," ".join(map(str,CAPS))]
    rows.extend(" ".join(map(str,u)) for u in (*SLOPES,*RANGES,*POLYS))
    rows.append(enclosure(S3))
    for k in range(4):
        ref = coordinates(z,k)
        pivot,f = local(k,ref)
        check(pivot*1000>63*R,"local pivot")
        print("Comparison",k,"minimum pivot in millionths",pivot*10**6//R,flush=True)
        rows.extend(map(enclosure,(*ref[:7],f.x,*f.g[:7])))
    return "\n".join(rows)+"\n"


def verify():
    z,L = critical()
    P = 3+L/S3
    check((L/AREA.sqrt()).within("8.2419491","8.2419492"),"candidate cutoff")
    check(L.within("7.10103821128134","7.10103821128135"),"printed length")
    check(P.within("7.099786322809101","7.099786322809103"),"printed value")
    print("Length",digits(L,14),"P",digits(P,14),"area 7",digits(L/AREA.sqrt(),14),flush=True)
    drawing(z)
    print("All 55 arc pairs separated.",flush=True)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"pairs"
        src = Path(__file__).with_name("triangle_seven_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        subprocess.run([exe],input=records(z),text=True,check=True)


if __name__=="__main__":
    verify()
