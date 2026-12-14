#!/usr/bin/env python3
"""Symmetric eight-leaf tree in a square and the competing cycles."""
from itertools import combinations
from pathlib import Path
import os
import subprocess
import tempfile

from four_common import Q, R, val, smaller, larger, check, around, mid, sq
from five_local import (F, TINY, variables, inverse, check_norm, positive, times,
                        plus, dot, wall, tangent_triangle, separate)
from seven_local import GRID, enclosure

SEED = (347926,348553,111369,344752,566877)
LOCAL = Q(".0001")


def factor(x,y,h,v,u,q):
    l = (sq(x-h)+sq(y-v)).sqrt()/2
    return (F(u-q,1-x)-(u-q)*(2-x)*y/2+F(q,1-y)+q*(2-y)*x/2-q/2+
            2*F(u,l)-u*(x*v-y*h)/2+u/4+h/2)


def action(z):
    x,y,h,u,q = z
    return factor(x,y,h,x*0,u,q)


def critical():
    ctr = [val(Q(n,10**6)) for n in SEED]
    big = [around(x,Q(".00001")) for x in ctr]
    for _ in range(4):
        f = action(variables(ctr))
        B = inverse(f.h)
        ctr = [mid(x-dot(row,f.g)) for x,row in zip(ctr,B)]
    f = action(variables(ctr))
    B = inverse(f.h)
    check(all(dot(row,f.g).norm()<TINY/4 for row in B),"residual")
    z = [around(x,TINY) for x in ctr]
    check(all(a.lo<b.lo<=b.hi<a.hi for a,b in zip(big,z)),"nested boxes")
    f = action(variables(z))
    check_norm(B,f.h)
    check_norm(B,action(variables(big)).h)
    return z,f.x


def drawing(z):
    x,y,h,u,q = z
    E = val(1),val(0)
    N = E, E[::-1], times(-1,E), times(-1,E[::-1])
    X = [(x,y),(-x,y),(-x,-y),(x,-y),(h,val(0)),(-h,val(0))]
    prices = [u,q,val(0),q]*2
    arcs = []
    def add(i,j,A,B,t,k=None):
        tri = tangent_triangle(A,B,t)
        for a,P in enumerate(tri):
            for b,n in enumerate(N):
                if a!=0 or b!=k:
                    check(smaller(dot(P,n),1),"arc containment")
        arcs.append(((i,j),tri))
    for i,j in enumerate((3,0,0,1,1,2,2,3)):
        t = prices[i-1]-prices[i]
        a,s = wall(X[j],N[i//2],t)
        check(s.norm()<1,"side fit")
        if i%2:
            check(smaller(prev,s),"wall order")
        prev = s
        add(i+6,j,a,X[j],t,i//2)
    for i,j in enumerate((4,5,5,4)):
        add(i,j,X[i],X[j],prices[2*i]-prices[(2*i+2)%8])
    add(4,5,X[4],X[5],val(0))
    for a,b in combinations(arcs,2):
        check(separate(a,b),"separation "+str((a[0],b[0])))
    print("All 78 arc pairs separated.")


def local(z):
    X,Y,H,U,Q0 = z
    ref = [X,Y,H,val(0)]
    def test(pts,slopes=None):
        t = variables(pts)
        x,y,h,v = t[:4]
        d = [x-X,y-Y,h-H,v]
        u = U+d[2]/2
        q = t[4] if slopes is None else Q0+dot(slopes,d)
        check(q.x.within("-.4","1.05") and u.x.within("-.4","1.05"),"price range")
        check(((u-q)*(1-x)).x.norm()<Q(".83") and (q*(1-y)).x.norm()<Q(".83")
              and u.x.norm()*Q(".335")<Q(".83"),"price products")
        return factor(x,y,h,v,u,q)+3*d[2]*v/8-sum(sq(t) for t in d)/1000
    A = test(ref+[Q0])
    slope = [Q(round(1000*(-m/A.h[4][4]).middle()),1000) for m in A.h[4][:4]]
    G = test([around(w,LOCAL) for w in ref],slope)
    p = positive(G.h)
    print("Local slope",slope,"pivot in millionths",p*10**6//R)
    check(1000*p>176*R,"positive local pivot")
    return factor(*variables(ref+[U,Q0])).g[3]


def verify():
    z,L = critical()
    P = 4+4*L
    def bounds(x,n=17):
        a,b = x.lo*10**n//R, -(-x.hi*10**n//R)
        def show(t):
            r,v=divmod(abs(t),10**n)
            return ("-" if t<0 else "")+f"{r}.{v:0{n}d}"
        return "["+show(a)+", "+show(b)+"]"
    print("Coordinates",*[bounds(x) for x in z])
    print("Unit-side perimeter",bounds(P),"internal length at area eight",bounds(4*L*val(2).sqrt()))
    check(P.within("11.19568578410869","11.19568578410870"),"printed value")
    check(smaller(4*L*val(2).sqrt(),"10.1763"),"construction threshold")
    drawing(z)
    slope = local(z)
    rows = [str(LOCAL*GRID//1)]
    rows.extend(enclosure(x) for x in (*z[:4],L,slope))
    return "\n".join(rows)+"\n"


# X, Y, constant price, five potential coefficients and comparison threshold.
CYCLES = """24 7 5
10857 -23212 -32878 46744 68652 -25865 -43620 26835 202848
10857 23212 -32878 -46744 68652 25865 -43620 -26835 149164
-39615 42368 -38194 -76532 12683 -38850 22405 5835 109286
-73758 0 -56635 0 -65716 0 -28010 0 109286
-39615 -42368 -38194 76532 12683 38850 22405 -5835 149164
26 7 5
34366 -39516 -20337 -4485 79275 -7800 5170 5930 157689
22248 14880 6128 -60534 62815 10200 -20130 -3760 162756
-27096 31952 -1811 -85152 3826 4790 -2370 -5710 78017
-39738 21326 13622 -15217 -84442 -11120 39990 29020 131005
-36102 -40978 6768 11376 -79072 7880 34680 -51340 92072
3062 -63989 -35131 75232 2591 -30570 17220 6710 98510
"""


if __name__=="__main__":
    data = verify()+CYCLES
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"eight"
        src = Path(__file__).with_name("square_eight_boxes.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        subprocess.run([exe],input=data,text=True,check=True)
