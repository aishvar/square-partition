#!/usr/bin/env python3
"""Rational enclosures for the critical five-leaf trees, with their arc drawings."""
from functools import cache
from itertools import combinations
from math import comb

from four_common import (PI, I, R, Q, val, check, poly, trig, tan, larger,
                         smaller, sq, square, around, mid, digits)
from six_local import variables, inverse_midpoint, dot, positive

# The four digits count steps along the two flanks and the two ears.
# The order is (flank, ear) on the right, then (flank, ear) on the left.
GUESSES = {
    (3,"0111"): "393439 -219324 433635 349381 -370868 52786 115187 228642 -118384 -434459",
    (5,"1111"): "197650 16758 197650 16758 0 -89097 614758 284535 614758 284535",
    (6,"1211"): "270297 111438 167008 6056 56844 -59020 127909 266237 801841 463438",
    (6,"2111"): "249308 24751 166054 -94044 135780 -129841 438928 -297919 644465 133893",
    (6,"1111"): "157043 94142 157043 94142 0 17715 963302 808667 963302 808667",
    (7,"1212"): "238959 70532 238959 70532 0 -49580 392669 432248 392669 432248",
    (8,"2212"): "244753 66838 226339 -35060 89959 -95670 303263 -7207 452623 304009",
    (8,"1212"): "198304 121992 198304 121992 0 30172 735795 822241 735795 822241",
    (8,"1221"): "219063 40847 147031 34904 -44037 -42053 578865 542832 883213 393634",
    (9,"2222"): "246106 -28891 246106 -28891 0 -173611 378560 -55898 378560 -55898",
    (10,"2222"): "197650 16758 197650 16758 0 -89097 614758 284535 614758 284535"
}
WIN = {3:"0111",5:"1111",6:"1211",7:"1212",8:"2212"}
HC = [val(Q(comb(2*j,j),(2*j+3)*4**j)) for j in range(340)]
BC = [(2*j+1)*a for j,a in enumerate(HC)]
TINY = Q(1,10**26)


def F(t,d):
    z = t*d
    r = z.x.norm()
    check(r<Q(".85"),"primitive argument")
    n = next(k for k in (16,32,60,128,230,340) if r**(2*k)<Q(1,10**41))
    err = val(r**(2*n)/(1-r*r)).hi
    zz = square(z.x)
    h = z.x*(poly(HC[:n],zz)+I(-err,err))
    B = poly(BC[:n],zz)+I(-err,err)
    return d*z.chain((1-zz).sqrt()+z.x*h,-h,-B)


@cache
def geom(m,k):
    x = PI/m
    a,b = map(int,k)
    t = tan(x)
    s,c = trig(2*a*x-PI/2)
    S,C = trig(2*(a+b)*x-PI/2)
    return t*m/5,a*t,b*t,c,s,C,S


def terms(g,u,v,w,h):
    a,al,ae,c,s,C,S = g
    y,Y = u*c+v*s,u*C+v*S
    dl,dh = (2-y)*(v*c-u*s),(2-Y)*(v*C-u*S)
    r,z,d = 1-Y,1-y,(sq(u-w)+sq(v-h)).sqrt()/2
    G = a-ae-(dh-dl)/2
    H = a-al-(dl-(2+h)*w+u*h-v*w)/2
    return r,z,d,G,H


def half(g,u,v,w,h,p,q):
    r,s,d,G,H = terms(g,u,v,w,h)
    return F(p,r)+F(p-q,s)+2*F(q,d)+p*G+q*H


def action(m,k,z):
    u,v,U,V,w,h,p,q,P,Q0 = z
    return (half(geom(m,k[:2]),u,v,w,h,p,q)+half(geom(m,k[2:]),U,V,-w,h,P,Q0)
            +F(q-Q0,1+h))


def inverse(H):
    return [[mid(r) for r in row] for row in inverse_midpoint(H)]


def check_norm(B,H):
    for i,row in enumerate(B):
        check(sum((int(i==j)-dot(row,col)).norm()
                  for j,col in enumerate(zip(*H)))<Q(1,2),"contraction")


@cache
def root(m,k):
    start = [val(Q(int(v),10**6)) for v in GUESSES[m,k].split()]
    large = [around(x,Q(".00001")) for x in start]
    ctr = start
    for _ in range(4):
        f = action(m,k,variables(ctr))
        B = inverse(f.h)
        ctr = [mid(x-dot(row,f.g)) for x,row in zip(ctr,B)]
    f = action(m,k,variables(ctr))
    B = inverse(f.h)
    check(all(dot(row,f.g).norm()<TINY/4 for row in B),"Newton residual")
    box = [around(x,TINY) for x in ctr]
    check(all(b.lo<c.lo<=c.hi<b.hi for b,c in zip(large,box)),"nested root boxes")
    ans = action(m,k,variables(box))
    check_norm(B,ans.h)
    check_norm(B,action(m,k,variables(large)).h)
    return box,ans.x


def plus(a,b):
    return tuple(u+v for u,v in zip(a,b))


def times(s,a):
    return tuple(s*x for x in a)


def rot(a):
    return -a[1],a[0]


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def offset(t,d):
    return d*d*t/(1+(1-sq(t*d)).sqrt())


def wall(P,n,t):
    d = 1-dot(P,n)
    check(larger(d,0) and (d*t).norm()<Q(".83"),"wall turn")
    z = dot(P,rot(n))+offset(t,d)
    return plus(n,times(z,rot(n))),z


def tangent_triangle(A,B,t):
    # The intersection of the two tangents is displaced from the
    # chord midpoint by half the rotated chord times -tan(half turn).
    D = plus(B,times(-1,A))
    y = t*dot(D,D).sqrt()/2
    check(y.norm()<Q(".83"),"chord turn")
    h = -y/(1-sq(y)).sqrt()
    return A,B,times(Q(1,2),plus(plus(A,B),times(h,rot(D))))


def separate(first,second):
    a,b = set(first[0]),set(second[0])
    common = a&b
    X,Y = first[1],second[1]
    if common:
        check(len(common)==1,"duplicate edge")
        j = next(iter(common))
        O = X[first[0].index(j)]
        # Rays of both triangles at the shared vertex. The remaining
        # points in each must lie strictly in opposite open half-planes.
        A = [plus(x,times(-1,O)) for i,x in enumerate(X) if i!=first[0].index(j)]
        B = [plus(x,times(-1,O)) for i,x in enumerate(Y) if i!=second[0].index(j)]
        for d in A+B:
            for v in (d,rot(d)):
                if (all(larger(dot(x,v),0) for x in A) and all(smaller(dot(x,v),0) for x in B)
                    or all(smaller(dot(x,v),0) for x in A) and all(larger(dot(x,v),0) for x in B)):
                    return True
        return False
    for tri in (X,Y):
        for x,y in combinations(tri,2):
            v = rot(plus(x,times(-1,y)))
            U,V = [dot(v,p) for p in X],[dot(v,p) for p in Y]
            if max(a.hi for a in U)<min(b.lo for b in V) or max(a.hi for a in V)<min(b.lo for b in U):
                return True
    return False


def drawing(m,k,z):
    u,v,U,V,w,h,p,q,P,Q0 = z
    central = (w,h)
    t = tan(PI/m)
    norms = [trig(2*j*PI/m-PI/2)[::-1] for j in range(m)]
    ends = {}
    curves = []
    def add(i,j,A,B,t0,side=None):
        tri = tangent_triangle(A,B,t0)
        for ind,x in enumerate(tri):
            for a,n in enumerate(norms):
                if ind==0 and a==side:
                    continue
                check(smaller(dot(n,x),1),"triangle must lie inside")
        curves.append(((i,j),tri))
    def start(i,j,Z,n,t0,side):
        D,coord = wall(Z,n,t0)
        check(coord.norm()<Q(t.lo,R),"endpoint in side interior")
        ends[i] = side,coord
        add(i,j,D,Z,t0,side)
    for a,b,sign,pos,y,pp,qq,j in ((int(k[0]),int(k[1]),1,u,v,p,q,5),
                                    (int(k[2]),int(k[3]),-1,U,V,P,Q0,6)):
        Z = (sign*pos,y)
        l,r = sign*a%m,sign*(a+b)%m
        start(1 if sign==1 else 4,j,Z,norms[l],sign*(qq-pp),l)
        start(2 if sign==1 else 3,j,Z,norms[r],sign*pp,r)
        add(j,7,Z,central,sign*qq)
    start(0,7,central,norms[0],Q0-q,0)
    steps=[0,int(k[0]),int(k[0])+int(k[1]),m-int(k[2])-int(k[3]),m-int(k[2]),m]
    for j,(a,b) in enumerate(zip(steps,steps[1:])):
        check(a<=b and a%m==ends[j][0],"wall order")
        if a==b:
            check(smaller(ends[j][1],ends[(j+1)%5][1]),"same-wall order")
    for A,B in combinations(curves,2):
        check(separate(A,B),f"nearby arcs {A[0]},{B[0]}")


def derivative(m,k,z):
    y = action(m,k,variables(z))
    B = inverse([row[6:] for row in y.h[6:]])
    coeff = [[val(Q(round(-1000*dot(row,col).middle()),1000))
              for col in zip(*(row[:6] for row in y.h[6:]))] for row in B]
    return coeff


def local(m,k,z,radius,bound,caps):
    coeff = derivative(m,k,z)
    X = variables([around(u,radius) for u in z[:6]])
    shift = [x-u for x,u in zip(X,z[:6])]
    price = [p+dot(row,shift) for p,row in zip(z[6:],coeff)]
    check(all(v.x.norm()<Q(bound) for v in price),"local price")
    u,v,U,V,w,h = (x.x for x in X)
    p,q,P,Q0 = (x.x for x in price)
    r,s,d = terms(geom(m,k[:2]),u,v,w,h)[:3]
    a,b,c = terms(geom(m,k[2:]),U,V,-w,h)[:3]
    for t,D,cap in zip((p,p-q,q,P,P-Q0,Q0,q-Q0),(r,s,d,a,b,c,1+h),caps):
        if m>=9:
            check(t.norm()<Q("1.4"),"local pressure difference")
        check((t*D).norm()<Q(".83") and t.norm()*Q(cap,100)<Q("2.08"),"local Dido")
    f = action(m,k,X+price)
    return positive(f.h)


if __name__=="__main__":
    from five_boxes import CAP, PRICE, LOCAL
    for m,k in WIN.items():
        z,obj = root(m,k)
        drawing(m,k,z)
        print(m,k,"side one",digits(m+obj/tan(PI/m),14),
              "pivot",local(m,k,z,LOCAL,Q(PRICE[m],100),CAP[m,k])/R)

