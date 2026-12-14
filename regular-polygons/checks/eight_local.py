#!/usr/bin/env python3
"""Certify the eight-region wheel, its drawing and the seven local comparisons."""
from functools import cache
from itertools import combinations
from six_local import Jet

from four_common import PI, R, Q, val, sq, trig, tan, smaller, check, around, mid
from five_local import (F, variables, dot, check_norm, TINY, positive,
                        wall, tangent_triangle, separate, times, plus, rot)

ANGLE = 2*PI/7
AREA = PI/8
CONST = (val(1)/tan(PI/7)-val(3).sqrt())/4
P = (56*(CONST-PI/42)/PI).sqrt()
RHO = 2*CONST/P
RAD = Q(".00005")
GRID = 1<<50


@cache
def data(m,g):
    t = tan(PI/m)
    s,c = trig(2*g*PI/m)
    return (Q(m,8)-g)*t,c,s


def geometry(a,z):
    b,c,s = a
    d,u,h,v = z
    x,y = (1-h)*c-v*s,(1-h)*s+v*c
    half = (sq(x-(1-d))+sq(y-u)).sqrt()/2
    G = b+((1+d)*u-(1+h)*v+(1-d)*y-u*x)/2
    return half,G


def pair(a,z,p,A,B,ref,slope):
    e,G = geometry(a,z)
    A = A-(z[0]-ref[0])*slope
    B = B-(z[2]-ref[2])*slope
    return (F(2*(A-p),z[0])+F(2*(p-B),z[2]))/2+2*F(p,e)+p*G


def neighbors(x,i):
    j = (i+1)%7
    return x[2*i:2*i+2]+x[2*j:2*j+2]


def total(m,gaps,z):
    # Differentiate each summand only in its own variables.
    ans = Jet(val(0),[val(0)]*21,[[val(0)]*21 for _ in range(21)])
    def add(f,ids):
        ans.x += f.x
        for i,w,row in zip(ids,f.g,f.h):
            ans.g[i] += w
            for j,b in zip(ids,row):
                ans.h[i][j] += b
    for i,g in enumerate(gaps):
        j = (i+1)%7
        ids = (2*i,14+(i-1)%7,14+i)
        d,p,q = variables([z[k] for k in ids])
        add(F(p-q,d),ids)
        ids = (2*i,2*i+1,2*j,2*j+1,14+i)
        x = variables([z[k] for k in ids])
        e,G = geometry(data(m,g),x[:4])
        add(2*F(x[4],e)+x[4]*G,ids)
    return ans


def inverse(H):
    """Propose a preconditioner on the fixed grid. The norm tests validate it."""
    n = len(H)
    A = [[(x.lo+x.hi)//2 for x in row]+[int(i==j)*R for j in range(n)]
         for i,row in enumerate(H)]
    for i in range(n):
        k = max(range(i,n),key=lambda j:abs(A[j][i]))
        A[i],A[k] = A[k],A[i]
        d = A[i][i]
        check(d!=0,"matrix pivot")
        A[i] = [R*x//d for x in A[i]]
        for j,row in enumerate(A):
            if j!=i and row[i]:
                A[j] = [x-row[i]*y//R for x,y in zip(row,A[i])]
    return [[val(Q(x,R)) for x in row[n:]] for row in A]


@cache
def critical(m,gaps,start):
    ctr = [val(Q(n,10**6)) for n in start]
    large = [around(x,Q(".00001")) for x in ctr]
    for _ in range(4):
        f = total(m,gaps,ctr)
        B = inverse(f.h)
        ctr = [mid(x-dot(row,f.g)) for x,row in zip(ctr,B)]
    f = total(m,gaps,ctr)
    B = inverse(f.h)
    check(all(dot(row,f.g).norm()<TINY/4 for row in B),"Newton residual")
    small = [around(x,TINY) for x in ctr]
    check(all(b.lo<c.lo<=c.hi<b.hi for b,c in zip(large,small)),"critical enclosure")
    a = total(m,gaps,small)
    check_norm(B,a.h)
    check_norm(B,total(m,gaps,large).h)
    return small,a.x


def drawing(m,gaps,z):
    check(sum(gaps)==m and min(gaps)>=0,"wall order")
    sides = [sum(gaps[:i]) for i in range(7)]
    N = [trig(2*k*PI/m)[::-1] for k in range(m)]
    X = [plus(times(1-z[2*i],N[k]),times(z[2*i+1],rot(N[k])))
         for i,k in enumerate(sides)]
    p = z[14:]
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
        add(i+7,i,H,X[i],t,k)
        j = (i+1)%7
        add(j,i,X[j],X[i],p[i])
    for i in range(1,len(sides)):
        if sides[i-1]==sides[i]:
            check(smaller(offsets[i-1],offsets[i]),"same side order")
    for r,s in combinations(arcs,2):
        if separate(r,s):
            continue
        d = plus(r[1][2],times(-1,s[1][2]))
        check(max(dot(x,d).hi for x in s[1])<min(dot(x,d).lo for x in r[1]),
              f"arc separation {r[0]}, {s[0]}")
    return X,offsets


def potential(v,d,u):
    a,b,c,e,f,g,h = v
    return (a*d*d+b*d*u+c*u*u+e*d*d*d+f*d*d*u+g*d*u*u+h*u*u*u)/1000


def local(a,ref,p,A,B,v,w,radius,arm,link,slope,lo,hi):
    t = variables(ref+[p])
    f = pair(a,t[:4],t[4],A,B,ref,slope)
    coeff = [val(Q(round(-1000*(x/f.h[4][4]).middle()),1000)) for x in f.h[4][:4]]
    x = variables([around(y,radius) for y in ref])
    d,u,h,r = [b-c for b,c in zip(x,ref)]
    price = p+dot(coeff,[d,u,h,r])
    q = price.x
    check(q.within(lo,hi),"price range")
    e = geometry(a,[v0.x for v0 in x])[0]
    S = A-d.x*slope
    T = B-h.x*slope
    for t0,y,cap in ((2*(S-q),x[0].x,arm),(2*(q-T),x[2].x,arm),(q,e,link)):
        check((t0*y).norm()<Q(".83") and t0.norm()*cap<208,"local curve bounds")
    g = pair(a,x,price,A,B,ref,slope)+potential(v,d,u)-potential(w,h,r)
    return positive(g.h),f


def enclosure(x):
    return f"{x.lo*GRID//R} {-(-x.hi*GRID//R)}"


def records(m,gaps,z,V,radius,cap,arm,pivots,slope,lower,upper):
    p = z[14:]
    scale=(tan(PI/m)*m/PI).sqrt()
    rad=val(1)/trig(PI/m)[1]
    D0=1-scale*RHO
    dist=val("2.8")
    if m>=16:
        j=m%7
        a=val(".196" if j in (1,6) else ".213")
        dist=( (a-val(".069")*j*(7-j)/7)/val(".036") ).sqrt()*2*scale*PI/m
    lines = []
    for i,g in enumerate(gaps):
        j = (i+1)%7
        a = data(m,g)
        A,B = (p[i-1]+p[i])/2,(p[i]+p[j])/2
        ref = neighbors(z,i)
        pivot,f = local(a,ref,p[i],A,B,V[i],V[j],radius,arm,cap,Q(slope,100),Q(lower,100),Q(upper,100))
        pivots.append(pivot)
        lines.append(" ".join(map(str,(cap,arm,radius*GRID//1,slope,lower,upper))))
        lines.extend(map(enclosure,(*a,A,B,rad,D0,dist,tan(PI/m),*trig(2*PI/m),*ref,f.x,*f.g[:4])))
        lines.append(" ".join(map(str,(*V[i],*V[j]))))
    return "\n".join(lines)+"\n"


