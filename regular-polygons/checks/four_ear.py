#!/usr/bin/env python3
"""Global rotating-frame estimate for one ear of a four-region tree.

An adaptive cover by closed boxes. Floating point only proposes two prices.
The tests accepting a box use integers, including all interpolation penalties.
"""
from math import asin, sqrt
from functools import lru_cache
from four_ear_local import *

U = 10**12
U2 = U*U
EXTRA = U//10**8
LOCAL = [int(t.norm()*U) for t in [RX,RY,RZ]]
K = int(Q(".12")*U)
FAR = int(Q("2.002")*U)
SMALL_MAX = int(Q("2.11")*U)


def floorit(v):
    a = v.lo*U//R
    check(v.hi*U <= (a+2)*R,"reference width")
    return a


def fixed(s):
    q = Q(s)*U
    check(q.denominator==1,"inexact grid constant")
    return int(q)


@cache
def trig_int(z):
    s,c = trig(val(Q(z,U)))
    return floorit(s),floorit(c)


@cache
def angle(z,m,k,inside):
    psi,b = (elementary(m,k) if m else (val(Q(z,U)),None))
    S,C = trig(psi)
    S,C,SC,C2 = map(floorit,(S,C,S*C,C*C-S*S))
    info = []
    for bb in [b] if m else [val(1),val("1.021")]:
        e=x=0
        if inside:
            E,X,*_ = ear(psi,bb)
            e,x = floorit(E)+2,floorit(X)
        info.append((floorit(bb),floorit((P4-psi)*bb),e,x))
    return S,C,SC,C2,info


def series(deg):
    a = Q(1,6)
    L = []
    for i in range(1,deg+1):
        t = -(-(a*U*(Q(10,3) if i==deg else 1))//1)
        L.append(t)
        a *= Q((2*i-1)*(2*i+1),(2*i+2)*(2*i+3))
    return L[::-1]


C1,C2,C3 = map(series,(5,10,24))


@lru_cache(maxsize=80000)
def primitive(d,w):
    if d<=0:
        return d
    z = ((d*w)**2)//(U**3)+1
    check(10*z<=7*U,"primitive domain")
    loss=0
    for b in C1 if z<U//12 else C2 if z<U//3 else C3:
        loss=(b+loss)*z//U+1
    return d*(U-loss)//U


def suggestion(d,g,cap):
    # Solve -F'_w(d)=g for a tentative constant w.
    if d<.001:
        return cap if g>=0 else -cap
    a,b = 0.,min(cap/U,.832/d)
    for i in range(10):
        t=(a+b)/2
        z=t*d
        if (asin(z)-z*sqrt(1-z*z))<2*abs(g)*t*t:
            a=t
        else:
            b=t
    return min(cap,round(U*(a+b)/2))*(1 if g>=0 else -1)


def close_sq(a,b):
    return 0 if a<=0<=b else min(a*a,b*b)


def verify(m=0,k=0,part=0,verbose=False):
    inside = part==0
    ceiling = {5:fixed("2.104"),7:fixed("2.042")}.get(m,FAR)
    rate = 0 if m else K
    if m:
        psi = floorit(elementary(m,k)[0])
        L=H=psi
        v=fixed("1.1")
    else:
        L,H = map(fixed, {0:(".60","1.08"), -1:(".08",".60"),1:("1.08","1.49")}[part])
        v=fixed(".70")
    bound = fixed("1.24")
    todo = [((-bound,-bound,0,L),(bound,bound,v,H))]
    counts = [0,0,0,0]
    P = floorit(P4)
    while todo:
        l,r = todo.pop()
        xl,yl,zl,ql = l
        xr,yr,zr,qr = r
        X,Y=max(-xl,xr),max(-yl,yr)
        T = X+Y
        dx,dy,dz,dq = [a-b for a,b in zip(r,l)]
        erru = T*dz*dz//(8*U2)+40
        corners = [(x,y) for x in (xl,xr) for y in (yl,yr)]
        ZS = [(z,*trig_int(z)) for z in (zl,zr)]
        u_values = [(x*c+y*s)//U for z,s,c in ZS for x,y in corners]
        u0,u1 = min(u_values)-erru,max(u_values)+erru
        rad = close_sq(xl,xr)+close_sq(yl,yr)
        r2 = zl*zl+close_sq(ql-P,qr-P)
        projection = (2*U-(415 if u1>=0 else 414)*u1//1000
                      +(24*r2+15*rad)//(100*U))
        if (173*U//100+u0>ceiling+EXTRA or projection>ceiling+EXTRA
                or rad>bound**2):
            counts[0]+=1
            continue
        angles = [angle(q,m,k,inside) for q in ((ql,) if ql==qr else (ql,qr))]
        errd = T*dq*dq//(8*U2)+40
        dn = [(U-(C*x+S*y)//U,U-(C*x-S*y)//U)
              for S,C,sc,c2,info in angles for x,y in corners]
        d1,d2 = zip(*dn)
        if (min(max(d1),max(d2))<-errd or
                max(min(d1),min(d2))>14*U//10+errd):
            counts[0]+=1
            continue
        # Require a spatial bound as well when the target is possible.
        confined = ((xl>=-U//10 and xr<=4*U//10 and Y<=35*U//100) if not m
                    else (xl>=-24*U//100 and xr<=42*U//100 and Y<=49*U//100))
        if inside and Y<=LOCAL[1] and zr<=LOCAL[2] and confined:
            xx = [row[3] for a in angles for row in a[4]]
            if max(max(xx)-xl,xr-min(xx))+5<=LOCAL[0]:
                counts[1]+=1
                continue
        center = tuple((a+b)//2 for a,b in zip(l,r))
        x,y,z,q = center
        S,C,sc,c2,info = angle(q,m,k,inside)
        b,A,_,_ = info[0]
        a = A+(2*S*x-sc*(x*x-y*y)//U)//U
        w = ((2*C-c2*x//U)*y-z*b)//U
        max1,max2 = max(0,max(d1))+errd,max(0,max(d2))+errd
        cap1,cap2 = (min(12*U//10,83*U2//(100*j)) for j in (max1,max2))
        p1 = 2*(suggestion(1-(C*x+S*y)/U2,(a-w)/(2*U),cap1)//2)
        p2 = 2*(suggestion(1-(C*x-S*y)/U2,(a+w)/(2*U),cap2)//2)
        p1,p2 = max(p1,-(cap1//2)*2),max(p2,-(cap2//2)*2)
        check(abs(p1)<=cap1 and abs(p2)<=cap2,"price domain")
        p,t = (p1+p2)//2,(p2-p1)//2
        # Each coefficient is an upper bound for half the second derivative.
        corr = ((abs(p)*(dx*dx+dy*dy)+T*dz*dz)//2
                +(4*T+2*T*T//U)*dq*dq)//(4*U2)+EXTRA
        constant = True
        compare = inside and confined
        for S,C,sc,c2,info in angles:
            for xx,yy in corners:
                dp = U-(C*xx+S*yy)//U
                dm = U-(C*xx-S*yy)//U
                common = (primitive(dp,p1)+primitive(dm,p2)
                          +(p*(2*S*xx-sc*(xx*xx-yy*yy)//U)
                            +t*(2*C-c2*xx//U)*yy)//U2-corr)
                for z,sz,cz in ZS:
                    term = common+(cz*xx+sz*yy)//U
                    for b,A,e,_ in info:
                        h=term+(p*A-t*(z*b//U))//U
                        if h<ceiling:
                            constant = False
                        if h<e+rate*z*z//U2+(0 if m else 3*U//10**6):
                            compare = False
                if not (constant or compare):
                    break
            if not (constant or compare):
                break
        if constant or compare:
            counts[2 if constant else 3]+=1
            continue
        weights = (16,12,10,14)
        i = max(range(4),key=lambda j:weights[j]*(r[j]-l[j]))
        check(r[i]-l[i]>10**5,f"unverified box {l} {r} flags {m,k,part}")
        todo.append((l,r[:i]+(center[i],)+r[i+1:]))
        todo.append((l[:i]+(center[i],)+l[i+1:],r))
    if verbose:
        print(m,k,part,"excluded, local, constant, comparison",*counts,flush=True)
    return counts


if __name__ == "__main__":
    totals = [verify(m,k,0,True) for m,k in SMALL]
    totals.extend(verify(0,0,j,True) for j in [-1,1,0])
    print("Ear bounds passed. Total boxes:",sum(map(sum,totals)))

