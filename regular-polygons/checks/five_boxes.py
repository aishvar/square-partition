#!/usr/bin/env python3
"""Six-dimensional box cover for the five-leaf trees.

Binary floating point proposes prices and supporting unit directions.
Every accepted box is tested by integer arithmetic.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import hypot, isqrt
from fractions import Fraction as Q
import five_local as loc

R = 10**16
R2 = R*R
EPS = 10**6  # 10^-10
CAP = {
    (3,"0111"): (92,122,103,137,76,74,142),
    (5,"1111"): (107,91,42,107,91,42,97),
    (6,"1211"): (111,101,51,109,98,44,115),
    (6,"2111"): (120,120,60,120,120,60,125),
    (6,"1111"): (125,125,60,125,125,60,130),
    (7,"1212"): (120,120,60,120,120,60,120),
    (8,"2212"): (120,120,60,120,120,60,120),
    (8,"1212"): (120,120,60,120,120,60,120),
}
PRICE = {3:140,5:140,6:140,7:140,8:140}
LOCAL = Q(".001")
check = loc.check


def fixed(x):
    i = round(x.middle()*R)
    check((x-loc.val(Q(i,R))).norm()<=Q(1,R),"reference error")
    return i


def coeff(n):
    a = Q(1,6)
    out = []
    for k in range(1,n+1):
        b = a*R*(Q(10,3) if k==n else 1)
        out.append(-(-b.numerator//b.denominator))
        a *= Q((2*k-1)*(2*k+1),(2*k+2)*(2*k+3))
    return out[::-1]


POLY = tuple(map(coeff,(6,11,21,41)))


@lru_cache(maxsize=200000)
def F(d,t):
    if d<=0:
        return d
    z = (t*d)**2//(R*R2)+1
    check(10*z<=7*R,"series range")
    v = 0
    for a in POLY[0 if z*12<R else 1 if z*4<R else 2 if z*2<R else 3]:
        v = (v+a)*z//R+1
    return d*(R-v)//R


def direction(dx,dy):
    norm = hypot(dx,dy)
    if norm==0:
        return (0,0)
    d,e = int(dx*(R-12)/norm),int(dy*(R-12)/norm)
    check(d*d+e*e<=R2,"direction")
    return d,e


@lru_cache(maxsize=100000)
def base(g,u,v):
    a,al,ae,c,s,C,S = g
    y,Y = (u*c+v*s)//R,(u*C+v*S)//R
    dl = (2*R-y)*(v*c-u*s)//R2
    dh = (2*R-Y)*(v*C-u*S)//R2
    return R-Y,R-y,2*(a-ae)-dh+dl,2*(a-al)-dl


def flank(g,ux,vy,wt,ht,caps):
    u0,u1 = ux
    v0,v1 = vy
    w0,w1 = wt
    h0,h1 = ht
    t,z,d = caps
    nearx = max(0,u0-w1,w0-u1)
    neary = max(0,v0-h1,h0-v1)
    if nearx**2+neary**2>d*d:
        return None
    pts = [(u,v,*base(g,u,v)) for u in ux for v in vy]
    r0,r1 = min(x[2] for x in pts),max(x[2] for x in pts)
    s0,s1 = min(x[3] for x in pts),max(x[3] for x in pts)
    if r1 < -20 or r0>t+20 or s1 < -20 or s0>z+20:
        return None
    x,y = direction(u0+u1-w0-w1,v0+v1-h0-h1)
    farx,fary = max(abs(u1-w0),abs(u0-w1)),max(abs(v1-h0),abs(v0-h1))
    upper = isqrt(farx*farx+fary*fary)+1
    return g,pts,r1+20,s1+20,upper,x,y


def pricecap(d,cap):
    return min(207*R2//(100*cap),829*R2//(1000*max(d,1)))


def limits(A,caps,H):
    t,s,d = caps
    return min(H,pricecap(A[2],t)),pricecap(A[3],s),min(H,pricecap((A[4]+1)//2,d))


def proposals(trial,limits1,limits2,dc):
    p,q,P,Q0 = trial
    a,b,c = limits1
    A,B,C = limits2
    c,C = min(c,a+b),min(C,A+B)
    q = max(-c,min(c,q))
    Q0 = max(-C,min(C,Q0))
    if q-Q0>dc:
        q = min(c,C+dc,max(dc-C,-c,(q+Q0+dc)//2))
        Q0 = q-dc
    if Q0-q>dc:
        Q0 = min(C,c+dc,max(dc-c,-C,(Q0+q+dc)//2))
        q = Q0-dc
    p = max(-a,q-b,min(a,q+b,p))
    P = max(-A,Q0-B,min(A,Q0+B,P))
    check(abs(p)<=a and abs(q)<=c and abs(p-q)<=b and abs(P)<=A
          and abs(Q0)<=C and abs(P-Q0)<=B and abs(q-Q0)<=dc,"price checks")
    return p,q,P,Q0


def side(A,p,q,wt,ht):
    g,pts,r1,s1,diam,x,y = A
    *_,c,s,C,S = g
    du,dv = pts[2][0]-pts[0][0],pts[1][1]-pts[0][1]
    coeff = (p-q)*c*s-p*C*S
    penalty = (abs(coeff)*(du*du if coeff>=0 else dv*dv))//(8*R2*R2)+1
    values = [20*R]*4
    for u,v,r,s0,G,H in pts:
        a = F(r,p)+F(s0,p-q)+(p*G+q*H)//(2*R)-penalty
        for j,(w,h) in enumerate(product(wt,ht)):
            norm = ((u-w)*x+(v-h)*y)//(2*R)
            f = a+2*F(norm,q)+q*((2*R+h)*w-u*h+v*w)//(2*R2)
            if f<values[j]:
                values[j] = f
    return values


def cover(m,k,verbose=False):
    target = fixed(loc.root(m,loc.WIN[m])[1])+EPS
    z,obj = loc.root(m,k)
    ctr = list(map(fixed,z))
    C = [[fixed(q) for q in row] for row in loc.derivative(m,k,z)]
    caps = [v*R//100 for v in CAP[m,k]]
    g = tuple(map(fixed,loc.geom(m,k[:2])))
    G = tuple(map(fixed,loc.geom(m,k[2:])))
    H = PRICE[m]*R//100
    goal = k==loc.WIN[m]
    rad = int(R*LOCAL)-4
    if goal:
        loc.local(m,k,z,LOCAL,Q(PRICE[m],100),CAP[m,k])
    def test(B):
        u,v,U,V,w,h = B
        t = (-w[0],-w[1])
        a = flank(g,u,v,w,h,caps[:3])
        if not a:
            return -1
        b = flank(G,U,V,t[::-1],h,caps[3:6])
        if not b:
            return -1
        if goal and all(y-x<=2*rad and max(y-r,r-x)<=rad for (x,y),r in zip(B,ctr)):
            return 2
        diff = [(x+y)//2-r for (x,y),r in zip(B,ctr)]
        trial = [c+sum(v*u for v,u in zip(row,diff))//R for c,row in zip(ctr[6:],C)]
        L1 = limits(a,caps[:3],H)
        L2 = limits(b,caps[3:6],H)
        L0 = pricecap(R+h[1],caps[6])
        p,q,P,Q0 = proposals(trial,L1,L2,L0)
        l = side(a,p,q,w,h)
        r = side(b,P,Q0,t,h)
        Z = [F(R+y,q-Q0) for y in h]
        if min(l[i]+r[i]+Z[i%2] for i in range(4))>target:
            return 1
        if max(y-x for x,y in B)<=R:
            # Try a multiple of the area
            # gradient at zero pressure if the linear proposal was poor.
            u,v,U,V,wc,hc = [(x+y)//2 for x,y in B]
            def guess(g,u,v,w):
                r,s,G,H0 = base(g,u,v)
                H0 += ((2*R+hc)*w-u*hc+v*w)//R
                return G,H0
            g0 = guess(g,u,v,wc)+guess(G,U,V,-wc)
            if max(map(abs,diff))<R//20:
                guesses = [[(u+v)//2 for u,v in zip(ctr[6:],trial)]]
            else:
                guesses = [[x*num//2 for x in g0] for num in (1,3,6,0)]
                guesses.extend([[(a*(4-t)+b*t)//4 for a,b in zip(ctr[6:],trial)] for t in (2,1,3)])
            for guess0 in guesses:
                p,q,P,Q0 = proposals(guess0,L1,L2,L0)
                l = side(a,p,q,w,h)
                r = side(b,P,Q0,t,h)
                Z = [F(R+y,q-Q0) for y in h]
                if min(l[i]+r[i]+Z[i%2] for i in range(4))>target:
                    return 1
        return 0
    # Inradius one implies circumradius at most two, since m>=3.
    d = 2*R if m==3 else 13*R//10
    bounds = ((-d,d),)*5+((-R,min(d,caps[6]-R)),)
    todo = [bounds]
    count = Counter()
    it = 0
    while todo:
        B = todo.pop()
        case = test(B)
        it += 1
        if verbose and it%100000==0:
            print(m,k,it,dict(count),len(todo),flush=True)
        if case:
            count[case] += 1
            continue
        i = max(range(6),key=lambda j:B[j][1]-B[j][0])
        x,y = B[i]
        check(y-x>10**7,f"unresolved {m} {k} {[(v/R,w/R) for v,w in B]}")
        c = (x+y)//2
        todo.extend(B[:i]+(s,)+B[i+1:] for s in ((x,c),(c,y)))
    print(m,k,"outside, global, local",count[-1],count[1],count[2],flush=True)
    return count


if __name__=="__main__":
    import sys
    for m,k in CAP:
        if not sys.argv[1:] or str(m)+"-"+k in sys.argv[1:]:
            cover(m,k,True)

