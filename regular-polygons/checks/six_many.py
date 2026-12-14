#!/usr/bin/env python3
"""Smooth small-angle branches of the six-region critical equations."""
from four_common import (PI, I, Q, R, val, trig, mid, sq, box, around, sub, tan,
                         scale, check, digits, larger, smaller, square, hull)
from six_angles import ANGLE, AREA, K, P, RHO
from six_local import Jet
from five_local import HC, variables, F, dot, inverse, positive, plus, times, rot, separate, tangent_triangle

IND = range(15)
T = val(".05")
RAD = box(".99989",1)
ZERO = [val(0)]*15


def directions(j,adjacent=False):
    short = [-j]*5
    if adjacent:
        short[5-j:] = [5-j]*j
    else:
        short = [5*((i+1)*j//5-i*j//5)-j for i in range(5)]
    return tuple(Q(i,5) for i in short)


def turn(y):
    s,c = trig(y.x)
    return y.chain(s,c,-s),y.chain(c,-s,-c)


def local_link(r,coef,z):
    d,u,h,v,p,t = z
    angle = ANGLE+coef*t
    q = P+p
    s,c = turn(angle)
    X,Y = (RHO-h)*c-v*s,(RHO-h)*s+v*c
    e = (sq(X-(RHO-d))+sq(Y-u)).sqrt()/2
    D,H = d+(r-RHO),h+(r-RHO)
    G = AREA-angle/2+((r+D)*u-(r+H)*v+(RHO-d)*Y-u*X)/2
    return 2*F(q,e)+q*G


def hessian(r,c,t,z):
    # The last row and column differentiate the common angular step.
    H = [[val(0)]*16 for _ in range(16)]
    def add(f,ids):
        for i,row in zip(ids,f.h):
            for j,x in zip(ids,row):
                H[i][j] += x
    for i in range(5):
        j,k = (i+1)%5,(i-1)%5
        ids = (2*i,k+10,i+10)
        d,p,q = variables([z[h] for h in ids])
        add(F(p-q,d+(r-RHO)),ids)
        ids = (2*i,2*i+1,2*j,2*j+1,10+i,15)
        x = variables([z[h] for h in ids[:-1]]+[t])
        add(local_link(r,c[i],x),ids)
    return H


def block(H):
    return [row[:15] for row in H[:15]]


def multiply(A,z):
    return [dot(row,z) for row in A]


def norm(z):
    return max(x.norm() for x in z)


def err(B,H):
    return max(sum((int(i==j)-dot(row,col)).norm() for j,col in enumerate(zip(*H)))
               for i,row in enumerate(B))


class Series(Jet):
    """Taylor coefficients of orders 0 through 3 at an interval of centers."""
    def __init__(self,x,y=0,z=0,w=0):
        self.a = (val(x),val(y),val(z),val(w))

    def __neg__(self):
        return Series(*(-u for u in self.a))

    def __add__(self,x):
        if not isinstance(x,Series):
            return Series(self.a[0]+x,*self.a[1:])
        return Series(*plus(self.a,x.a))

    __radd__ = __add__

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return -self+x

    def __mul__(self,x):
        if not isinstance(x,Series):
            return Series(*(u*x for u in self.a))
        a,b,c,d = self.a
        e,f,g,h = x.a
        return Series(a*e,a*f+b*e,a*g+b*f+c*e,a*h+b*g+c*f+d*e)

    __rmul__ = __mul__

    def __truediv__(self,x):
        if not isinstance(x,Series):
            return self*(val(1)/x)
        a,b,c,d = self.a
        e,f,g,h = x.a
        u = a/e
        v = (b-u*f)/e
        w = (c-u*g-v*f)/e
        return Series(u,v,w,(d-u*h-v*g-w*f)/e)

    def sqrt(self):
        a,b,c,d = self.a
        u = a.sqrt()
        v = b/(2*u)
        w = (c-v*v)/(2*u)
        return Series(u,v,w,(d-2*v*w)/(2*u))


def curve(d,p):
    # h(y) = int_0^1 y v^2 / sqrt(1-y^2 v^2) dv.
    # The constant term has magnitude <= .2 and the orders
    # 1 through 3 are <= 2. Majorize [t^j]y^k by 10^3 (.2+.2+.02+.002)^k.
    y = d*p
    check(y.a[0].norm()<=Q(".2") and norm(y.a[1:])<=2,"cap series domain")
    z = sq(y)
    a = HC[27]
    for b in HC[26::-1]:
        a = z*a+b
    err = around(0,Q("1e-17"))
    check(1000*Q(".422")**57/(1-Q(".422")) < Q("1e-17"),"cap series error")
    h = y*a+Series(err,err,err,err)
    w = (1-z).sqrt()
    return d*(w+y*h),w,d*d*h


def along(r,c,y,b,step):
    """Value and gradient on the path z=t*y+t^2*b, fixed r."""
    t = Series(step,1)
    Z = [t*(a+t*f) for a,f in zip(y,b)]
    G = [Series(0) for _ in IND]
    L = Series(0)
    for i in range(5):
        j,k = (i+1)%5,(i-1)%5
        alpha = ANGLE+t*c[i]
        sn,cs = trig(alpha.a[0])
        l = c[i]
        s = Series(sn,l*cs,-l*l*sn/2,-l*l*l*cs/6)
        co = Series(cs,-l*sn,-l*l*cs/2,l*l*l*sn/6)
        d,u,h,v = Z[2*i:2*i+2]+Z[2*j:2*j+2]
        p = P+Z[10+i]
        D,H = d+(r-RHO),h+(r-RHO)
        arm,f,cap = curve(D,Z[10+k]-Z[10+i])
        G[2*i] += f
        G[10+k] -= cap
        G[10+i] += cap
        x = RHO-d
        X,Y = (RHO-h)*co-v*s,(RHO-h)*s+v*co
        e = (sq(X-x)+sq(Y-u)).sqrt()/2
        link,g,seg = curve(e,p)
        dx,dy = g*(X-x)/(2*e),g*(Y-u)/(2*e)
        gap = AREA-alpha/2+((r+D)*u-(r+H)*v+x*Y-u*X)/2
        G[2*i] += dx+p*(u-Y)/2
        G[2*i+1] += -dy+p*(r+D-X)/2
        G[2*j] += -dx*co-dy*s+p*(-v-x*s+u*co)/2
        G[2*j+1] += -dx*s+dy*co+p*(-r-H+x*co+u*s)/2
        G[10+i] += gap-2*seg
        L += arm+2*link+p*gap
    return L.a,list(zip(*(w.a for w in G)))


# The coefficient lists (y,b) are in ten-thousandths. Keys 12 and 13
# denote the layouts with the minority gaps consecutive.
CENTER = {
    1: (
        (-650, -2041, 310, -861, 682, 0, 310, 861, -650, 2041, 430, 1836, 1836, 430, -4532),
        (437, -152, 129, 23, 23, 0, 129, -23, 437, 152, 231, 186, 186, 231, -67)),
    2: (
        (31, -2041, 619, 0, 31, 2041, -341, -1180, -341, 1180, 2266, 2266, -2697, 861, -2697),
        (440, -4, -38, 0, 440, 4, 170, -57, 170, 57, 15, 15, -77, 42, -77)),
    3: (
        (-31, -2041, 341, 1180, 341, -1180, -31, 2041, -619, 0, 2697, -861, 2697, -2266, -2266),
        (440, 4, 170, -57, 170, 57, 440, -4, -38, 0, -77, 42, -77, 15, 15)),
    4: (
        (650, -2041, 650, 2041, -310, 861, -682, 0, -310, -861, 4532, -430, -1836, -1836, -430),
        (437, 152, 437, -152, 129, 23, 23, 0, 129, -23, -67, 231, 186, 186, 231)),
    12: (
        (-341, -2902, 991, -861, 991, 861, -341, 2902, -1301, 0, 2266, 3671, 2266, -4102, -4102),
        (1002, -91, 149, 56, 149, -56, 1002, 91, -21, 0, 514, 502, 514, 427, 427)),
    13: (
        (341, -2902, 1301, 0, 341, 2902, -991, 861, -991, -861, 4102, 4102, -2266, -3671, -2266),
        (1002, 91, -21, 0, 1002, -91, 149, 56, 149, -56, 427, 427, 514, 502, 514)),
}


def guess(j,adjacent,c):
    H = hessian(val(1),c,val(0),ZERO)
    B = inverse(block(H))
    y,b = CENTER[j+10*adjacent]
    return B,[val(x)/10000 for x in y],[val(x)/10000 for x in b]


EPS = Q(".002")
STEPS = 16


def remainder_bounds():
    # F(T,D)=D*phi(TD), with |phi''|/2 <= .18 on [-.21,.21].
    r = (1-square(val(".21"))).sqrt()
    check(larger(r,".975") and smaller(val(1)/(6*r*r*r),".18"),"curvature")
    for t,d,w,a,b in ((".036",".55",".643",".012",".054"),
                      (".414",".29",".38",".056",".036")):
        t,d,w,a,b = map(val,(t,d,w,a,b))
        h = t*d/(3*(1-sq(t*d)).sqrt())
        C = val(".18")*w
        A = a-h*t-C*sq(t)
        B = b-C*sq(w)
        mixed = h*(d+w)+2*C*t*w
        check(larger(A,0) and larger(B,0) and larger(4*A*B,sq(mixed)),
              "scalar quadratic comparison")
    check(larger(val(".975")/(4*val(".38")),".64"),"transverse credit")
    check(smaller((val(".135")-val(".04"))/val(".024"),4)
          and smaller((val(".15")-val(".06"))/val(".024"),4),"near region")
    check(smaller(1-RHO+2*T,".643"),"wall distance")
    check(smaller(val(".29")+val(2).sqrt()*T*Q(5,4),".38")
          and larger(val(".25")-val(2).sqrt()*T*Q(5,4),0),"link distance")
    check(smaller(val(".125")*val("1.025"),".13") and
          smaller(val(2)*(sq(val(".7"))+sq(val(".15"))),sq(val("1.025"))) and
          smaller(4*(sq(val(".7"))+sq(val(".3"))+2*sq(val(".15"))),sq(val("1.6"))),
          "price changes")
    for price,d in ((val(".036")+val(".125")*val("1.6"),".643"),
                    (val(".414")+val(".13"),".38")):
        check(smaller(price*val(d),".21") and smaller(price,1),"admissibility")


def compare(r,c,z,t,i):
    j,k = (i+1)%5,(i-1)%5
    d,u,h,v = z[2*i:2*i+2]+z[2*j:2*j+2]
    p = P+z[10+i]
    check(p.norm()<Q(".414") and (p-P-z[10+k]).norm()<Q(".036"),"reference price")
    check(smaller(d+(r-RHO),".55"),"reference distance")
    s,co = trig(ANGLE+t*c[i])
    X,Y = (RHO-h)*co-v*s,(RHO-h)*s+v*co
    x,y = X-(RHO-d),Y-u
    length = (sq(x)+sq(y)).sqrt()
    check(length.within(".5",".58"),"reference link")
    nx,ny = x/length,y/length
    a,b,f,g = variables([val(0)]*4)
    q = (-14*(a+f)+3*(b-g))/20
    dx,dy = a-co*f-s*g,-b-s*f+co*g
    proj = (nx*dx+ny*dy)/2
    trans = nx*dy-ny*dx
    # At zero the Hessian of (constant+q)*G uses only the
    # quadratic and linear parts of G.
    G = ((2*r-RHO+d+a)*(u+b)-(2*r-RHO+h+f)*(v+g)+
         (RHO-d-a)*(Y-s*f+co*g)-(u+b)*(X-co*f-s*g))/2
    H = (64*sq(trans)-6*(sq(a)+sq(f))/10-108*(sq(a+q)+sq(f+q))/10
         -112*sq(proj)/10-72*sq(q)/10+140*(a*b-f*g))/100
    return min(positive((H+(p+val(k0)+q)*G).h) for k0 in ("-.13",".13"))


def model(r,c,z,scaled,t):
    arcs = []
    X,N = [],[]
    for i in range(5):
        n = trig(i*ANGLE+sum(c[:i])*t)[::-1]
        N.append(n)
        X.append(plus(times(RHO-z[2*i],n),times(z[2*i+1],rot(n))))
    def add(i,j,A,B,p,wall=False):
        tri = tangent_triangle(A,B,p)
        for u in tri[int(wall):]:
            check(smaller(dot(u,u),sq(r)),"arc inside incircle")
        arcs.append(((i,j),tri))
    for i in range(5):
        j,k = (i+1)%5,(i-1)%5
        D = r-RHO+z[2*i]
        g = scaled[10+k]-scaled[10+i]
        u = scaled[2*i+1]+g*sq(D)/(1+(1-sq(t*g*D)).sqrt())
        check(larger(D,0) and u.norm()<Q(".45"),"side interior")
        H = plus(times(r,N[i]),times(t*u,rot(N[i])))
        add(5+i,i,H,X[i],t*g,True)
        add(j,i,X[j],X[i],P+z[10+i])
    for i,arc in enumerate(arcs):
        for other in arcs[:i]:
            check(separate(arc,other),"triangle separation")


def branch(j,adjacent=False):
    c = directions(j,adjacent)
    B,y,b = guess(j,adjacent,c)
    r = RAD
    L,G = along(r,c,y,b,val(0))
    ob = [norm(multiply(B,g)) for g in G]
    e,Hmax,third,force = 0,0,0,0
    pivot = 10*R
    for t in sub(0,T,STEPS):
        U,W = along(r,c,y,b,t)
        force = max(force,norm(multiply(B,W[3])))
        third = max(third,U[3].norm())
        scaled = [around(q+t*v,EPS) for q,v in zip(y,b)]
        z = [q*t for q in scaled]
        H = block(hessian(r,c,t,z))
        e = max(e,err(B,H))
        Hmax = max(Hmax,max(sum(x.norm() for x in row) for row in H))
        model(r,c,z,scaled,t)
        for i in range(5):
            k = (i+1)%5
            q = scaled[2*i:2*i+2]+scaled[2*k:2*k+2]
            check(sum(x.norm()**2 for x in q)<Q(1,4),"reference displacement")
            pivot = min(pivot,compare(r,c,z,t,i))
    residual = ob[1]+T.norm()*ob[2]+T.norm()**2*force
    check(e<Q(".58") and residual<Q(".000321") and residual<(1-e)*EPS,"tube")
    check(pivot>Q(".17")*R,"reported uniform pivot")
    check(Hmax<8,"Hessian norm")
    errL = T.norm()*third+Q(15,2)*EPS**2*Hmax
    value = around(L[2],errL)
    check(value.within(".24",".26") if adjacent else
          value.within(".13",".135") if j in (1,4) else value.within(".14",".15"),
          "value comparison")
    print("Remainder",j,"adjacent" if adjacent else "spaced",
          "contraction",float(e),"residual",float(residual),
          "score",digits(value,7),"pivot",pivot*10**6//R,flush=True)


def main():
    check(smaller(2*PI/126,T) and larger(val(1)/scale(126)[1].sqrt(),".99989"),
          "small step and wall")
    check(smaller(5+(2*K*AREA.sqrt()+val(".15")*sq(T))/RAD,"5.4304"),"cutoff")
    remainder_bounds()
    for j in (1,2,3,4):
        branch(j)
        if j in (2,3):
            branch(j,True)


if __name__=="__main__":
    main()
