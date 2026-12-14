#!/usr/bin/env python3
"""Smooth small-angle branches of the seven-region critical equations."""
from four_common import (PI, Q, R, val, trig, sq, box, around, sub, scale,
                         check, digits, larger, smaller, square)
from seven_local import ANGLE, AREA, P, RHO
from six_local import Jet
from five_local import HC, variables, F, dot, inverse, positive, plus, times, rot, separate, tangent_triangle

IND = range(18)
T = val(".05")
RAD = box(".99989",1)
ZERO = [val(0)]*18


def directions(j,order=0):
    if order==0:
        word = [(i+1)*j//6-i*j//6 for i in range(6)]
    elif order==1:
        word = {2:(0,0,0,1,0,1),3:(0,0,1,0,1,1),4:(0,1,0,1,1,1)}[j]
    else:
        word = [0]*(6-j)+[1]*j
    return tuple(Q(6*i-j,6) for i in word)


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
    H = [[val(0)]*19 for _ in range(19)]
    def add(f,ids):
        for i,row in zip(ids,f.h):
            for j,x in zip(ids,row):
                H[i][j] += x
    for i in range(6):
        j,k = (i+1)%6,(i-1)%6
        ids = (2*i,k+12,i+12)
        d,p,q = variables([z[h] for h in ids])
        add(F(p-q,d+(r-RHO)),ids)
        ids = (2*i,2*i+1,2*j,2*j+1,12+i,18)
        x = variables([z[h] for h in ids[:-1]]+[t])
        add(local_link(r,c[i],x),ids)
    return H


def block(H):
    return [row[:18] for row in H[:18]]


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
    for i in range(6):
        j,k = (i+1)%6,(i-1)%6
        alpha = ANGLE+t*c[i]
        sn,cs = trig(alpha.a[0])
        l = c[i]
        s = Series(sn,l*cs,-l*l*sn/2,-l*l*l*cs/6)
        co = Series(cs,-l*sn,-l*l*cs/2,l*l*l*sn/6)
        d,u,h,v = Z[2*i:2*i+2]+Z[2*j:2*j+2]
        p = P+Z[12+i]
        D,H = d+(r-RHO),h+(r-RHO)
        arm,f,cap = curve(D,Z[12+k]-Z[12+i])
        G[2*i] += f
        G[12+k] -= cap
        G[12+i] += cap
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
        G[12+i] += gap-2*seg
        L += arm+2*link+p*gap
    return L.a,list(zip(*(w.a for w in G)))


def guess(c):
    H = hessian(val(1),c,val(0),ZERO)
    B = inverse(block(H))
    def rounded(z):
        return [val(-round(x.middle()*1000000))/1000000 for x in z]
    y = rounded(multiply(B,[row[-1] for row in H[:-1]]))
    L,G = along(val(1),c,y,ZERO,val(0))
    b = rounded(multiply(B,G[2]))
    return B,y,b


EPS = Q(".002")
STEPS = 48


def remainder_bounds():
    # F(T,D)=D*phi(TD), with |phi''|/2 <= .18 on [-.21,.21].
    r = (1-square(val(".21"))).sqrt()
    check(larger(r,".975") and smaller(val(1)/(6*r*r*r),".18"),"curvature")
    for t,d,w,a,b in ((".05",".61",".69",".020",".074"),
                      (".05",".23",".32",".012",".010")):
        t,d,w,a,b = map(val,(t,d,w,a,b))
        h = t*d/(3*(1-sq(t*d)).sqrt())
        C = val(".18")*w
        A = a-h*t-C*sq(t)
        B = b-C*sq(w)
        mixed = h*(d+w)+2*C*t*w
        check(larger(A,0) and larger(B,0) and larger(4*A*B,sq(mixed)),
              "scalar quadratic comparison")
    check(larger(val(".975")/(4*val(".32")),".76"),"transverse credit")
    check(smaller((val(".168")-val(".05"))/val(".032"),4)
          and smaller((val(".171")-val(".08"))/val(".032"),4)
          and smaller((val(".15")-val(".09"))/val(".032"),4),"near region")
    check(smaller(1-RHO+2*T,".69"),"wall distance")
    check(smaller(val(".23")+val(2).sqrt()*T*Q(5,4),".32")
          and larger(val(".18")-val(2).sqrt()*T*Q(5,4),0),"link distance")
    check(smaller(val(".125")*val("1.025"),".13") and
          smaller(val(2)*(sq(val(".7"))+sq(val(".15"))),sq(val("1.025"))) and
          smaller(4*(sq(val(".7"))+sq(val(".3"))+2*sq(val(".15"))),sq(val("1.6"))),
          "price changes")
    for price,d in ((val(".05")+val(".125")*val("1.6"),".69"),
                    (val(".05")+val(".13"),".32")):
        check(smaller(price*val(d),".21") and smaller(price,1),"admissibility")


def compare(r,c,z,t,i):
    j,k = (i+1)%6,(i-1)%6
    d,u,h,v = z[2*i:2*i+2]+z[2*j:2*j+2]
    p = P+z[12+i]
    check(p.norm()<Q(".05") and (p-P-z[12+k]).norm()<Q(".05"),"reference price")
    check(smaller(d+(r-RHO),".61"),"reference distance")
    s,co = trig(ANGLE+t*c[i])
    X,Y = (RHO-h)*co-v*s,(RHO-h)*s+v*co
    x,y = X-(RHO-d),Y-u
    length = (sq(x)+sq(y)).sqrt()
    check(length.within(".36",".46"),"reference link")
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
    H = (76*sq(trans)-sq(a)-sq(f)-148*(sq(a+q)+sq(f+q))/10
         -24*sq(proj)/10-2*sq(q)+100*(a*b-f*g))/100
    def bound(k0):
        mat = (H+(p+val(k0)+q)*G).h
        shifted = [[x-(val(".14") if i==j else 0) for j,x in enumerate(row)]
                   for i,row in enumerate(mat)]
        check(positive(shifted)>Q(".12")*R,"quadratic growth")
        return positive(mat)
    return min(bound(k0) for k0 in ("-.13",".13"))


def model(r,c,z,scaled,t):
    arcs = []
    X,N = [],[]
    for i in range(6):
        n = trig(i*ANGLE+sum(c[:i])*t)[::-1]
        N.append(n)
        X.append(plus(times(RHO-z[2*i],n),times(z[2*i+1],rot(n))))
    def add(i,j,A,B,p,wall=False):
        tri = tangent_triangle(A,B,p)
        for u in tri[int(wall):]:
            check(smaller(dot(u,u),sq(r)),"arc inside incircle")
        arcs.append(((i,j),tri))
    for i in range(6):
        j,k = (i+1)%6,(i-1)%6
        D = r-RHO+z[2*i]
        g = scaled[12+k]-scaled[12+i]
        u = scaled[2*i+1]+g*sq(D)/(1+(1-sq(t*g*D)).sqrt())
        check(larger(D,0) and u.norm()<Q(".498"),"side interior")
        H = plus(times(r,N[i]),times(t*u,rot(N[i])))
        add(6+i,i,H,X[i],t*g,True)
        add(j,i,X[j],X[i],P+z[12+i])
    for i,arc in enumerate(arcs):
        for other in arcs[:i]:
            if separate(arc,other):
                continue
            A,B = arc[1],other[1]
            v = plus(A[2],times(-1,B[2]))
            check(max(dot(x,v).hi for x in B) < min(dot(x,v).lo for x in A),
                  f"triangle separation {arc[0]} {other[0]}")


def branch(j,order):
    c = directions(j,order)
    B,y,b = guess(c)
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
        for i in range(6):
            k = (i+1)%6
            q = scaled[2*i:2*i+2]+scaled[2*k:2*k+2]
            check(sum(x.norm()**2 for x in q)<Q(1,4),"reference displacement")
            pivot = min(pivot,compare(r,c,z,t,i))
    residual = ob[1]+T.norm()*ob[2]+T.norm()**2*force
    errL = T.norm()*third+Q(18,2)*EPS**2*Hmax
    value = around(L[2],errL)
    check(e<Q(".68") and residual<Q(".00042") and residual<(1-e)*EPS,"contraction")
    check(Hmax<10 and pivot>Q(".35")*R,"Hessian bounds")
    comparison(j,order,value)
    print("Remainder",j,"order",order,"contraction",round(float(e),5),"residual",round(float(residual),7),
          "score",digits(value,7),"pivot",pivot*10**6//R,"max",round(float(Hmax),5),flush=True)


def comparison(j,order,v):
    if order:
        check(v.within(".20",".45"),"alternative score")
    else:
        bounds = (".16",".168") if j in (1,5) else (".14",".15") if j==3 else (".16",".171")
        check(v.within(*bounds),"spaced score")


if __name__=="__main__":
    check(smaller(2*PI/126,T) and larger(val(1)/scale(126)[1].sqrt(),".99989"),
          "small step and normalized wall")
    check(smaller(val(".498"),val(".99989")/2),"wall offset")
    remainder_bounds()
    for j in (1,2,3,4,5):
        for o in range(1 if j in (1,5) else 3):
            branch(j,o)
