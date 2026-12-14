#!/usr/bin/env python3
"""The supporting action near a straight-link ear, and angular scalar checks."""
from math import comb
from four_common import *

Z = val(0)
RATE = val(".12")
RX, RY, RZ = val(".060"),val(".060"),val(".080")
SMALL = [(5,1),(5,2),(6,2),(7,2),(8,2),(9,2),(9,3),(10,3),(11,3),(12,3)]


def elementary(m,k):
    x,b = scale(m)
    return k*x,b


def grid():
    for m,k in SMALL:
        yield elementary(m,k)
    for psi in sub(".60","1.08",200):
        yield psi,box(1,"1.021")


# Upper bound for -f'' on [-r,r], f(z) = integral_0^1 sqrt(1-z^2 t^2) dt.
F2 = [val(Q((2*k+1)*comb(2*k,k),(2*k+3)*4**k)) for k in range(90)]


@cache
def curve(r):
    check(0<=r<=840,"curve argument")
    z = val(Q(r*r,10**6))
    # All series coefficients are at most one.
    t = val(1)/(1-z)
    for c in F2[::-1]:
        t = c+z*t
    return high(t)


def curvature(r):
    return curve(-(-r*1000//1))


def definite(H):
    """Positive leading minors of a 3x3 symmetric form."""
    xx,yy,zz,xy,xz,yz = H
    if not larger(xx,0):
        return False
    a = yy-square(xy)/xx
    b = zz-square(xz)/xx
    c = yz-xy*xz/xx
    return larger(a,0) and larger(a*b,square(c))


def local(psi,b,rx=RX,ry=RY,rz=RZ,show=False):
    E,X,p,_,D,h = ear(psi,b)
    S,C = trig(psi)
    A,B,G = val("1.5"),val("-1"),val("1")
    x = box(-rx,rx)
    y = box(-ry,ry)
    H = C*rx+S*ry
    s = A*rx-B*ry+G*rz
    interval_d = box(D-H,D+H)
    far = p.norm()+s.norm()
    rho = far*interval_d.norm()
    if far>Q("1.2") or rho>Q(".83"):
        if show: print("bad product",float(far),float(rho))
        return False
    cost = high(interval_d)*curvature(rho)/2
    L = D*(S+2*h*C)-(S*C/2+h*C*C)*x
    M = S*C/2-h*S*S
    T = -C+(C*C-S*S)*(X+x)/2+2*h*S*(D-C*x)
    half = b/2
    xy = A*M*y
    xx = -p*S*C-2*p*h*C*C+2*A*L
    yy = p*S*C-2*p*h*S*S+2*B*T
    zz = -high(X+x)/2-RATE+2*G*half
    yz = box(1-rz*rz/6,1)/2+B*half+G*T
    # It suffices to subtract the worst of the endpoint squares in d.
    for r in [low(interval_d),high(interval_d)]:
        for t in [low(interval_d),high(interval_d)]:
            a,d = r*A-p*C, t*A-p*C
            e,f = r*B-p*S, t*B-p*S
            g,l = r*G,t*G
            H = [xx-cost*(square(a)+square(d)),yy-cost*(square(e)+square(f)),
                 zz-cost*(square(g)+square(l)),xy-cost*(a*e-d*f),
                 -cost*(a*g-d*l),yz-cost*(e*g+f*l)]
            if not definite(H):
                if show:
                    print("failed",digits(psi),float(rho),[digits(n,4) for n in H])
                return False
    return True



def derivatives(psi,b):
    E,X,p,y,d,h = ear(psi,b)
    S,C = trig(psi)
    t = S/C
    beta = P3-psi
    L = tan(beta/2)
    R0 = (poly(CAP,square(beta))+I(-ERR,ERR))/square(sinc(beta))
    hp = -1+2*R0*cos(beta)/sinc(beta)
    g = (P4-psi)*b+t
    T = 1+t*t
    dp = d*((T-b)/g-(T+2*hp)/(t+2*h))/2
    Xp = (S*X-dp)/C
    yp = -C*X-S*Xp+dp*L-d*(1+L*L)/2
    pp = (-cos(beta)-p*dp)/d
    ep = -2*y+p*(square(y)+1-b)
    epp = 2*yp*(p*y-1)+pp*(square(y)+1-b)
    ebb = -p*square(P4-psi)/(2*g)
    return ep,epp,ebb,Xp,yp


def angles():
    b = box(1,"1.021")
    lo,hi = val(".60"),val("1.08")
    for psi in sub(lo,hi,600):
        e,X,p,y,d,h = ear(psi,b)
        ep,epp,ebb,Xp,yp = derivatives(psi,b)
        check(epp.within("1.06","1.60") and ebb.norm()<=Q(".05"),"convexity")
        check(Xp.within(".05",".33"),"coordinate derivative")
        check(yp.within("-.80","-.60"),"offset derivative")
        check(X.within(".06",".18") and p.within("-.05",".48"),"straight parameters")
    e0 = val(".848")
    for bb in sub(1,"1.021",20):
        e = ear(e0,bb)[0]
        ep = derivatives(e0,bb)[0]
        check(larger(e-square(ep)/2,"1.972"),"minimum value")
        check(smaller(e,"1.973"),"trial value")
        check(smaller(derivatives(val(".848"),bb)[0],0),"minimizer above .848")
        check(larger(derivatives(val(".852"),bb)[0],0),"minimizer below .852")
    for m,k in SMALL:
        u,b = elementary(m,k)
        _,v,w,_,_ = derivatives(u,b)
        check(larger(v,0) and w.norm()<1,"fixed angle curvature")


if __name__ == "__main__":
    angles()
    for u,b in grid():
        check(local(u,b,show=True),f"local quadratic form, psi {digits(u)}")
    print("Four regions. Ear derivatives and all 210 local quadratic-form tests passed.")

