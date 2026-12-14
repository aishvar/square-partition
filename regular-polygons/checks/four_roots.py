#!/usr/bin/env python3
"""Critical-point and realization checks for the four-region formula.

Only the Python standard library is used. Fixed-scale interval arithmetic
and second-order differentiation use six_local.py.
"""
from four_ear_local import *
from four_reduction import CUT
from six_local import Jet, variables, inverse_midpoint, dot

ANCHOR = tuple(map(val,("0",".45","0","-.90")))
SHIFT = val(".08")
ZBOX = tuple(around(u,Q(".08")) for u in ANCHOR)
TINY = Q(1,10**20)
Z0 = val(0)
ONE = val(1)
START = 61
HC = [val(Q(comb(2*j,j),(2*j+3)*4**j)) for j in range(200)]
BC = [(2*j+1)*a for j,a in enumerate(HC)]


def fdata(z):
    r = z.norm()
    check(r<Q(".75"),"root primitive argument")
    n = (20 if r<=Q(".09") else 38 if r<=Q(".27") else
         75 if r<=Q(".50") else 200)
    e = (r*r)**n/(1-r*r)
    d = val(e).hi
    zz = square(z)
    h = z*(poly(HC[:n],zz)+I(-d,d))
    B = poly(BC[:n],zz)+I(-d,d)
    return (1-zz).sqrt()+z*h,h,B


def primitive(t,d):
    z = t*d
    f,h,B = fdata(z.x)
    return d*z.chain(f,-h,-B)


def action(psi,b,angle,root,changing=False):
    S,C = trig(psi)
    s,c = trig(angle)
    if changing:
        X,Y,p,t,D = variables(list(root)+[angle])
        s,c = D.chain(s,c,-s),D.chain(c,-s,-c)
    else:
        X,Y,p,t = variables(root)
        D = angle
    a = (P4-psi)*b+2*S*X-S*C*(X*X-Y*Y)
    u,v = c*X+s*Y,c*Y-s*X
    w = Y*(2*C-(C*C-S*S)*X)-D*b+u*v
    return (primitive(p-t,1-C*X-S*Y)+primitive(p+t,1-C*X+S*Y)
            +primitive(2*t,u)+p*a+t*w)


def invert(H):
    return [[mid(r) for r in row] for row in inverse_midpoint(H)]


def block(H):
    return [row[:4] for row in H[:4]]


def contraction(B,H):
    return [[int(i==j)-dot(r,col) for j,col in enumerate(zip(*block(H)))]
            for i,r in enumerate(B)]


def initial(psi,b):
    _,X,p,*_ = ear(psi,b)
    return X,Z0,p,Z0


def shifted(center,D,q):
    return [x+D*r for x,r in zip(center,q)]


def finite_root(psi,b,D):
    start=initial(psi,b)
    guess=[mid(x) for x in shifted(start,D,ANCHOR)]
    for i in range(5):
        f=action(psi,b,D,guess)
        B=invert(f.h)
        guess=[mid(x-dot(row,f.g)) for x,row in zip(guess,B)]
    f=action(psi,b,D,guess)
    B=invert(f.h)
    tiny=[around(x,TINY) for x in guess]
    candidate=action(psi,b,D,tiny)
    norm=contraction(B,candidate.h)
    for row,u in zip(B,norm):
        check(dot(row,f.g).norm()<TINY/4 and
              sum(z.norm() for z in u)<Q(1,2),"critical value")
    S = shifted(start,D,ZBOX)
    check(all(((a-c)/D-z).norm()<Q(".08") for a,c,z in zip(tiny,start,ANCHOR)),
          "critical box")
    # Any two zeros in the specification box would have a difference
    # fixed by this same mean derivative matrix.
    norms = [sum(v.norm() for v in row) for row in contraction(B,action(psi,b,D,S).h)]
    return tiny, candidate.x, max(norms)


def trial(psi,b,D):
    center=initial(psi,b)
    H=action(psi,b,Z0,center,True).h
    B=invert(block(H))
    region=shifted(center,D,ZBOX)
    g=action(psi,b,D,region,True)
    matrix=contraction(B,g.h)
    rows = [sum(z.norm() for z in a) for a in matrix]
    # Scaled fixed-point mapping. The interval also contains every point
    # on the segment from the straight model to the trial point.
    a=tuple(dot(row,ZBOX)-dot(rb,[g.h[j][4] for j in range(4)])
            for rb,row in zip(B,matrix))
    return a,rows


def indices(m):
    x,b=scale(m)
    if m<13:
        i = {5:1,6:2,7:2,8:2,9:2,10:3,11:3,12:3}[m]
        j = {5:2,9:3}.get(m)
        return i,j
    v=[]
    for k in range(1,m//2+1):
        if (k*x).within(".60","1.08"):
            v.append((ear(k*x,b)[0],k))
        else:
            check(smaller(k*x,".60") or larger(k*x,"1.08"),"grid membership")
    v.sort(key=lambda z:z[0].lo)
    check(len(v)>=2 and all(smaller(y[0],z[0])
          for y,z in zip(v[:2],v[1:])),f"straight order {m}")
    i,j = v[0][1],v[1][1]
    check(abs(i-j)==1,"neighboring angles")
    return i,j



def bending(psi,D,root,limit=None):
    X,Y,p,t=root
    S,C=trig(psi)
    s,c=trig(D)
    u,v=c*X+s*Y,c*Y-s*X
    check(u.within(".04",".25") and v.norm()<Q(".13") and
          t.norm()<Q(".29"),"link location")
    for sign in [1,-1]:
        d=1-C*X-sign*S*Y
        z=(p-sign*t)*d
        w=psi-sign*D
        check(d.within(".75","1.1") and z.norm()<Q(".64"),"arm size")
        off = C*Y-sign*S*X+sign*d*z/(1+(1-square(z)).sqrt())
        check(w.within(0,"1.5") and larger(z,-sin(w)) and smaller(z,cos(w)),
              "outward arm tangents")
        check(off.norm()<Q(".45") and (limit is None or smaller(val(off.norm()),limit)),
              "end on side")


def finite(m):
    i,j=indices(m)
    x,b=scale(m)
    r=tan(x)
    psi=i*x
    D=x/2
    T=CUT.get(m,"3.973")
    E,X,p,off,*_=ear(psi,b)
    if m in CUT:
        threshold=val({5:"2.104",7:"2.042"}.get(m,"2.002"))
        check(smaller(E,threshold) and larger(E+threshold,T),"ear cutoff")
    bending(psi,Z0,initial(psi,b),r)
    if m%2==0:
        check(smaller(2*E,T),"even cutoff")
        return None
    J=None
    if j:
        J=ear(j*x,b)[0]
        bending(j*x,Z0,initial(j*x,b),r)
        check(smaller(E,J) and smaller(E+J,T),"mixed cutoff")
    root,objective,norm=finite_root(psi,b,D)
    check(norm<Q(".92"),"unique in specification box")
    if m>=13:
        check(smaller(2*(objective-E),val(".40")*x*x),"turning cost")
    check(J is not None or smaller(2*objective,T),"curved cutoff")
    bending(psi,D,root,r)
    return i,psi,D,b,root,objective,E+J if J else None


def continuous(psi,b,D):
    # Here D ranges over an interval starting at zero.
    image,rows=trial(psi,b,D)
    check(max(rows)<Q(".18"),"scaled contraction")
    check(all(v.lo<z.lo and z.hi<v.hi for z,v in zip(image,ZBOX)),"scaled image")
    base=initial(psi,b)
    root=shifted(base,D,image)
    bending(psi,D,root)
    X,Y,p,t=root
    a,e,j,g=image
    S,C=trig(psi)
    s,c=trig(D)
    u,v=X*c+Y*s,Y*c-X*s
    # Phi_D / D on the critical branch, with psi and b fixed.
    valderiv=(e*c-X*sinc(D))*(1-4*square(t*u)).sqrt()+g*(-b+square(v)-square(u))
    check(smaller(valderiv,"1.60"),"uniform value comparison")
    for sign in [1,-1]:
        d=1-C*X-sign*S*Y
        z=(p-sign*t)*d
        q=(1-square(z)).sqrt()
        # End offset difference, divided by D, via the mean-value bound
        # along the straight segment in (X,Y,p,t) from the D=0 root.
        change=(C*e-sign*S*a+sign*(square(d)/(q*(1+q))*(j-sign*g)
                 +z/q*(-C*a-sign*S*e)))
        check(change.norm()<Q("1.05"),f"offset change {digits(change)}")
    return root


def ranges():
    g=val(".052")
    check(smaller(PI/START,g) and smaller(scale(START)[1],"1.001"),"threshold")
    check(larger(val(".848")-val(".56")*PI/START,".819") and
          smaller(val(".852")+val(".56")*PI/START,".881"),"first angle")
    check(larger(val("1.06")*square(val(".56")),val("1.6")*square(val(".44")))
          and larger(val("1.06")*square(val("1.23")),"1.6"),"convex comparison")
    check(smaller(val(".80")*val("1.23")+val(".24")*val(".34")*g,1) and
          smaller(val(".80")*val(".56")+val(".24")*val(".34")*g+val("1.05")/2,1),
          "arms fit")
    check(smaller(2*val("1.973")+val("1.60")*g*g,"3.973"),"large cutoff")


def continuous_grid():
    b,D=box(1,"1.001"),box(0,".026")
    for psi in sub(".819",".881",62):
        yield psi,D,b,continuous(psi,b,D)


if __name__ == "__main__":
    ranges()
    for m in range(5,START):
        finite(m)
    list(continuous_grid())
    print("Four regions. All finite specifications and 62 parameter intervals passed.")

