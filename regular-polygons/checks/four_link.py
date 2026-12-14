#!/usr/bin/env python3
"""A global quadratic comparison for the curved link, in two variables."""
from four_roots import *


def setup(psi,D,b,root):
    X,Y,p,t=root
    S,C=trig(psi)
    s,c=trig(D)
    u=X*c+Y*s
    g=S*C
    theta=C*C-S*S
    legs=[]
    for i in [1,-1]:
        d=1-C*X-i*S*Y
        w=p-i*t
        h=fdata(w*d)[1]
        legs.append((i,d,w,h))
    return S,C,s,c,g,theta,legs,u


def comparison(root,data,A,B,x,y,show=False):
    X,Y,p,t=root
    S,C,s,c,g,theta,legs,u=data
    v=u+c*x+s*y
    top=high(hull(u,v,Z0))
    # Taylor remainder of the link primitive, including the coupling penalty.
    K=square(t)*(val(".75")+2*(2*u+pos(v))/(3*(1-4*square(t*top)).sqrt()))
    xx=-p*g-t*s*c-K*c*c
    yy=p*g+t*s*c-K*s*s
    xy=t*(c*c-s*s-theta)/2-K*c*s
    L=2*S*(1-C*X)-g*x
    M=2*g*Y+g*y
    shift=A*x+B*y
    for i,d0,w,h in legs:
        delta=-C*x-i*S*y
        d=d0+delta
        d=I(max(0,d.lo),min(val("1.4").hi,d.hi))
        if d.lo>d.hi:
            return True
        z=d*(w+shift)
        if (w+shift).norm()>Q("1.2") or z.norm()>Q(".83"):
            return False
        xx-=w*h*C*C
        yy-=w*h*S*S
        xy-=i*w*h*g
        L+=h*C*(2*d0-C*x)
        M+=h*S*(2*i*(d0-C*x)-S*y)
        # Bound the second derivative of f between the two arguments.
        q=curvature(max((w*d0).norm(),z.norm()))*high(d)/2
        a=A*d-w*C
        e=B*d-i*w*S
        xx-=q*square(a)
        yy-=q*square(e)
        xy-=q*a*e
    xx+=A*L
    yy+=B*M
    xy+=(A*M+B*L)/2
    if show:
        print([digits(v,5) for v in (xx,yy,xy)])
    # Either positivity of the form or a direct positive interval.
    if larger(xx,0) and larger(xx*yy,square(xy)):
        return True
    return larger(xx*square(x)+yy*square(y)+2*xy*x*y,0)


def verify(psi,D,b,root,m=0):
    X,Y,p,t=root
    data=setup(psi,D,b,root)
    S,C,s,c,g,theta,legs,u=data
    a = (box("-.24",".42"), box("-.49",".49")) if 0<m<=12 else (
        box("-.10",".40"), box("-.35",".35"))
    todo = [(a[0]-X,a[1]-Y)]
    count=0
    # Only used as candidate slopes. The verification accepts any valid ones.
    hints=[(1,-2*t),(val(".6"),-2*t),(val(".25"),-t),(1,Z0),(2,-3*t),
           (Z0,Z0),(Z0,-t),(val("1.5"),-3*t),(3,-3*t)]
    while todo:
        x,y=todo.pop()
        if any(comparison(root,data,A,B,x,y) for A,B in hints):
            count+=1
            continue
        check(max(x.hi-x.lo,y.hi-y.lo)>R//10**5,
              f"unverified link {m} {digits(psi)} {digits(x)} {digits(y)}")
        if x.hi-x.lo>y.hi-y.lo:
            todo.extend((z,y) for z in split(x))
        else:
            todo.extend((x,z) for z in split(y))
    return count


if __name__ == "__main__":
    from time import time
    z = time()
    for m in range(5,START,2):
        i,psi,D,b,root,obj,mix=finite(m)
        print(m,verify(psi,D,b,root,m),round(time()-z,3),flush=True)
    print("grid",sum(verify(psi,D,b,r) for psi,D,b,r in continuous_grid()),flush=True)

