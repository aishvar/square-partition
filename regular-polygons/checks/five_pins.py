#!/usr/bin/env python3
"""Localize the three junctions by radial comparisons in the warped metric."""
import json
from pathlib import Path
from five_calibration import (Q, R, PI, val, check, larger, smaller, square, trig,
                              sinc, direction, plus, position, cap, cross)


def pin(which, j, n, row):
    radius,t,r,l,d,D = [val(Q(a,10**6)) for a in row]
    limit = val(".391" if which else ".293")
    theta = (2*j+1-n)*PI/n
    X = tuple(radius*u for u in direction(theta))
    v = sum(trig(z-theta)[1] for z in (t,r,l))
    check(larger(radius,0) and smaller(radius,limit) and smaller(v,0),"radial sign")

    def link(X,nu,length):
        R2 = square(X[0])+square(X[1])
        check(larger(length,0) and smaller(R2.sqrt()+length,".9"),"inner link")
        w = -length*cross(X,direction(nu))/(1-R2)
        check(w.norm()<Q(".6"),"link angle")
        chord = length*sinc(w)
        Y = plus(X,direction(nu+w),chord)
        phase = cross(X,Y)+square(chord)*cap(trig(w)[0])
        return Y,nu+2*w,phase

    def leaf(Y,nu,phase=0):
        while larger(nu,PI):
            nu -= 2*PI
        while smaller(nu,-PI):
            nu += 2*PI
        beta,a,p,rho = position(Y,nu)
        check(smaller(rho,".55"),"ray radius")
        return beta-phase,a,p,rho

    def pair(Y,nu,phase):
        return [leaf(Y,nu+i*PI/3,phase) for i in (-1,1)]

    if which==0:
        data = [leaf(X,t)]+pair(*link(X,r,d))+pair(*link(X,l,D))
    else:
        Y,nu,phase = link(X,t,d)
        Z,mu,other = link(Y,nu-PI/3,D)
        data = ([leaf(Y,nu+PI/3,phase),leaf(X,r),leaf(X,l)]
                +pair(Z,mu,phase+other))

    base = d+D-v*(limit-radius)
    shifts = []
    for i,(beta,a,p,rho) in enumerate(data):
        base += a-val(".0032")*square(rho/(1-square(rho)))
        z = (2*i*PI/5-PI/2)-beta
        z -= 2*PI*round((z/(2*PI)).middle())
        shifts.append((z,p,val("1.063")/((1-rho)*square(1-rho))))

    worst = 10*R
    for e in (val(0),val(".012")):
        correction = 2*PI*e/5
        for s in (-PI/n,PI/n):
            W = base
            for i,(z,p,c) in enumerate(shifts):
                endpoints = (z+s-correction,z+s+correction) if i else (z+s,)
                W += min((p*a-c*square(a) for a in endpoints),key=lambda u:u.lo)
            g = min(W,5+val("1.022")*(W-5),key=lambda u:u.lo)+val(".421")*e.sqrt()
            worst = min(worst,g.lo)
    check(worst>val("4.8605").hi,"radial exclusion")
    return worst


def verify():
    rows = json.loads(Path(__file__).with_name("five-pins.json").read_text())
    check(len(rows)==105,"number of radial witnesses")
    for which in (0,1):
        boxes = sorted((Q(j,n),Q(j+1,n),pin(i,j,n,data))
                       for i,j,n,*data in rows if i==which and n>0)
        check(boxes[0][0]==0 and boxes[-1][1]==1,"endpoints")
        check(all(a[1]==b[0] for a,b in zip(boxes,boxes[1:])),"direction cover")
        print(("Central","Outer")[which],len(boxes),"sectors, minimum",
              min(v for a,b,v in boxes)/R)


if __name__=="__main__":
    verify()
