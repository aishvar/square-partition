#!/usr/bin/env python3
"""The continuous angle comparison for six regions, at area pi.

Prove the local part over all normalized wall radii, then supply
outward-rounded constants to the integer vertex tests.
"""
from pathlib import Path
import os
import subprocess
import tempfile
from four_common import (PI, R, Q, I, val, box, mid, sq, trig, tan, larger, smaller,
                         around, scale, check, digits)
from five_local import variables, F, positive, dot
from hexagon_six_local import enclosure, GRID

HALF = PI/5
ANGLE = 2*HALF
AREA = PI/6
K0 = (val(3).sqrt()-val(1)/tan(HALF))/2
K = (5*(PI/15-K0)/2).sqrt()
P = -K/AREA.sqrt()
RHO = -K0/P
WALL = box(".9934",1)
NEAR = Q(".000025")
GAIN = Q(1,20)


def potential(d,u):
    return (95*d*u+118*d*d*u-19*u*u*u)/100


def sector(r,z):
    d,u,h,v,y,q = z
    angle = y+ANGLE
    s,c = trig(angle.x)
    S = angle.chain(s,c,-s)
    C = angle.chain(c,-s,-c)
    D,H = d+(r-RHO),h+(r-RHO)
    X,Y = (RHO-h)*C-v*S,(RHO-h)*S+v*C
    e = (sq(X-(RHO-d))+sq(Y-u)).sqrt()/2
    G = AREA-angle/2+((r+D)*u-(r+H)*v+(RHO-d)*Y-u*X)/2
    t,w = 2*(P-d-q),2*(P-h-q)
    f = (F(t,D)+F(w,H))/2+2*F(q,e)+q*G
    return f+potential(d,u)-potential(h,v)-sq(y)*GAIN-(sq(d)+sq(u)+sq(h)+sq(v))*Q(".012"), ((D,t),(H,w),(e,q))


def loc():
    check(larger(val(1)/scale(16)[1].sqrt(),".9934"),"normalized wall radius")
    check(K.within(".28",".29") and RHO.within(".45",".46"),"normalization")
    # S and the angular mesh both decrease as m increases. The larger
    # score bound .15 applies starting at 17, with .135 at 16.
    for m,limit in ((16,".135"),(17,".15")):
        S = scale(m)[1].sqrt()
        upper = 5+S*(2*K*AREA.sqrt()+val(limit)*sq(2*PI/m))
        check(smaller(upper,"5.4304"),"length threshold at %d" % m)
    zero = [val(0)]*5
    a = sector(mid(WALL),variables(zero+[P]))[0]
    coef = [val(Q(round(-1000*(x/a.h[5][5]).middle()),1000)) for x in a.h[5][:5]]
    z = variables([around(0,NEAR) for _ in range(5)])
    q = P+dot(coef,z)
    check(q.x.within("-1.65","1.2"),"local price")
    pivot = R
    for r in (val(".9934"),val(1)):
        f,pairs = sector(r,z+[q])
        for (d,t),l in zip(pairs,(84,84,92)):
            check((d.x*t.x).norm()<Q(".83") and t.x.norm()*l<208,"local curves")
        pivot = min(pivot,positive(f.h))
    check(pivot>Q(".037")*R,"local pivot")
    print("Price coefficients",[round(1000*x.middle()) for x in coef],
          "local pivot above",pivot*10**6//R,"millionths.",flush=True)
    inputs = [P,RHO,ANGLE]
    for r in (val(".9934"),val(1)):
        f = sector(r,variables(zero+[P]))[0]
        check((f.x-(r+2*K*AREA.sqrt()/5)).norm()<Q("1e-26"),"reference value")
        for x in (f.g[0],f.g[2],f.g[5],f.g[1]+f.g[3]):
            check(x.norm()<Q("1e-26"),"reference derivatives")
        inputs.extend((r,f.x,f.g[1],f.g[4]))
    return str(NEAR*GRID//1)+"\n"+"\n".join(map(enclosure,inputs))+"\n"


def verify():
    inputs = loc()
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"angles"
        src = Path(__file__).with_name("six_angles.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        subprocess.run([exe],input=inputs,check=True,text=True)


if __name__=="__main__":
    verify()
