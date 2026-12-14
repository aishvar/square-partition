#!/usr/bin/env python3
"""The continuous angle comparison for eight regions, at area pi.

Prove the local part over all normalized wall radii, then supply
outward-rounded constants to the integer vertex tests.
"""
from pathlib import Path
import os
import subprocess
import tempfile
from four_common import (PI, R, Q, val, box, mid, sq, trig, larger, smaller,
                         around, scale, check)
from five_local import variables, F, positive, dot
from eight_local import ANGLE, P, AREA, RHO, enclosure, GRID

WALL = box(".9934",1)
NEAR = Q(".000025")
GAIN = Q(".069")


def potential(d,u):
    return (945*d*u+1690*d*d*u-343*u*u*u)/1000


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
    t,w = 2*(P-150*d/100-q),2*(P-150*h/100-q)
    f = (F(t,D)+F(w,H))/2+2*F(q,e)+q*G
    return f+potential(d,u)-potential(h,v)-sq(y)*GAIN-(sq(d)+sq(u)+sq(h)+sq(v))*Q("0.018"), ((D,t),(H,w),(e,q))


def loc():
    check(larger(val(1)/scale(16)[1].sqrt(),".9934"),"normalized wall radius")
    check(smaller(val(".89")*scale(16)[1].sqrt(),".90")
          and smaller(val(".81")*scale(16)[1].sqrt(),".82"),"fixed comparison caps")
    check(smaller(2*PI*Q(".334"),"2.10") and larger(PI*Q(".066"),".20"),
          "normal gap estimates")
    for m in range(16,20):
        for g in range(m+1):
            if Q(g-1,m)<=Q(".284") and Q(g+1,m)>=Q(".066"):
                check((2*g*PI/m).within(".20","2.10"),"short normal range")
    for j in range(1,7):
        least = GAIN*j*(7-j)/7
        upper = Q(".196" if j in (1,6) else ".213")
        check(upper<least+2*GAIN and upper<least+4*Q(".036"),"integer consequences")
    x,b = scale(16)
    check(smaller(val(1)/(b.sqrt()*trig(x)[1]),"1.014"),"outer radius")
    check(RHO.within(".383",".384") and P.within(".449",".450"),"normalization")
    zero = [val(0)]*5
    a = sector(mid(WALL),variables(zero+[P]))[0]
    coef = [val(Q(round(-1000*(x/a.h[5][5]).middle()),1000)) for x in a.h[5][:5]]
    check([round(1000*x.middle()) for x in coef]==[-1208,2243,-1208,-2243,-1476],
          "price coefficients")
    z = variables([around(0,NEAR) for _ in range(5)])
    q = P+dot(coef,z)
    check(q.x.within("-.83","1.99"),"local price")
    pivot = R
    for r in (val(".9934"),val(1)):
        f,pairs = sector(r,z+[q])
        for (d,t),l in zip(pairs,(89,89,81)):
            check((d.x*t.x).norm()<Q(".83") and t.x.norm()*l<208,"local curves")
        pivot = min(pivot,positive(f.h))
    check(pivot>Q(".028")*R,"local pivot")
    print("Price coefficients",[round(1000*x.middle()) for x in coef],
          "local pivot above",pivot*10**6//R,"millionths.",flush=True)
    inputs = [P,RHO,ANGLE]
    for r in (val(".9934"),val(1)):
        f = sector(r,variables(zero+[P]))[0]
        check((f.x-r+2*P*AREA/7).norm()<Q("1e-26"),"reference value")
        for x in (f.g[0],f.g[2],f.g[5],f.g[1]+f.g[3]):
            check(x.norm()<Q("1e-26"),"reference derivatives")
        inputs.extend((r,f.x,f.g[1],f.g[4]))
    return str(NEAR*GRID//1)+"\n"+"\n".join(map(enclosure,inputs))+"\n"


def verify():
    inputs = loc()
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/"angles"
        src = Path(__file__).with_name("eight_angles.cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",src,"-o",exe],check=True)
        subprocess.run([exe],input=inputs,check=True,text=True)


if __name__=="__main__":
    verify()
