#!/usr/bin/env python3
"""Enclose all three critical points and certify the sharp comparison in a square.

First run square_nine.py to check the length and coordinate bounds.
"""
from itertools import combinations

from four_common import Q, R, check, smaller
from five_local import times, dot, wall, tangent_triangle, separate
from junctions import JunctionProof, difference, flat, million
import square_nine as proof
from square_nine import RAD, NORMAL, T, WORD, diagram
from four_common import val


class SquareNine(JunctionProof):
    reduction = proof
    n, area, turn, winner = 9, val(4)/9, val(1), 86
    local = Q(".0003")
    source = "square_nine_boxes.cpp"
    splits = "square-nine-splits.json"
    order = (86,84,88)
    # All comparison losses are in ten-thousandths.
    losses = {84:(43,)*5,86:(0,)*6,88:(60,)*6}

    def drawing(self):
        X,p,L = self.critical(self.winner)
        normal,arms,links,_ = diagram(self.winner)
        # Reflection in the horizontal axis fixes the seed box.
        axis = normal[0]
        reflected = flat([difference(times(2*dot(axis,X[j]),axis),X[j])
                          for j in (2,3,0,1,7,6,5,4)])+[p[j] for j in (0,7,6,5,4,3,2,1)]
        start = self.parameters()[str(self.winner)]["seed"]
        check(all((x-million(u)).norm()<Q(".00001") for x,u in zip(reflected,start,strict=True)),
              "reflection preserves the root")
        check(all((p[(j-1)%8]-p[j]).lo*(p[(j-1)%8]-p[j]).hi>0 for j in range(8))
              and all((p[l]-p[r]).lo*(p[l]-p[r]).hi>0 for _,_,l,r in links),"nonzero turns")
        arcs = []
        def add(i,j,A,B,t,side=None):
            tri = tangent_triangle(A,B,t)
            for a,u in enumerate(tri):
                for h,n in enumerate(NORMAL):
                    if a!=0 or h!=side:
                        check(smaller(dot(u,n),1),"arc containment")
            arcs.append(((i,j),tri))
        last = {}
        for j,(a,n) in enumerate(zip(arms,normal)):
            t = p[(j-1)%8]-p[j]
            H,off = wall(X[a],n,t)
            h = sum(WORD[self.winner][:j])%4
            check(off.norm()<1,"wall fit")
            if h in last:
                check(smaller(last[h],off),"wall order")
            last[h] = off
            add(8+j,a,H,X[a],t,h)
        for a,b,l,r in links:
            add(a,b,X[a],X[b],p[l]-p[r])
        for a,b in combinations(arcs,2):
            if separate(a,b):
                continue
            n = difference(a[1][2],b[1][2])
            check(max(dot(n,x).hi for x in b[1])<min(dot(n,x).lo for x in a[1]),
                  f"triangle separation {a[0]} {b[0]}")
        check(len(arcs)==16,"drawing")
        check((L*RAD).within("11.70288035408933","11.70288035408934") and
              smaller(L*RAD,T),"cutoff")
        check((4+L).within("11.801920236059554","11.801920236059555"),"printed value")
        print("Winning drawing, 120 arc pairs separated.",flush=True)


if __name__=="__main__":
    SquareNine().run()
