#!/usr/bin/env python3
"""Enclose all three critical points and certify the sharp comparison in a triangle.

First run triangle_nine.py to check the length and coordinate bounds.
"""
from itertools import combinations

from four_common import Q, R, check, smaller
from five_local import times, dot, wall, tangent_triangle, separate
from junctions import JunctionProof, difference, flat, million
import triangle_nine as proof
from triangle_nine import S3, RAD, NORMAL, T, WORD, diagram


class TriangleNine(JunctionProof):
    reduction = proof
    n, area, turn, winner = 9, S3/3, S3, 85
    local = Q(".00005")
    source = "triangle_nine_boxes.cpp"
    splits = "triangle-nine-splits.json"
    order = (85,87,13)
    # All comparison losses are in ten-thousandths.
    losses = {85:(0,)*5,87:(80,)*6,13:(190,)*5}

    def drawing(self):
        X,p,L = self.critical(self.winner)
        normal,arms,links,_ = diagram(self.winner)
        # Reflection in the horizontal axis fixes the seed box.
        axis = normal[0]
        reflected = flat([difference(times(2*dot(axis,X[j]),axis),X[j])
                          for j in (2,3,0,1,7,5,6,4)])+[p[j] for j in (0,7,6,5,4,3,2,1)]
        start = self.parameters()[str(self.winner)]["seed"]
        check(all((x-million(u)).norm()<Q(".00001") for x,u in zip(reflected,start,strict=True)),
              "reflection preserves the root")
        check(all((p[(j-1)%8]-p[j]).lo*(p[(j-1)%8]-p[j]).hi>0 for j in range(8) if j not in (4,5))
              and all((p[l]-p[r]).lo*(p[l]-p[r]).hi>0 for _,_,l,r in links if (l,r)!=(3,5)),"nonzero turns")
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
            h = sum(WORD[self.winner][:j])%3
            check(off.norm()<Q(S3.lo,R),"wall fit")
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
        check((L*RAD).within("11.2601083648763","11.2601083648764") and
              smaller(L*RAD,T),"cutoff")
        check(L.within("8.555832159937023","8.555832159937024") and
              (3+L/S3).within("7.939712000680897","7.939712000680898"),"printed value")
        print("Winning drawing, 120 arc pairs separated.",flush=True)


if __name__=="__main__":
    TriangleNine().run()
