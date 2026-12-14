#!/usr/bin/env python3
"""Eight equal pieces in an equilateral triangle. Critical points and comparisons.

Compute all reference enclosures on the rational grid, check the winning
drawing, and verify the local Hessians. Pass only outward-rounded intervals
to the independent fixed-grid subdivision program. Run triangle_eight.py
first to certify the position and length limits used here.
"""
from itertools import combinations

from four_common import Q, R, check, smaller, larger
from five_local import times, dot, wall, tangent_triangle, separate
from junctions import JunctionProof, difference, flat, million
import triangle_eight as proof
from triangle_eight import S3, RAD, NORMAL, T, WORD, diagram


class TriangleEight(JunctionProof):
    reduction = proof
    n, area, turn, winner = 8, 3*S3/8, S3, 25
    local = Q(".00005")
    source = "triangle_eight_boxes.cpp"
    splits = "triangle-eight-splits.json"
    order = (25,24,26,5,8,6)
    # All comparison losses are in ten-thousandths.
    losses = {24:(140,)*5,25:(0,)*5,26:(200,)*6,5:(100,)*4,
              6:(5,15,45,5),8:(40,)*3}

    def drawing(self):
        X,p,L = self.critical(self.winner)
        normal,arms,links,_ = diagram(self.winner)
        # Reflection across the axis of the middle arm exchanges the two ears.
        axis = normal[3]
        reflected = flat([difference(times(2*dot(axis,X[j]),axis),X[j])
                          for j in (4,5,6,3,0,1,2)])+[p[j] for j in (5,4,3,2,1,0,6)]
        start = self.parameters()[str(self.winner)]["seed"]
        check(all((x-million(u)).norm()<Q(".00001") for x,u in zip(reflected,start,strict=True)),
              "reflection preserves the root")
        check(all((p[(j-1)%7]-p[j]).lo*(p[(j-1)%7]-p[j]).hi>0 for j in range(7) if j!=3)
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
            t = p[(j-1)%7]-p[j]
            H,off = wall(X[a],n,t)
            h = sum(WORD[self.winner][:j])%3
            check(off.norm()<Q(S3.lo,R),"wall fit")
            if h in last:
                check(smaller(last[h],off),"wall order")
            last[h] = off
            add(7+j,a,H,X[a],t,h)
        for a,b,l,r in links:
            add(a,b,X[a],X[b],p[l]-p[r])
        for a,b in combinations(arcs,2):
            if separate(a,b):
                continue
            n = difference(a[1][2],b[1][2])
            check(max(dot(n,x).hi for x in b[1])<min(dot(n,x).lo for x in a[1]),
                  f"triangle separation {a[0]} {b[0]}")
        check(len(arcs)==14,"drawing")
        check((L*RAD).within("9.86445558490929","9.86445558490930") and
              smaller(L*RAD,T),"cutoff")
        check(L.within("7.95003552401425","7.95003552401426") and
              (3+L/S3).within("7.58995514985671","7.58995514985672"),"printed values")
        print("Winning drawing, 91 arc pairs separated.",flush=True)

    def recipient(self,i,a,j):
        # The coordinate indexed by 5 in diagram 8-6 moves 5, 6 and 7 together.
        if i==6 and 5 in a and j in (6,7):
            check(j not in a,"one active coordinate per endpoint")
            return 5
        return j if j in a else -1

    def price_limits(self,i,limits0,p,ref,count,lo,hi):
        if i==6:
            limits0[5] = Q("-.94"),Q(".36")
            limits0[6] = limits0[7] = Q("-.77"),Q(".90")
            d = p[5]-p[ref]
            check(d.within("-.292","-.291"),"shared coordinate origin")
            check(count[5]==1 and ref==0 and larger(limits0[6][0]+limits0[5][0]-d,lo)
                  and smaller(limits0[6][1]+limits0[5][1]-d,hi),"combined prices")


if __name__=="__main__":
    TriangleEight().run()
