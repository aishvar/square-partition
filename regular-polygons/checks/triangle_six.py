#!/usr/bin/env python3
"""Six equal areas in an equilateral triangle. Check all graphs and witnesses."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json

from graphs import N, bitset, check, root_area
from pentagon import M, arctan, root, high
from six import canonical, edge, pairs_of, permute, possibilities, subwalls


def constants():
    a,b = arctan(5)
    c,d = arctan(239)
    pi = Q("3.14159")
    check(pi < 16*a-4*d, "Machin's identity")
    s,S = root(8*root(3)),high(8*high(3))
    check(S*high(3) < Q("6.44743"), "target length")
    check((3*S/2+Q("6.44743"))/root(pi)-6 < Q(".788") < Q(".56")*root(2),
          "fragmentation budget")
    check(root(2*pi/3)*(1+root(2))/6 > Q(".58"), "merger saving")
    def vector(x,X,y,Y):
        return ((x*M//1,X*M//1+1),(y*M//1,Y*M//1+1))
    v,V = root(3)*s/2, high(3)*S/2
    return [vector(s,S,0,0),vector(-S/2,-s/2,v,V),vector(-S/2,-s/2,-V,-v)]


def witness(record, normals):
    walls, pairs, bodies = (record[k] for k in ("walls","pairs","bodies"))
    check(len(walls)==3 and all(walls) and len(bodies)==6, "missing wall or label")
    check(all(type(i) is int and 0<=i<6 for row in walls+pairs for i in row), "bad index")
    roots = [root_area(body) for body in bodies]
    mask = 0
    for i,j in pairs:
        check(i!=j, "loop")
        mask |= edge(i,j)
        for x,y in bodies[i]:
            for u,v in bodies[j]:
                check((x-u)**2+(y-v)**2 <= N**2, "excess cross-distance")
    cost = 0
    for wall,((a,A),(b,B)) in zip(walls,normals):
        cost += max(max(a*x,A*x)+max(b*y,B*y) for i in wall for x,y in bodies[i])
    # The full expression stays increasing in each area root after the penalty.
    penalty = (112*max(0,max(roots)-290000)+99)//100
    value = 2*sum(roots)+(-cost)//M-penalty
    check(value >= 6_448_000, f"insufficient bound {value}/{N}")
    return tuple(map(bitset,walls)),mask,value


def central_tree():
    walls = ((0,1,2),(2,3,4),(4,5,0))
    mask = sum(edge(i,(i+1)%6) for i in range(6))
    mask |= edge(1,3)|edge(1,5)|edge(3,5)
    return tuple(map(bitset,walls)),mask


def main():
    normals = constants()
    records = json.loads(Path(__file__).with_name("triangle-six-bodies.json").read_text())
    certificates = [witness(rec,normals) for rec in records]
    print(len(certificates), "witnesses. Minimum rounded value",min(z[2] for z in certificates))
    coverage = defaultdict(set)
    for f,e,_ in certificates:
        for walls in subwalls(f):
            key,maps = canonical(walls)
            coverage[key].update(permute(e,p) for p in maps)
    f0,e0 = central_tree()
    tree,maps = canonical(f0)
    tree_masks = {permute(e0,p) for p in maps}
    # Test all graph and placement combinations before any maximality reduction.
    classes = {}
    counts = Counter()
    for walls,edges in possibilities(3):
        for f in walls:
            key,maps = canonical(f)
            for e in edges:
                a = permute(e,maps[0])
                if (key,a) not in classes:
                    if (32767 in coverage[key] or
                        any(a&b==a for b in coverage[key])):
                        classes[key,a] = "polygon"
                    elif key==tree and a in tree_masks:
                        classes[key,a] = "tree"
                    else:
                        raise ValueError(f"uncovered pattern {f}, {pairs_of(e)}")
                counts[classes[key,a]] += 1
    print("Raw counts",dict(counts),"after canonical wall ordering",dict(Counter(classes.values())))
    check(counts=={"polygon":265336,"tree":1} and len(certificates)==416, "missing case")
    check(Counter(classes.values())=={"polygon":103756,"tree":1}, "class count")
    print("All six-region triangle calculations passed.")


if __name__=="__main__":
    main()
