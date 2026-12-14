#!/usr/bin/env python3
"""Certify the five-arm formula at the finite sizes 9 <= m < 800.

All variables are enclosed on the 10^-44 grid of six_local.py. The only
floating-point operations are proposals for a matrix or an integer index,
with their required properties checked afterwards.
"""
from functools import cache
from itertools import product, combinations_with_replacement, combinations
from five_disk import reference, normal
from five_local import (Q, R, PI, val, check, mid, sq, trig, tan, larger, smaller,
                        around, variables, F, geom, action, local,
                        wall, dot, tangent_triangle, separate)
from six_local import Jet

B = 1 << 50
U = ((71165,34674,44327,21595),(34674,52225,21595,10519),
     (44327,21595,71165,34674),(21595,10519,34674,52225))


@cache
def limiting():
    a,b,h,l,e,p,q,alpha,g0 = reference()
    norm = (sq(a)+sq(b-h)).sqrt()
    return a/norm,(b-h)/norm,[a,b,a,b,val(0),h,p,q,p,q,val(0),val(0)]


def part(g,z):
    u,v,w,h,p,q,t = variables(z)
    a,al,ae,c,s,C,S = g
    y,Y = u*c+v*s,u*C+v*S
    dl,dh = (2-y)*(v*c-u*s),(2-Y)*(v*C-u*S)
    G = -(dh-dl)/2+(a-ae)
    H = -(dl-(2+h)*w+u*h-v*w)/2+(a-al)
    c0,s0,_ = limiting()
    st,nct = normal(t)
    ca,sa = -nct*c0-st*s0,-nct*s0+st*c0
    d = ((u-w)*ca+(v-h)*sa)/2
    check(larger(d.x,0) and larger(1-y.x,0) and larger(1-Y.x,0),"positive distances")
    return F(p,1-Y)+F(p-q,1-y)+2*F(q,d)+p*G+q*H


def augmented(m,k,z):
    Z = val(0)
    f = Jet(Z,[Z]*12,[[Z]*12 for _ in range(12)])
    def put(g,idx):
        f.x += g.x
        for i,(a,s) in enumerate(idx):
            f.g[a] += s*g.g[i]
            for j,(b,t) in enumerate(idx):
                f.h[a][b] += s*t*g.h[i][j]
    for j in (0,1):
        idx = (2*j,2*j+1,4,5,6+2*j,7+2*j,10+j)
        sign = [(i,-1 if j and i==4 else 1) for i in idx]
        g = part(geom(m,k[2*j:2*j+2]),[s*z[i] for i,s in sign])
        put(g,sign)
    h,q,r = variables([z[i] for i in (5,7,9)])
    put(F(q-r,1+h),[(5,1),(7,1),(9,1)])
    return f


def solve(H,g):
    # Gaussian elimination with row pivoting, throughout the given intervals.
    n = len(g)
    table = [row+[b] for row,b in zip(H,g)]
    for i in range(n):
        j = max(range(i,n),key=lambda j:table[j][i].norm())
        table[i],table[j] = table[j],table[i]
        row = table[i]
        pivot = row[i]
        check(pivot.lo*pivot.hi>0,"nonzero Newton pivot")
        for j in range(i+1,n):
            r = table[j]
            t = r[i]/pivot
            for k in range(i+1,n+1):
                r[k] -= t*row[k]
    out = [val(0)]*n
    for i in range(n-1,-1,-1):
        a = table[i]
        out[i] = (a[n]-dot(a[i+1:n],out[i+1:]))/a[i]
    return out


def inverse_proposal(H):
    # Generate a fixed exact preconditioner. Its accuracy is checked by norm().
    n = len(H)
    a = [[(w.lo+w.hi)/(2*R) for w in r]+[float(j==i) for j in range(n)]
         for i,r in enumerate(H)]
    for i in range(n):
        j = max(range(i,n),key=lambda j:abs(a[j][i]))
        a[i],a[j] = a[j],a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [[val(Q(round(x*10**12),10**12)) for x in r[n:]] for r in a]


def norm(P,H):
    return max(sum((int(i==j)-dot(row,col)).norm() for j,col in enumerate(zip(*H)))
               for i,row in enumerate(P))


def stationary(m,k):
    z = limiting()[2]
    for _ in range(4):
        f = augmented(m,k,z)
        z = [x-d for x,d in zip(z,solve(f.h,f.g))]
    # Two more steps on point centers merely propose an accurate reference.
    c = list(map(mid,z))
    for _ in range(2):
        f = augmented(m,k,c)
        c = [mid(x-d) for x,d in zip(c,solve(f.h,f.g))]
    check(all((x-y).norm()<Q("1e-7") for x,y in zip(z,c)),"fourth Newton iterate")
    f = augmented(m,k,c)
    P = inverse_proposal(f.h)
    check(all(dot(row,f.g).norm()<Q("1e-20") for row in P),"small residual")
    W = augmented(m,k,[around(x,Q("1e-5")) for x in c])
    check(norm(P,W.h)<Q(".1"),"uniform preconditioner")
    root = [around(x,Q("1e-18")) for x in c[:10]]
    return root,action(m,k,variables(root)).x


def drawing(m,k,z):
    u,v,U,V,w,h,p,q,P,Q0 = z
    Z = w,h
    t = tan(PI/m)
    curves = []
    def add(i,j,A,D,f,outer):
        tri = tangent_triangle(A,D,f)
        for x in tri[int(outer):]:
            check(smaller(sq(x[0])+sq(x[1]),1),"inside incircle")
        curves.append(((i,j),tri))
    def arm(i,j,X,a,f):
        s,c = trig(2*a*PI/m)
        D,y = wall(X,(s,-c),f)
        check(y.norm()<Q(t.lo,R),"wall offset")
        add(i,j,D,X,f,True)
    check(min(k)>0 and sum(k)<m,"strict wall order")
    arm(0,7,Z,0,Q0-q)
    for i,X,s,f,r in [(0,(u,v),1,p,q),(1,(-U,V),-1,P,Q0)]:
        l,e = k[2*i:2*i+2]
        arm(1+3*i,5+i,X,s*l,s*(r-f))
        arm(2+i,5+i,X,s*(l+e),s*f)
        add(5+i,7,X,Z,s*r,False)
    for a,b in combinations(curves,2):
        check(separate(a,b),f"arcs {a[0]}, {b[0]}")


def nearest(y):
    i = round(y.middle())
    check((y-i).norm()<Q(1,2),"nearest side step")
    return i


def choices(m):
    *_,l,e,p,q,alpha,g0 = reference()
    x = PI/m
    i,j = nearest(l/(2*x)),nearest(e/(2*x))
    opts = list(product(range(i-2,i+3),range(j-2,j+3)))
    out = []
    for a,b in combinations_with_replacement(opts,2):
        if max(abs(a[0]-i),abs(a[1]-j),abs(b[0]-i),abs(b[1]-j))>1:
            continue
        g = a+b
        y = [2*k-t/x for k,t in zip(g,[l,e,l,e])]
        score = dot(y,[dot(row,y) for row in U])
        if smaller(score,125000):
            out.append(g)
        else:
            check(larger(score,125000),"ambiguous score")
    check(1<=len(out)<=3,"number of roots")
    return x,opts,out


def angular_cost(x,k):
    l,e = reference()[3:5]
    a,b = 2*k[0]*x-l,2*k[1]*x-e
    return (7*sq(a)+7*a*b+11*sq(b))/100


def candidates(m):
    x,opts,names = choices(m)
    data = []
    for k in names:
        z,L = stationary(m,k)
        drawing(m,k,z)
        data.append((L,k,z))
    data.sort(key=lambda a:a[0].lo)
    L,k,z = data[0]
    check(all(smaller(L,v) for v,j,r in data[1:]),"unique choice")
    check(smaller(L,"4.860" if m<16 else "4.846"),"attaining length")
    radius = L-2*reference()[-1]+val(".13")*(tan(x)/x-1)
    check(larger(radius,0) and smaller(radius,val(".60")*sq(x)),"angle cutoff")
    costs = {a:angular_cost(x,a) for a in opts}
    tests = [(a+b,radius-costs[a]-costs[b]) for a,b in combinations_with_replacement(opts,2)
             if min(a+b)>=0 and sum(a+b)<=m and radius.hi>=costs[a].lo+costs[b].lo]
    check(k in [g for g,c in tests],"winning tuple included")
    pivot = local(m,k,z,Q(".001"),Q("1.4"),[145]*7)
    return L,k,z,tests,len(data),pivot


def enclose(x):
    return [x.lo*B//R,-(-x.hi*B//R)]


def record(m):
    L,k,z,tests,n,pivot = candidates(m)
    cases = []
    for g,cost in tests:
        row = [m,*g,int(k==g),enclose(L)[1],enclose(cost)[1]]
        for y in geom(m,g[:2])+geom(m,g[2:])+tuple(z):
            row.extend(enclose(y))
        cases.append(" ".join(map(str,row))+"\n")
    return m,k,L.lo,L.hi,pivot,n,cases


def run(first,last,jobs,checker,verbose=False):
    import multiprocessing as mp
    import subprocess
    from collections import Counter
    check(9<=first<=last<=799,"finite range")
    counts = Counter()
    pivots = []
    lines = []
    with mp.Pool(jobs) as pool:
        for m,k,lo,hi,p,n,cases in pool.imap(record,range(first,last+1)):
            counts[n] += 1
            pivots.append(p)
            lines.extend(cases)
            if verbose or m%100==0:
                print("m",m,"winner",k,"internal",lo/R,"tuples",len(cases),flush=True)
    print("Sizes by number of candidates",dict(counts),"roots",sum(i*n for i,n in counts.items()),
          "tuples",len(lines),"least local pivot",min(pivots)/R,flush=True)
    subprocess.run([checker,str(len(lines))],input="".join(lines),text=True,check=True)


if __name__=="__main__":
    import argparse
    import os
    from pathlib import Path
    import subprocess
    import tempfile
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first",type=int,default=9)
    parser.add_argument("--last",type=int,default=799)
    parser.add_argument("--jobs",type=int,default=min(os.cpu_count() or 1,4))
    parser.add_argument("--verbose",action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        exe = str(Path(temp)/"finite")
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3",str(src),"-o",exe],check=True)
        run(args.first,args.last,args.jobs,exe,args.verbose)
