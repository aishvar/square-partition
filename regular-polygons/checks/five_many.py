#!/usr/bin/env python3
"""The uniform calculation for the five-arm theorem, m >= 800.

Integer intervals enclose the coefficients of the Taylor polynomial,
matrix and tensor norm tests, rounding, and the circular drawings.
Nothing here samples a finite list of polygon sizes.
"""
from functools import cache
from itertools import product, combinations
from math import factorial, comb
from collections import Counter
from five_disk import (reference, Q, val, PI, R, check, around, trig, sq, dot,
                       positive, larger, smaller, digits)
from four_common import I, square, tan
from five_local import tangent_triangle, separate, plus, times

N = 16
ZERO = val(0)


class Poly:
    """Multivariate Taylor polynomial through order three, ordinary coefficients."""
    def __init__(self,c):
        self.c = c if isinstance(c,dict) else {():val(c)}

    def __add__(self,y):
        if not isinstance(y,Poly):
            y = Poly(y)
        out = self.c.copy()
        for k,x in y.c.items():
            out[k] = out.get(k,ZERO)+x
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-x for k,x in self.c.items()})

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        if not isinstance(y,Poly):
            y = val(y)
            return Poly({k:x*y for k,x in self.c.items()})
        out = {}
        for a,u in self.c.items():
            for b,v in y.c.items():
                if len(a)+len(b)<=3:
                    k = tuple(sorted(a+b))
                    out[k] = out.get(k,ZERO)+u*v
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self,t):
        return self*(val(1)/t)

    def deriv(self,*key):
        f = 1
        for k in Counter(key).values():
            f *= factorial(k)
        return f*self.c.get(tuple(sorted(key)),ZERO)

    @property
    def x(self):
        return self.c.get((),ZERO)

    def chain(self,coefs):
        shift = Poly({k:v for k,v in self.c.items() if k})
        out = Poly(coefs[-1])
        for x in coefs[-2::-1]:
            out = out*shift+x
        return out


def angle(t):
    s,c = trig(t.x)
    return t.chain([s,c,-s/2,-c/6]),t.chain([c,-s,-c/2,s/6])


@cache
def series(a,b,offset):
    """f(z) = int_0^1 sqrt(1-s^2 z^2) ds, or (1-sqrt(1-z^2))/z."""
    x = I(a,b)
    J = 88
    check(x.norm()<Q(".43"),"center power series")
    powers = [val(1)]
    for _ in range(2*J):
        powers.append(powers[-1]*x)
    out = [val(int(not offset)),ZERO,ZERO,ZERO]
    for k in range(1,J+1):
        p = 2*k-int(offset)
        c = val(Q(comb(2*k,k),4**k*(2*k-1)))
        if not offset:
            c = -c/(2*k+1)
        for r in range(min(p,3)+1):
            out[r] += c*comb(p,r)*powers[p-r]
    # For degree d >= 177 bound each derivative coefficient by d^3.
    check(2*(2*J+1)**3*Q(".43")**(2*J-2)<Q("1e-40"),"tail")
    return [around(v,Q("1e-40")) for v in out]


def primitive(d,t,offset=False):
    z = d*t
    return z.chain(series(z.x.lo,z.x.hi,offset))*d


def coordinate(i,x):
    return Poly({():val(x),(i,):val(1)})


def variables():
    u,v,h,l,e,p,q,_,_ = reference()
    return [coordinate(j,t) for j,t in enumerate(
        [u,v,u,v,0,h,l,e,l,e,p,q,p,q,0,0])]


def polynomials():
    # variables = positions (6), angles (4), prices (4), link angles (2).
    u,v,U,V,w,h,l,e,L,E,p,q,P,F,t,T = variables()
    def part(x,y,z,l,e,p,q,t):
        def arm(a,f):
            s,c = angle(a)
            d = 1-x*s+y*c
            Y = y*s+x*c
            return (primitive(d,f)-(1+d)*Y*f/2,
                    Y+primitive(d,f,True))
        top,o1 = arm(l+e,p)
        low,o2 = arm(l,q-p)
        A,B = x-z,y-h
        rho = (sq(A.x)+sq(B.x)).sqrt()
        c0,s0 = A.x/rho,B.x/rho
        st,ct = angle(t)
        d = (A*(ct*c0-st*s0)+B*(ct*s0+st*c0))/2
        b = p*(-e/2+PI/5)+q*(-l/2+PI/5)
        return (top+low+2*primitive(d,q)+q*((2+h)*z-x*h+y*z)/2+b,
                b,[o1,o2])
    a,b,r = part(u,v,w,l,e,p,q,t)
    A,B,s = part(U,V,-w,L,E,P,F,T)
    action = a+A+primitive(1+h,q-F)
    offsets = r+s+[w+primitive(1+h,F-q,True)]
    check((action.x-2*reference()[-1]).norm()<Q("1e-20"),"limiting value")
    for f in offsets:
        check(f.x.norm()<Q("1e-20"),"limiting offset")
    check(all(action.deriv(i).norm()<Q("1e-20") for i in range(16)),"stationarity")
    return action,b+B,offsets


def rows(n):
    return range(n)


def trans(A):
    return list(map(list,zip(*A)))


def matrix(n,m,f):
    return [[f(i,j) for j in rows(m)] for i in rows(n)]


def eye(n):
    return matrix(n,n,lambda i,j:val(int(i==j)))


def zeros(n,m):
    return [[ZERO]*m for i in rows(n)]


def add(A,B):
    return [[a+b for a,b in zip(r,s)] for r,s in zip(A,B)]


def scale(t,A):
    return [[x*t for x in r] for r in A]


def multiply(A,B):
    cols = trans(B)
    return [[dot(r,c) for c in cols] for r in A]


def pull(A,B):
    return multiply(trans(B),multiply(A,B))


def corner(A,n,m=None):
    if m is None:
        m = len(A)
    return [r[n:m] for r in A[n:m]]


def inverse(A):
    """Interval Gauss-Jordan. Positive pivots are checked."""
    n = len(A)
    a = [r+s for r,s in zip(A,eye(n))]
    for i in range(n):
        p = a[i][i]
        check(larger(p,0),"matrix inversion")
        a[i] = [x/p for x in a[i]]
        for j in range(n):
            if i!=j:
                a[j] = [y-a[j][i]*x for y,x in zip(a[j],a[i])]
    return [r[n:] for r in a]


def hessian(f):
    return matrix(N,N,lambda i,j:f.deriv(i,j))


def norms(H):
    M = scale(-1,corner(H,10))
    positive(M)
    K = multiply(inverse(M),[r[:10] for r in H[10:]])
    embed = eye(10)+K
    J = pull(H,embed)
    positive(J)
    W = scale(-1,multiply(inverse(corner(J,0,6)),[r[6:] for r in J[:6]]))
    graph = W+eye(4)
    S = pull(J,graph)
    positive(S)
    # Norm in original coordinates: H plus twice the positive
    # multiplier-error quadratic form.
    mu = [r+t for r,t in zip(scale(-1,K),eye(6))]
    A = add(H,scale(2,pull(M,mu)))
    positive(A)
    inv = inverse(A)
    T = multiply(embed,graph)
    ang = multiply(T,multiply(inverse(S),trans(T)))
    D = zeros(10,10)
    for i,t in enumerate((".1",".1",".1",".1",".2",".2",".07",".11",".07",".11")):
        D[i][i] = val(t)
    for i in (6,8):
        D[i][i+1] = D[i+1][i] = val(".035")
    positive(add(scale(90,D),scale(-1,J)))
    positive(add(scale(Q("3.1"),S),scale(-1,corner(A,6,10))))
    return A,inv,ang,S


def cubic(f,A,inv):
    # Frobenius norm squared of D^3 f[z,.,.] in the A metric is z^T C z.
    T = [matrix(N,N,lambda i,j:f.deriv(k,i,j)) for k in rows(N)]
    D = [pull(t,inv) for t in T]
    C = matrix(N,N,lambda i,j:sum(dot(x,y) for x,y in zip(T[i],D[j])))
    pivot = positive(add(scale(100,A),scale(-1,C)))
    print("Cubic norm below 10, comparison pivot",pivot/R)


def norm_checks(action,beta,offsets):
    A,M,ang,S = norms(hessian(action))
    cubic(action,A,M)
    bh = hessian(beta)
    positive(add(scale(Q("3.1"),A),bh))
    positive(add(scale(Q("3.1"),A),scale(-1,bh)))
    def check_form(v,P,c):
        out = sum(x*dot(row,v) for x,row in zip(v,P))
        check(smaller(out,sq(val(c))),f"dual norm {c}")
    def check_pair(a,b,c):
        mat = pull(M,trans([a,b]))
        positive(add(scale(sq(val(c)),eye(2)),scale(-1,mat)))
    check_form([beta.deriv(i) for i in rows(N)],M,".45")
    check(beta.x.within("-.084","-.083"),"area parameter slope")
    rem = add(M,scale(-1,ang))
    for f in offsets:
        v = [f.deriv(i) for i in rows(N)]
        check_form(v,ang,".74")
        check_form(v,rem,".9")
    e = eye(N)
    def join(i,j,s=1):
        return [x+s*y for x,y in zip(e[i],e[j])]
    for i in (0,2):
        a = i//2
        check_pair(e[i],e[i+1],".54")
        check_pair(join(i,4,-1 if not i else 1),join(i+1,5,-1),".72")
        for v,c in [(e[6+i],"1.75"),(join(6+i,7+i),"1.75"),
                    (e[10+i],"2.75"),(e[11+i],"3.5"),(join(10+i,11+i,-1),"3.17"),
                    (e[14+a],"3.01")]:
            check_form(v,M,c)
    check_pair(e[4],e[5],".56")
    check_form(join(11,13,-1),M,"2.86")
    return S


def product4(a,b):
    return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k)
            for k in range(5)]


def length_coeffs(initial,radius,speed,turn):
    m,r,s,c = map(val,(initial,radius,speed,turn))
    out = [m]
    power = val(1)
    for j in range(1,5):
        out.append((r*c+j*s)*power/factorial(j))
        power *= c
    return out


def fourth(d,p,t,wall=None,offset=False):
    # Positive majorants for mixed derivatives divided by factorials.
    v = [val(p),val(t)]
    z = product4(d,v)
    check(smaller(sum(x*Q(1,100**i) for i,x in enumerate(z)),".60"),"positive series")
    f = [val(int(not offset))]+[ZERO]*4
    z2 = product4(z,z)
    pow0 = z if offset else z2
    for k in range(1,101):
        a = val(Q(comb(2*k,k),4**k*(2*k-1)))
        if not offset:
            a /= (2*k+1)
        f = [x+y*a for x,y in zip(f,pow0)]
        pow0 = product4(pow0,z2)
    # At t=.01 every coefficient after this tail contributes at most
    # .6^201/.4 to its value. All coefficients of these majorants are >= 0.
    check(Q(".6")**201*10**8/Q(".4")<Q("1e-34"),"majorant tail")
    f = [x+val("1e-34") for x in f]
    if not offset:
        f[0] = val(1)
    out = product4(d,f)
    if wall:
        b = [1+d[0]]+d[1:]
        addend = wall if offset else [x/2 for x in product4(v,product4(b,wall))]
        out = [x+y for x,y in zip(out,addend)]
    return 2*out[2] if offset else 24*out[4]


def majorants():
    a,b,h,l,e,p,q,alpha,g = reference()
    s,c = trig(l+e)
    S,C = trig(l)
    top,low = 1-a*s+b*c,1-a*S+b*C
    rho = (sq(a)+sq(b)).sqrt()
    d0 = (sq(a)+sq(b-h)).sqrt()/2
    r = val(".03")
    check(smaller(rho,".221") and smaller(d0,".126"),"disk radii")
    shift = r*(val(".54")+val("1.75")*rho)
    for f,limit in [(top+shift,".92"),(low+shift,".83"),(1+h+r*val(".56"),".91"),
                    (p+r*val("2.75"),".55"),(p-q+r*val("3.17"),".37"),
                    (q+r*val("3.5"),".30")]:
        check(smaller(f,limit),"ball ranges")
    check(larger(d0-r*val(".36")-val(".126")*sq(r*val("3.01"))/2,0),
          "positive link projections")
    Y = length_coeffs(".24",".24",".54","1.75")
    top = length_coeffs(".92",".24",".54","1.75")
    low = length_coeffs(".83",".24",".54","1.75")
    mid = list(map(val,(".91",".56",0,0,0)))
    link = length_coeffs(".14",".14",".36","3.01")
    terms = [(top,".55","2.75",Y),(low,".37","3.17",Y),
             (mid,".09","2.86",None),(link,".30","3.5",None)]
    for i,(t,j) in enumerate(zip(terms,(1025,691,65,86))):
        check(smaller(fourth(*t),j),"fourth derivative")
        if i!=3:
            bound = ("16.173","11.290","3.356")[i]
            check(smaller(fourth(*t,offset=True),bound),"wall-coordinate derivatives")
    check(2*(1025+691)+65+4*86<4000,"sum of fourth derivatives")


def lattice(S):
    # In the normalized (l,e) phases one side step is 2. Cover the phase square
    # by dyadic squares. On each one a single pair of integer corrections works.
    b,c,d = 34674,44327,21595
    U = [[71165,b,c,d],[b,52225,d,10519],[c,d,71165,b],[d,10519,b,52225]]
    positive(add([[val(Q(x,100000)) for x in r] for r in U],scale(-1,S)))
    positive(add(S,scale(Q("-.18"),eye(4))))
    positive(add(scale(Q(".001"),eye(4)),add(S,scale(-1,[[val(Q(x,100000)) for x in r] for r in U]))))
    R0 = 512
    def test(x,y,i,j,k,l):
        A,B,C,D = x+2*i*R0,y+2*j*R0,x+2*k*R0,y+2*l*R0
        n = (71165*(A*A+C*C)+52225*(B*B+D*D)+2*b*(A*B+C*D)
             +2*c*A*C+2*d*(A*D+B*C)+21038*B*D)
        return n<=110000*R0**2
    opts = list(product((0,1,-1),repeat=2))
    pairs = [a+b for a in opts for b in opts if a<=b]
    count = 0
    todo = [(-R0,-R0,2*R0)]
    while todo:
        x,y,w = todo.pop()
        if any(all(test(x+i*w,y+j*w,*s) for i,j in product((0,1),repeat=2))
               for s in pairs):
            count += 1
        else:
            check(w%2==0,"phase cover")
            w //= 2
            todo.extend((x+i*w,y+j*w,w) for i,j in product((0,1),repeat=2))
    print("Lattice cover",count,"squares")
    # Count possibly accepted pairs on each square via an affine tangent.
    # Centers (i,j) are in units of 1/32. The side-step correction is 64.
    for i,j in product(range(-31,32,2),repeat=2):
        possible = 0
        for A,B,C,D in pairs:
            v = (i+64*A,j+64*B,i+64*C,j+64*D)
            g = [dot(row,v) for row in U]
            bound = dot(v,g)-2*(abs(g[0]+g[2])+abs(g[1]+g[3]))
            possible += bound<=125000*32**2
        check(possible<=3,"candidate count")


def drawing():
    a,b,h,l,e,p,q,alpha,g = reference()
    r = Q(".00452")
    def widen(x,s):
        return around(x,r*Q(s))
    x,y = widen(a,".54"),widen(b,".54")
    Z = widen(0,".56"),widen(h,".56")
    X,Y = (x,y),(-x,y)
    top = widen(p,"2.75")
    low = widen(q-p,"3.17")
    link = widen(q,"3.5")
    mid = widen(0,"2.86")
    curves = []
    def add(i,j,A,B,t,external):
        tri = tangent_triangle(A,B,t)
        for P in tri[int(external):]:
            check(smaller(sq(P[0])+sq(P[1]),1),"inside incircle")
        curves.append(((i,j),tri))
    def arm(i,j,X,ang,t):
        s,c = trig(widen(ang,"1.75"))
        # Each offset is already < x <= .004 by the derivative argument.
        A = plus((s,-c),times(around(0,Q(".004")),(c,s)))
        add(i,j,A,X,t,True)
    arm(1,5,X,l,low)
    arm(2,5,X,l+e,top)
    arm(3,6,Y,-l-e,-top)
    arm(4,6,Y,-l,-low)
    arm(0,7,Z,val(0),mid)
    add(5,7,X,Z,link,False)
    add(6,7,Y,Z,-link,False)
    for a,b in combinations(curves,2):
        check(separate(a,b),f"separate arcs {a[0]}, {b[0]}")



def scalar_bounds():
    """Sections 5 and 7–9. All majorants are increasing in x >= 0."""
    x = Q(".004")
    eta = Q(".34")*x*x
    check(smaller(PI/800,x) and smaller(1+sq(tan(val(x))),"1.02"),"large polygon size")
    check(Q("1.25")/Q(".18") < Q("2.64")**2, "nearest and adjacent steps")
    l,e = reference()[3:5]
    check(larger(l,Q("2.64")*x) and larger(e,Q("2.64")*x) and
          smaller(l+e+Q("5.28")*x,PI),"positive side steps")
    a,b = Q("1.12"),Q(".05")
    R = Q("1.13")*x
    check(Q("1.25")<a*a and (a*a+b*b)*x*x < R*R and R<=Q(".00452"),"residual ball")
    def E(t):
        return 10*t**3/6+4000*t**4/24+eta*(Q(".45")*t+Q("1.55")*t*t)
    def G(t):
        return 5*t*t+4000*t**3/6+eta*(Q(".45")+Q("3.1")*t)
    def H(t):
        return 10*t+2000*t*t+Q("3.1")*eta
    check(G(R)<Q(".042")*x and H(R)<Q(".087"),"contraction")
    check(Q("3.1")*a*a < Q("2.1")**2 and Q("2.1")*a*a < (Q("1.68")-b)**2,
          "initial distance")
    rho = H(Q("2.1")*x)
    check(rho<Q(".226") and 2*rho/(1-rho)<Q(".585"),"Newton bound")
    check(Q(".585")*Q("1.68")<Q(".99") and a*a+(Q(".99")+b)**2<Q("2.1")**2,
          "Newton iteration stays inside")
    check(Q(".74")*a+Q(".9")*b+10*R**2/x < 1,"side offsets")
    check(E(R)<Q(".015")*x*x and Q(".55")+b*b/2+Q(".015")<Q(".57"),"upper estimate")
    check(smaller(2*reference()[-1]+Q(".57")*x*x,"4.846"),"length cutoff")
    check(Q(".57")+Q(".34")*Q(".047") < Q(".60") and 54*x*x<Q(".03")**2,
          "first geometry bound")
    for t,coeff,loss,cut in [(".03",".30",".0051","1.4"),(".006",".484",".001","1.09")]:
        t,coeff,loss,cut = map(Q,(t,coeff,loss,cut))
        check(Q(".5")-10*t/6-4000*t*t/24>=coeff and
              Q(".34")*(Q(".45")*t+Q("1.55")*t*t)<loss,"lower estimate")
        check(coeff*cut**2>Q(".57")+loss,"geometry bootstrap")
    check(Q("1.4")*x<Q(".006") and (1+Q(".001")/Q(".18"))*Q("1.09")**2<Q("1.20")
          and Q("1.09")**2+b*b<Q("1.13")**2, "final score and convexity radius")
    print("Uniform Taylor, contraction, wall and bootstrap inequalities passed.")



def main():
    S = norm_checks(*polynomials())
    majorants()
    scalar_bounds()
    lattice(S)
    drawing()
    print("Large-polygon Taylor, contraction inputs and arc fit passed.")


if __name__=="__main__":
    main()
