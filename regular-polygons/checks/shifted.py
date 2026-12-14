"""Shifted Wulff certificates and short-arc lower bounds for fixed contact patterns."""
from fractions import Fraction as Q

from four_common import R, val, check, larger
from graphs import N, root_area
from six_reduction import supports, wall


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def rot(x):
    return -x[1],x[0]


def scale(c,x):
    return c*x[0],c*x[1]


def plus(x,y):
    return x[0]+y[0],x[1]+y[1]


def minus(x,y):
    return x[0]-y[0],x[1]-y[1]


def credit(m,pieces,total,rate,top,limit=1,bottom=0):
    """Body and saving terms, in inradius-one length units.
    total = (sum of root areas, largest upper, smallest lower) in millionths.
    pieces is the number of unit areas. The cost of unit length is limit.
    bottom and top bound the discarded mass, in thousandths.
    """
    from four_common import PI, tan
    a = (m*tan(PI/m)/pieces).sqrt()
    s,b,l = total
    def bound(v):
        z = val(v)/1000
        d = b*(1-(1-z).sqrt())-l*((1+z).sqrt()-1)
        return a*(2*(s-d)/N+limit*rate*z.sqrt())
    check(0<=bottom<=top<=1000,"mass range")
    return min(bound(bottom),bound(top),key=lambda v:v.lo)


def evaluate(m,w,polys,scale_cost,rate,top,threshold,bottom=0):
    roots = [root_area(q) for q in polys]
    total = sum(roots),max(roots)+1,min(roots)
    gain = credit(m,len(polys),total,rate,top,scale_cost,bottom)
    return gain-wall(m,w,supports(m,polys))-scale_cost*threshold


def check_edge(left,right,v,limit):
    # In integer coordinates test |x-y-Jv| <= limit. Enlarge the shift
    # components to integer endpoints separately, including for negative values.
    u,w = rot(v)
    def ends(z):
        t = val(z)
        return t.lo//R,-(-t.hi//R)
    a,b = ends(u)
    c,d = ends(w)
    for x,y in left:
        for h,k in right:
            check(max(x-h-a,h-x+b)**2+max(y-k-c,k-y+d)**2<=limit**2,
                  "shifted vertex inequality")


def endpoint_test(m,w,normal,arms,links,goal,constant,record,rate,top,threshold,n):
    """Verify that constant + sum goal[j].X[j] is strictly negative.

    First k edges start at a side with outward normal normal[i], ending
    at vertex arms[i]. Each link records tail, head, left and right label.
    The vector at a wall start is an integer multiple of the side normal.
    Link vectors are integer pairs. The cost cap and vectors use millionths.
    """
    k = len(w)
    lim,c,z,polys = record
    check(type(lim) is int and lim>0 and len(c)==len(normal)==len(arms)==k,"shifted arms")
    check(len(polys)==n and len(z)==len(links) and all(type(x) is int for x in c) and
          all(len(v)==2 and all(type(j) is int for j in v) for v in z),"shifted links")
    coef = [(val(0),val(0)) for _ in goal]
    for i,j in enumerate(arms):
        v = scale(c[i],normal[i])
        check_edge(polys[(i-1)%k],polys[i],v,lim)
        coef[j] = plus(coef[j],v)
    for (a,b,i,j),v in zip(links,z):
        check_edge(polys[i],polys[j],v,lim)
        coef[a] = minus(coef[a],v)
        coef[b] = plus(coef[b],v)
    # Every point has both coordinates of magnitude at most two.
    residual = sum(val(x).norm() for a,b in zip(coef,goal) for x in minus(a,scale(N,b)))
    result = evaluate(m,w,polys,Q(lim,N),rate,top,threshold)
    result -= val(constant)+Q(sum(c),N)+2*residual/N
    check(larger(result,0),"endpoint bound")
    return result


def primitive(t,d):
    """A lower bound on F_t(d), including the linear extension for d < 0."""
    h = val(d).lo
    if h<=0:
        return h
    z = val((val(t).norm()*Q(h,R))**2).hi
    check(z*10<=7*R,"primitive range")
    def up(n,k):
        return (n+k-1)//k
    c = [up(R,6)]
    for j in range(1,25):
        c.append(up(c[-1]*(2*j-1)*(2*j+1),(2*j+2)*(2*j+3)))
    u = up(10*c[-1],3)
    for b in reversed(c[:-1]):
        u = b+up(z*u,R)
    return h*(R-up(z*u,R))//R

