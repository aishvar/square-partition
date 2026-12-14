// Common fixed-grid enclosures for the five-arm comparisons.
// C++20, with signed __int128. All stored endpoints are multiples of 2^-50.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <utility>

namespace exact5 {
using std::array;
using std::max;
using std::min;
using std::int64_t;
using Wide = __int128;
using Z = int64_t;
constexpr int SHIFT=50;
constexpr Z R=Z(1)<<SHIFT;
inline void require(bool ok,const char* reason) {
    if (!ok) {
        std::fprintf(stderr,"Check failed. %s\n",reason);
        std::exit(1);
    }
}
inline Z down(Wide z) { return Z(z>>SHIFT); }
inline Z up(Wide z) { return -down(-z); }
inline Z ceildiv(Z x,Z d) { return x/d+(x%d>0); }
inline Z floorpart(Z a,Z b) {return down(Wide(a)*b);}
inline Z ceilpart(Z a,Z b) {return up(Wide(a)*b);}
inline double real(Z a) { return double(a)/R; }
// Only used to propose parameters. All required properties are rechecked.
inline Z proposal(double a) {
    if (!(a>=-2 && a<=2)) return 0;
    return Z(a*R);
}

struct I {
    Z lo,hi;
    I() = default;
    I(int a):lo(a*R),hi(a*R) {}
    I(Z a,Z b):lo(a),hi(b) {}
    Z span()const {return hi-lo;}
    Z mid()const {return (hi+lo)>>1;}
    Z absmax()const {return max(-lo,hi);}
    Z absmin()const {return max({Z(0),lo,-hi});}
    Z operator[](int i)const {return i?hi:lo;}
    double center()const {return real(mid());}
    I operator-()const {return {-hi,-lo};}
    I operator+(I b)const {return {lo+b.lo,hi+b.hi};}
    I operator-(I b)const {return {lo-b.hi,hi-b.lo};}
    I operator*(I b)const {
        Wide A=Wide(lo)*b.lo,B=Wide(lo)*b.hi,C=Wide(hi)*b.lo,D=Wide(hi)*b.hi;
        return {down(min(min(A,B),min(C,D))),up(max(max(A,B),max(C,D)))};
    }
    I operator*(int a)const {
        return a>=0?I(a*lo,a*hi):I(a*hi,a*lo);
    }
    I operator/(int d)const {
        require(d>0,"integer denominator");
        return {-ceildiv(-lo,d),ceildiv(hi,d)};
    }
};
inline I operator+(int a,I x){return x+a;}
inline I operator-(int a,I x){return I(a)-x;}
inline I operator*(int a,I x){return x*a;}
inline I pt(Z z){return {z,z};}
inline I hull(I a,I b){return {min(a.lo,b.lo),max(a.hi,b.hi)};}
inline I ratio(Z n,Z d) {
    require(d>0,"rational denominator");
    if(n<0)return -ratio(-n,d);
    return {Z(Wide(n)*R/d),Z((Wide(n)*R+d-1)/d)};
}
inline I sq(I x) {
    Z lo=x.absmin(),hi=x.absmax();
    return {floorpart(lo,lo),ceilpart(hi,hi)};
}
inline I radius(I x) {return {-x.absmax(),x.absmax()};}
inline I reference(Z a) {return hull(ratio(a-10,1000000000000000LL),ratio(a+10,1000000000000000LL));}
// Proved by four_common.py and five_disk.py. Units of 10^-15.
const I pi=reference(3141592653589793LL), u0=reference(220687837857690LL),
 v0=reference(11156919668965LL), h0=reference(-109267536452046LL),
 l0=reference(1216562750427572LL), e0=reference(1452915946366025LL),
 p0=reference(462365912537306LL), q0=reference(191543842253814LL),
 alpha=reference(695411085296258LL), g0=reference(2416923321763699LL);

struct Normal {I c,s;};
inline Normal trig(I a){
    // sin(a), -cos(a). The degree 23/22 Taylor remainders on
    // |a/8| <= .8 are each smaller than one grid unit.
    require(a.absmax()<=ratio(64,10).hi,"normal angle domain");
    I x=a/8,z=sq(x),s=1,c=1;
    for(int j=11;j>=1;--j){
        s=1-z*s/((2*j)*(2*j+1));
        c=1-z*c/((2*j-1)*(2*j));
    }
    s=x*s+I(-1,1); c=c+I(-1,1);
    for(int j=0;j<3;++j) {
        I a=2*s*c;
        c=sq(c)-sq(s); s=a;
    }
    return {s,-c};
}
inline const array<Z,49> coefficients=[](){
    array<Z,49> a{};
    a[0]=ceildiv(R,6);
    for(int i=1;i<=48;++i)
        a[i]=ceildiv(a[i-1]*(2*i-1)*(2*i+1),(2*i+2)*(2*i+3));
    return a;
}();
// Lower enclosure of F_t(d), extended by d at negative arguments.
// The omitted loss is bounded by a geometric tail.
inline Z primitive(Z d,Z t){
    if(d<=0)return d;
    Z y=ceilpart(d,std::abs(t)),z=ceilpart(y,y);
    require(z*10<=R*7,"primitive argument");
    int n=z*12<R?6:z*4<R?12:z*2<R?24:48;
    Z loss=ceildiv(10*coefficients[n],3);
    for(int i=n-1;i>=0;--i)loss=coefficients[i]+ceilpart(loss,z);
    return floorpart(d,R-ceilpart(loss,z));
}
inline Z primitive(I d,I t){return primitive(d.lo,t.absmax());}
inline bool valid(I t,Z d) {
    return 100*t.absmax()<=140*R && 100*ceilpart(t.absmax(),d)<=83*R;
}
struct Support {
    I x,y;
    Support(double u,double v) {
        double d=std::hypot(u,v);
        x=pt(d?proposal(u/d*(1-1.e-12)):0);
        y=pt(d?proposal(v/d*(1-1.e-12)):0);
        require(sq(x).hi+sq(y).hi<=R,"supporting vector");
    }
};
using Box=array<I,6>;
inline std::pair<Box,Box> split(Box a,int j) {
    Box b=a;
    require(a[j].span()>=2,"exhausted grid");
    b[j].lo=a[j].hi=a[j].mid();
    return {a,b};
}
struct Wall {
    I pure,angle;
    I d[4],D[4];
    void set(I a,I u,I v) {
        angle=a;
        auto [c,s]=trig(a);
        pure=c*s;
        for(int i=0;i<4;++i) {
            I x=pt(u[i/2]),y=pt(v[i%2]);
            d[i]=1-c*x-s*y;
            D[i]=(1+d[i])*(c*y-s*x);
        }
    }
};
} // namespace exact5
