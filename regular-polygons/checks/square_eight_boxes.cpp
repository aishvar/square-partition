// Eight equal areas in a square. Global comparisons for both encircling
// graphs and for the eight-leaf tree. Run via square_eight_local.py.
#include "five_interval.hpp"
#include <iostream>
namespace sq8 {
using namespace exact5;
// All angles, cap derivatives and support directions in floating point
// propose constants. Every inequality uses the integer enclosures below.
using Quad=array<I,4>;
using Three=array<I,3>;
const I inv=reference(707106781186548LL),K=ratio(1811,1000),C=ratio(9,100);
const I M=ratio(2,5),base=ratio(1,5);
long long visited=0;

double cap(double t,double d) {
    double q=std::clamp(t*d,-.999999,.999999),z=q*q;
    if(z<1.e-6)return d*d*q*(1./3+z/10);
    return d*d*(std::asin(q)-q*std::sqrt(1-q*q))/(2*z);
}

template<class F>
I propose(double lo,double hi,const F& df) {
    if(df(lo)<=0)hi=lo;
    else if(df(hi)>=0)lo=hi;
    else for(int j=0;j<28;++j){
        double m=(lo+hi)/2;
        if(df(m)>0)lo=m;
        else hi=m;
    }
    return pt(proposal((lo+hi)/2));
}

template<size_t n,class F>
void visit(array<I,n> a,const F& test) {
    if(test(a)){++visited;return;}
    size_t j=0;
    for(size_t i=1;i<n;++i)if(a[i].span()>a[j].span())j=i;
    if(a[j].span()<2) {
        std::fprintf(stderr,"Unresolved at");
        for(I x:a)std::fprintf(stderr," %.16g",x.center());
        std::fprintf(stderr,"\n");std::exit(1);
    }
    array<I,n> b=a;
    b[j].lo=a[j].hi=a[j].mid();
    visit(a,test);
    visit(b,test);
}

// The virtual arm inequality, with two tests for the ends of the length interval.
bool arms(const Three& a) {
    auto [x,y,t]=a;
    I u=1-x,v=1-y;
    double U=u.center(),V=v.center(),T=t.center()/2;
    double A=.829999999/max(.001,real(u.hi)),B=.829999999/max(.001,real(v.hi));
    double lo=max({-.84999999,real(t.hi)/2-A,-real(t.lo)/2-B});
    double hi=min({.84999999,real(t.lo)/2+A,-real(t.hi)/2+B});
    if(lo>hi)return false;
    I q=propose(lo,hi,[&](double p){return .5-U*V+cap(T-p,U)-cap(T+p,V);});
    if(q.absmax()>ratio(85,100).lo || (sq(t/2-q)*sq(u)).hi>sq(ratio(83,100)).lo
       || (sq(t/2+q)*sq(v)).hi>sq(ratio(83,100)).lo)return false;
    I loss=C*sq(pt(t.span()))/4;
    for(int mask=0;mask<8;++mask) {
        I X=pt(x[mask&1]),Y=pt(y[(mask>>1)&1]),T0=pt(t[mask>>2]);
        I H=pt(primitive(1-X,T0/2-q)+primitive(1-Y,T0/2+q));
        H=H+q*(X+Y-X*Y-ratio(1,2))+(X+Y)*inv+C*sq(T0)-K-loss;
        if(H.lo<=0)return false;
        I D=H+2*pt(primitive(M/2,T0));
        I norm=sq(1+T0*(Y-X)*inv/2)+sq(T0*(X+Y-2)*inv/2);
        if(D.lo<=0 || sq(D).lo<=(sq(M)*norm).hi)return false;
    }
    return true;
}

void check_arms() {
    require(inv.lo>0,"positive root");
    require(2*Wide(inv.lo)*inv.lo<Wide(R)*R && 2*Wide(inv.hi)*inv.hi>Wide(R)*R,"inclusion");
    I x(base.lo,R),t(0,ratio(115,100).hi);
    visited=0;
    visit(Three{x,x,t},arms);
    std::printf("Corner arm bound, %lld terminal boxes.\n",visited);
}

struct Point {I x,y;};
// The frame is the ordered pair of side normals at a corner.
// A negative side code indicates an arm that contains a corner region.
struct Charge {
    int side,limit;
    bool ear;
    I x0,y0,m,w,lx,ly,xx,xy,yy;
    Point frame(I x,I y)const {
        switch(side) {
           case 0:return {x,y};
           case 1:return {y,-x};
           case 2:return {-x,-y};
           default:return {-y,x};
        }
    }
    I lambda(I x,I y)const {
        auto [X,Y]=frame(x-x0,y-y0);
        return m+w*(ear?inv*(X+Y):X);
    }
    I V(I x,I y)const {
        x=x-x0;y=y-y0;
        return lx*x+ly*y+xx*sq(x)+xy*x*y+yy*sq(y);
    }
    bool outside(I x,I y)const {
        auto [h,v]=frame(x,y);
        if(ear)return h.hi<-base.hi || v.hi<-base.hi;
        return (1-h).lo>ratio(limit,100).hi;
    }
    // s=1 at the first end of the sector, -1 at the second.
    I argument(I x,I y,I q,int s)const {return (lambda(x,y)-q)*(2*s);}
    double radius(I x,I y)const {
        return ear?.574999999:
          min(1.03999999/limit*100,.414999999/max(.001,real((1-frame(x,y).x).hi)));
    }
    bool allowed(I x,I y,I q,int s)const {
        I t=argument(x,y,q,s);
        if(ear)return t.absmax()<=ratio(115,100).lo;
        return t.absmax()*limit<=208*R && ceilpart(t.absmax(),(1-frame(x,y).x).hi)*100<=83*R;
    }
    double derivative(I x,I y,double q,int s)const {
        auto [a,b]=frame(x,y);
        double u=a.center(),v=b.center(),z=lambda(x,y).center()-q;
        if(ear)return s*(v-u)/2+.36*z;
        return s*(2-u)*v/2+cap(2*z,1-u);
    }
    I arm(I x,I y,I q,int s)const {
        auto [h,v]=frame(x,y);
        I t=argument(x,y,q,s);
        if(ear)return K-(h+v)*inv-t*(v-h)/2-C*sq(t);
        return pt(primitive(1-h,t))-t*(2-h)*v/2;
    }
    I second(I x,I y,I q,int s,int j)const {
        auto [h,v]=frame(x,y);
        auto [a,b]=frame(j==0?1:0,j==1?1:0);
        I t=argument(x,y,q,s);
        I z=(j==0?xx:yy)*(2*s);
        if(ear){
            I r=(a+b)*inv*w*(2*s);
            return z-r*(b-a)/2-C*sq(r);
        }
        if(a.hi==0)return z;
        I d=1-h,r=w*(-2*s);
        I num=-sq(t)*d-2*t*sq(d)*r;
        return z+pt(max(Z(0),num.hi))-r*v/2;
    }
};

struct Sector {
    Charge a,b;
    int link;
    I coeff,goal;
    long long excluded=0,accepted=0;
    bool check(const Quad& box) {
        auto [x,y,h,v]=box;
        if(a.outside(x,y)||b.outside(h,v)||(sq(x-h)+sq(y-v)).lo>sq(ratio(link,100)).hi){
            ++excluded;
            return true;
        }
        I A=a.lambda(x,y),B=b.lambda(h,v);
        double u=a.radius(x,y),w=b.radius(h,v);
        double lo=max({-1.19999999,real(A.hi)-u,real(B.hi)-w});
        double hi=min({1.19999999,real(A.lo)+u,real(B.lo)+w});
        if(lo>hi)return false;
        double d=std::hypot((h-x).center(),(v-y).center())/2;
        I q=propose(lo,hi,[&](double t) {
            return coeff.center()+(x.center()*v.center()-y.center()*h.center())/2
                    -2*cap(t,d)+a.derivative(x,y,t,1)+b.derivative(h,v,t,-1);
        });
        if(5*q.absmax()>6*R || !a.allowed(x,y,q,1) || !b.allowed(h,v,q,-1))return false;
        Support n((h-x).center(),(v-y).center());
        I d0=((h-x)*n.x+(v-y)*n.y)/2;
        if(100*ceilpart(q.absmax(),max(d0.hi,ratio(link,200).hi))>83*R)return false;
        Z loss=0;
        for(int j=0;j<4;++j) {
            I D=j<2?a.second(x,y,q,1,j):b.second(h,v,q,-1,j%2);
            loss+=(pt(max(Z(0),D.hi))*sq(pt(box[j].span()))/8).hi;
        }
        for(int mask=0;mask<16;++mask) {
            I X=pt(x[mask&1]),Y=pt(y[(mask>>1)&1]),H=pt(h[(mask>>2)&1]),V=pt(v[mask>>3]);
            I T=q*(coeff+(X*V-Y*H)/2)+a.V(X,Y)-b.V(H,V)-goal;
            I d=((H-X)*n.x+(V-Y)*n.y)/2;
            T=T+(a.arm(X,Y,q,1)+b.arm(H,V,q,-1))/2+2*pt(primitive(d,q));
            if(T.lo<=loss)return false;
        }
        ++accepted;
        return true;
    }
};

void cycles(int k) {
    int w,e;require(bool(std::cin>>w>>e) && w>0&&w<=10&&e>0&&e<=10,"slope");
    int n=k==24?5:6;
    constexpr int arms24[]={-3,-4,1,2,3},arms26[]={0,-4,1,2,2,3};
    constexpr int wall24[]={0,0,80,56,80},wall26[]={87,0,75,74,78,62};
    constexpr int links24[]={63,76,80,80,76},links26[]={62,65,34,78,60,69};
    constexpr int coeff24[]={0,1,-2,-2,1},coeff26[]={1,1,-2,2,-2,-2};
    Charge z[6];int threshold[6]={},sum=0;
    for(int i=0;i<n;++i){
        auto read=[](){
            int v;
            require(bool(std::cin>>v)&&v>=-150000&&v<=150000,"potential coefficient");
            return ratio(v,100000);
        };
        auto& a=z[i];int side=(k==24?arms24:arms26)[i];
        a.side=std::abs(side)%4;a.ear=side<0;
        a.limit=(k==24?wall24:wall26)[i];a.w=ratio(a.ear?e:w,10);
        a.x0=read();a.y0=read();a.m=read();
        a.lx=read();a.ly=read();a.xx=read();a.xy=read();a.yy=read();
        require(bool(std::cin>>threshold[i])&&threshold[i]>0&&threshold[i]<300000,"threshold");
        sum+=threshold[i];
    }
    require(sum>719600,"cycle threshold");
    for(int i=0;i<n;++i){
        Sector s{z[i],z[(i+1)%n],(k==24?links24:links26)[i],
                 ratio((k==24?coeff24:coeff26)[i],4),ratio(threshold[i],100000)};
        I p(-R,R);
        std::printf("Cycle %d, sector %d\n",k,i);
        std::fflush(stdout);
        visit(Quad{p,p,p,p},[&](const Quad& a){return s.check(a);});
        std::printf("%lld excluded, %lld accepted\n",s.excluded,s.accepted);
    }
}
// Right upper corner of the winning layout. The other three use reflections.
struct Tree {
    Z local;
    I X,Y,H,U,L,slope;
    long long excluded=0,global=0,near=0;
    void read() {
        require(bool(std::cin>>local)&&local>0&&local<=R/100,"local radius");
        for(I* a:{&X,&Y,&H,&U,&L,&slope})
            require(bool(std::cin>>a->lo>>a->hi)&&a->lo>=-2*R&&a->lo<=a->hi&&a->hi<=2*R,"input enclosure");
    }
    bool check(const Quad& box){
        auto [x,y,h,v]=box;
        if(x.hi<base.lo||y.hi<ratio(14,100).lo||
           (sq(x-h)+sq(y-v)).lo>sq(ratio(67,100)).hi){
            ++excluded;return true;
        }
        if(max({(x-X).absmax(),(y-Y).absmax(),(h-H).absmax(),v.absmax()})<=local){
            ++near;return true;
        }
        I d=1-x,e=1-y,u=U+(h-H)/2;
        double D=d.center(),E=e.center(),T=u.center();
        double p=.829999999/max(.001,real(d.hi)),r=.829999999/max(.001,real(e.hi));
        double lo=max({-.399999999,real(u.hi)-p,-r}),hi=min({1.049999999,real(u.lo)+p,r});
        if(lo>hi)return false;
        I q=propose(lo,hi,[&](double a){return .5-D*E+cap(T-a,D)-cap(a,E);});
        if(min(q.lo,u.lo)*5<-2*R || max(q.hi,u.hi)*20>21*R
            ||100*((u-q)*d).absmax()>83*R ||100*(q*e).absmax()>83*R)return false;
        Support n((x-h).center(),(y-v).center());
        I t=((x-h)*n.x+(y-v)*n.y)/2;
        if(100*ceilpart(u.absmax(),max(t.hi,ratio(67,200).hi))>83*R)return false;
        // Only the h variable needs an interpolation allowance.
        I g(max(Z(0),t.lo),max(Z(0),t.hi)),j=-n.x/2;
        I num=-sq(u)*g*sq(j)-u*sq(g)*j;
        I k=y/2+4*pt(max(Z(0),num.hi));
        Z loss=(pt(max(Z(0),k.hi))*sq(pt(h.span()))/8).hi;
        for(int mask=0;mask<16;++mask) {
            I a=pt(x[mask&1]),b=pt(y[(mask>>1)&1]),c=pt(h[(mask>>2)&1]),s=pt(v[mask>>3]);
            I w=U+(c-H)/2,z=((a-c)*n.x+(b-s)*n.y)/2;
            I f=-(w-q)*(2-a)*b/2+q*(2-b)*a/2-q/2-w*(a*s-b*c)/2+w/4+c/2;
            I delta=3*(c-H)*s/8-slope*s-L-(sq(a-X)+sq(b-Y)+sq(c-H)+sq(s))/1000;
            Z cost=(f+delta).lo+primitive(1-a,w-q)+primitive(1-b,q)+2*primitive(z,w);
            if(cost<=loss)return false;
        }
        ++global;return true;
    }
};
void run() {
    Tree t;
    t.read();
    I a(-R,R);
    visit(Quad{a,a,a,a},[&](const Quad& b){return t.check(b);});
    std::printf("Eight-leaf tree, %lld exclusions, %lld global and %lld local boxes.\n",
                t.excluded,t.global,t.near);
    check_arms();
    int k;
    for(int j:{24,26}){
        require(bool(std::cin>>k)&&k==j,"cycle case");
        cycles(k);
    }
    std::cin>>std::ws;require(std::cin.eof(),"trailing data");
}
} // namespace sq8
int main(){sq8::run();}

