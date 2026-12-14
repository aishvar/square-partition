// Five-variable comparison for the continuously varying angle of one gap.
// Centers suggest parameters. Only integer inequalities decide acceptance.
#include "five_interval.hpp"
#include <iostream>

namespace {
using namespace exact5;
using Cell = array<I,5>;

static double cap(double t,double d) {
    if(d<=0)return 0;
    double x=t*d,z=x*x;
    if(z<1.e-6)return d*d*x*(1./3+z/10);
    x=std::clamp(x,-.999999,.999999);
    return d*d*(std::asin(x)-x*std::sqrt(1-x*x))/(2*z);
}

struct Ref { I r,f,u,theta; };

struct Angle {
    I P,rho,ang;
    Z local;
    Ref ref[2];
    long long excluded=0,near=0,global=0;
    void read() {
        require(bool(std::cin>>local)&&local>0&&local<R/1000,"local radius");
        auto input=[](I& x) {
            require(bool(std::cin>>x.lo>>x.hi)&&x.lo>=-2*R&&x.lo<=x.hi&&x.hi<=2*R,
                    "reference interval");
        };
        for(I* x:{&P,&rho,&ang})input(*x);
        for(auto& a:ref)
            for(I* x:{&a.r,&a.f,&a.u,&a.theta})input(*x);
        std::cin>>std::ws;
        require(std::cin.eof(),"trailing parameters");
    }
    static I potential(I d,I u) {
        return u*(93*d+169*sq(d)-28*sq(u))/100;
    }
    static bool allowed(I p,Z d,int limit) {
        return p.absmax()*limit<=208*R && ceilpart(p.absmax(),std::max(Z(0),d))*100<=83*R;
    }
    bool test(const Cell& a) {
        auto [d,u,h,v,theta]=a;
        const I rad2=sq(ratio(1014,1000)),link=ratio(88,100);
        I x=rho-d,z=rho-h;
        if(d.lo>h.hi || (sq(x)+sq(u)).lo>rad2.hi || (sq(z)+sq(v)).lo>rad2.hi) {
            ++excluded;return true;
        }
        if(max({d.absmax(),h.absmax(),u.absmax(),v.absmax(),(theta-ang).absmax()})<=local) {
            ++near;return true;
        }

        auto [S,Cn]=trig(pt(theta.mid()));
        I shift=radius(pt((theta.span()+1)/2));
        I s=S+shift,c=-Cn+shift;
        I X=c*z-v*s,Y=s*z+v*c;
        if((sq(X-x)+sq(Y-u)).lo>sq(link).hi) {++excluded;return true;}

        // Find one common price at the midpoint of both the cell and the r range.
        double r=.9967,D=r-x.center(),H=r-z.center(),U=u.center(),V=v.center();
        double x0=X.center(),y0=Y.center();
        Support n(x0-x.center(),y0-U);
        double e=std::hypot(x0-x.center(),y0-U)/2;
        double G=pi.center()/7-theta.center()/2+
                 ((r+D)*U-(r+H)*V+x.center()*y0-U*x0)/2;
        I A=P-13*d/10,B=P-13*h/10;
        double left=A.center(),right=B.center();
        auto range=[](I value) {
            return min(1.04/.88,.415/real(R-value.lo))-1.e-11;
        };
        double l=range(x)-real(A.span())/2,k=range(z)-real(B.span())/2;
        double lo=max({-1.20+1.e-11,left-l,right-k});
        double hi=min({1.20-1.e-11,left+l,right+k});
        if(lo>hi)return false;
        auto derivative=[&](double q) {
            return G+cap(2*(left-q),D)+cap(2*(right-q),H)-2*cap(q,e);
        };
        if(derivative(lo)<=0)hi=lo;
        else if(derivative(hi)>=0)lo=hi;
        else for(int j=0;j<28;++j) {
            double m=(lo+hi)/2;
            if(derivative(m)>0)lo=m;
            else hi=m;
        }
        I p=pt(proposal((lo+hi)/2)),t=2*(A-p),w=2*(B-p);
        I projection=((X-x)*n.x+(Y-u)*n.y)/2;
        if(100*p.lo< -120*R || 100*p.hi>120*R || !allowed(t,R-x.lo,88)
           || !allowed(w,R-z.lo,88) || !allowed(p,max(projection.hi,(link/2).hi),88))
            return false;

        // Upper second derivatives. All widths refer to the five box axes.
        auto loss=[](I a,I b) {
            return (pt(max(Z(0),a.hi))*sq(pt(b.span()))/8).hi;
        };
        I turn=-(X*n.x+Y*n.y)*I(ratio(55,100).lo,R)-p*(x*Y-u*X)/2-ratio(12,100);
        Z common=loss(turn,theta)+loss(-168*u/100,u)+loss(168*v/100,v);
        auto arm=[](I q,I length) {
            I y(max(Z(0),length.lo),max(Z(0),length.hi));
            return pt(max(Z(0),(52*q*sq(y)/10-sq(q)*y).hi));
        };
        Z penalty[2],first[2][2],last[2][2];
        for(int i=0;i<2;++i) {
            I a=ref[i].r;
            penalty[i]=common+loss(arm(t,a-x)+338*u/100,d)+loss(arm(w,a-z)-338*v/100,h);
            for(int j=0;j<2;++j) {
                I b=pt(d[j]),f=pt(h[j]);
                first[i][j]=primitive(a-rho+b,2*(P-13*b/10-p));
                last[i][j]=primitive(a-rho+f,2*(P-13*f/10-p));
            }
        }
        for(int b=0;b<2;++b) {
            I angle=pt(theta[b]);
            auto [sn,cn]=trig(angle);
            I co=-cn,delta=angle-ang;
            I phase=pi/7-angle/2,margin=3*sq(delta)/50;
            for(int j=0;j<16;++j) {
                int i=j&1,m=(j>>2)&1;
                I l=pt(d[i]),y=pt(u[(j>>1)&1]),h0=pt(h[m]),v0=pt(v[j>>3]);
                I u0=rho-l,X0=co*(rho-h0)-v0*sn,Y0=sn*(rho-h0)+v0*co;
                I e0=((X0-u0)*n.x+(Y0-y)*n.y)/2;
                I base=phase+(u0*Y0-y*X0-u0*y+(rho-h0)*v0)/2;
                I adjust=potential(l,y)-potential(h0,v0)-margin-16*(sq(l)+sq(y)+sq(h0)+sq(v0))/1000;
                Z core=2*primitive(e0,p)+adjust.lo;
                for(int r0=0;r0<2;++r0) {
                    auto [wall,f,du,dt]=ref[r0];
                    I rest=p*(base+wall*(y-v0))-f-du*(y-v0)-dt*delta;
                    Z value=((first[r0][i]+last[r0][m])>>1)+core+rest.lo;
                    if(value<=penalty[r0])return false;
                }
            }
        }
        ++global;return true;
    }
    void cover(Cell a) {
        if(test(a))return;
        int k=0;
        for(int j=1;j<5;++j)if(a[j].span()>a[k].span())k=j;
        if(a[k].span()<2) {
            std::fprintf(stderr,"Unresolved at");
            for(I x:a)std::fprintf(stderr," %.16g",x.center());
            std::fprintf(stderr,"\n");
            std::exit(1);
        }
        Cell b=a;
        a[k].hi=b[k].lo=a[k].mid();
        cover(a);
        cover(b);
    }
};
} // namespace

int main() {
    Angle a;
    a.read();
    I d=hull(a.rho-1,a.rho+ratio(88,100)-a.ref[0].r),u=radius(ratio(1014,1000));
    a.cover({d,u,d,u,hull(ratio(30,100),ratio(230,100))});
    std::printf("Angle comparison: %lld excluded, %lld global, %lld local.\n",
                a.excluded,a.global,a.near);
}
