// Four-variable comparisons for the eight-region wheel.
// Generated input is enclosed by eight_local.py.
#include "five_interval.hpp"
#include <iostream>

namespace {
using namespace exact5;
using Quad = array<I,4>;

struct Polynomial {
    I a,b,c,e,f,g,h;
    I operator()(I x,I y)const {
        return (a+e*x+f*y)*sq(x)+b*x*y+(c+g*x+h*y)*sq(y);
    }
    I penalty(I x,I y,int sign)const {
        auto loss=[](I k,I z) {return pt(max(Z(0),k.hi))*sq(pt(z.span()))/4;};
        return loss(sign*(a+3*e*x+f*y),x)+loss(sign*(c+g*x+3*h*y),y);
    }
    void read() {
        for(I* x:{&a,&b,&c,&e,&f,&g,&h}) {
            int n;
            require(bool(std::cin>>n)&&n>=-3000&&n<=3000,"polynomial");
            *x=ratio(n,1000);
        }
    }
};

// Floating point numbers are used only for suggesting a price and a direction.
double cap(double t,double d) {
    double q=t*d,z=q*q;
    if(z<1.e-6)return d*d*q*(1./3+z/10);
    q=std::clamp(q,-.999999,.999999);
    return d*d*(std::asin(q)-q*std::sqrt(1-q*q))/(2*z);
}

struct Sector {
    int limit,arm,slope,lower,upper;
    Z local;
    I base,c,s,A,B,F,rad,D0,dist,side,sine,cosine;
    Quad ref,grad;
    Polynomial U,V;
    long long excluded=0,near=0,global=0;
    void read() {
        require(bool(std::cin>>limit>>arm>>local>>slope>>lower>>upper),"parameters");
        require(arm>0 && arm<=100 && limit>0 && limit<=100 && local>0 && local<R/100,"parameter range");
        require(slope>=0 && slope<=250 && -200<=lower && lower<upper && upper<=200,
                "slope and price interval");
        auto input=[](I& x) {
            require(bool(std::cin>>x.lo>>x.hi)&&x.lo>=-3*R&&x.lo<=x.hi&&x.hi<=3*R,"interval");
        };
        for(I* x:{&base,&c,&s,&A,&B,&rad,&D0,&dist,&side,&sine,&cosine}) input(*x);
        for(I& x:ref) input(x);
        input(F);
        for(I& x:grad) input(x);
        U.read(); V.read();
    }

    bool certify(const Quad& b) {
        auto [d,u,h,v]=b;
        I X=(1-h)*c-v*s,Y=(1-h)*s+v*c;
        I x=X-(1-d),y=Y-u;
        auto too_far=[&](I D,I U) {
            I offset=pt(max(Z(0),U.absmin()-side.hi));
            return (sq(D)+sq(offset)).lo>sq(ratio(arm,100)).hi
                || ((1-D)*cosine+pt(U.absmin())*sine).lo>R;
        };
        if(too_far(d,u)||too_far(h,v)||(sq(x)+sq(y)).lo>sq(ratio(limit,100)).hi
           || (sq(1-d)+sq(u)).lo>sq(rad).hi || (sq(1-h)+sq(v)).lo>sq(rad).hi
           || (sq(d-D0)+sq(h-D0)+sq(u)+sq(v)).lo>sq(dist).hi) {
            ++excluded;
            return true;
        }
        Quad delta;
        Z radius=0;
        for(int k=0;k<4;++k) {
            delta[k]=b[k]-ref[k];
            radius=max(radius,delta[k].absmax());
        }
        if(radius<=local) {
            ++near;
            return true;
        }
        Support n(x.center(),y.center());
        // Use midpoint estimates to propose a constant sector price.
        double D=d.center(),H=h.center(),W=u.center(),T=v.center();
        double ee=std::hypot(x.center(),y.center())/2;
        double area=base.center()+((1+D)*W-(1+H)*T+(1-D)*Y.center()-W*X.center())/2;
        I A0=A-slope*delta[0]/100,B0=B-slope*delta[2]/100;
        double a=A0.center(),b0=B0.center();
        auto derivative=[&](double p) {
            return area+cap(2*(a-p),D)+cap(2*(b0-p),H)-2*cap(p,ee);
        };
        auto shift=[&](I r) {
            return std::min(1.04/(arm*.01),.415/real(r.hi))-1.e-11;
        };
        double r=shift(d)-real(A0.span())/2,t=shift(h)-real(B0.span())/2;
        double lo=max({lower*.01+1.e-11,a-r,b0-t}),hi=min({upper*.01-1.e-11,a+r,b0+t});
        if(lo>hi)return false;
        if(derivative(lo)<=0)hi=lo;
        else if(derivative(hi)>=0)lo=hi;
        else for(int j=0;j<26;++j) {
            double m=(lo+hi)/2;
            if(derivative(m)>0)lo=m;
            else hi=m;
        }
        I p=pt(proposal((lo+hi)/2)),left=2*(A0-p),right=2*(B0-p);
        auto valid_curve=[&](I t,Z length,int cap) {
            return t.absmax()*cap<=208*R && ceilpart(t.absmax(),length)*100<=83*R;
        };
        if(100*p.lo< lower*R || 100*p.hi>upper*R || !valid_curve(left,d.hi,arm)
           || !valid_curve(right,h.hi,arm) || !valid_curve(p,ratio(limit,200).hi,limit))
            return false;
        Z penalty=(U.penalty(delta[0],delta[1],1)+V.penalty(delta[2],delta[3],-1)).hi;
        // Each half-weight wall term has second derivative at most
        // max(0,-t^2*d-2*t*t'*d^2) on |td|<=.83, with t'=-2*slope/100.
        auto cost=[&](I z,I t) {
            I C=-sq(t)*z+4*slope*t*sq(z)/100;
            return (pt(max(Z(0),C.hi))*sq(pt(z.span()))/8).hi;
        };
        penalty+=cost(d,left)+cost(h,right);
        Z first[2],last[2];
        for(int k=0;k<2;++k) {
            first[k]=primitive(pt(d[k]),2*(A-p-slope*(pt(d[k])-ref[0])/100));
            last[k]=primitive(pt(h[k]),2*(B-p-slope*(pt(h[k])-ref[2])/100));
        }
        for(int k=0;k<16;++k) {
            I l=pt(d[k&1]),r0=pt(u[(k>>1)&1]),m=pt(h[(k>>2)&1]),t0=pt(v[k>>3]);
            I x0=(1-m)*c-t0*s,y0=(1-m)*s+t0*c;
            I e=((x0-(1-l))*n.x+(y0-r0)*n.y)/2;
            if(!valid_curve(p,max(Z(0),e.hi),limit))return false;
            I G=base+((1+l)*r0-(1+m)*t0+(1-l)*y0-r0*x0)/2;
            I dl=l-ref[0],dr=r0-ref[1],dm=m-ref[2],dt=t0-ref[3];
            I rest=p*G-F-grad[0]*dl-grad[1]*dr-grad[2]*dm-grad[3]*dt
                +U(dl,dr)-V(dm,dt);
            Z value=((first[k&1]+last[(k>>2)&1])>>1)+2*primitive(e,p)+rest.lo;
            if(value<=penalty)return false;
        }
        ++global;
        return true;
    }

    void cover(Quad box) {
        if(certify(box))return;
        int i=0;
        for(int j=1;j<4;++j)if(box[j].span()>box[i].span())i=j;
        if(box[i].span()<2) {
            std::fprintf(stderr,"Unresolved at");
            for(I x:box)std::fprintf(stderr," %.16g",x.center());
            std::fprintf(stderr,"\n");
            std::exit(1);
        }
        Quad other=box;
        box[i].hi=other[i].lo=box[i].mid();
        cover(box);
        cover(other);
    }
};
} // namespace

int main() {
    for(int i=0;i<7;++i) {
        Sector a;
        a.read();
        I d(max(Z(0),a.D0.lo-a.dist.hi),min(ratio(a.arm,100).hi,a.D0.hi+a.dist.hi));
        I u=radius(pt(min(a.rad.hi,a.dist.hi)));
        a.cover({d,u,d,u});
        std::printf("Sector %d: %lld excluded, %lld global, %lld local.\n",
                    i,a.excluded,a.global,a.near);
        std::fflush(stdout);
    }
    std::cin>>std::ws;
    require(std::cin.eof(),"extra parameters");
}
