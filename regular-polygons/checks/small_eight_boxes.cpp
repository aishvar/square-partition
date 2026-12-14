// Two interior regions. All enclosures use the grid of five_interval.hpp.
#include "five_interval.hpp"
#include <iostream>
namespace {
using namespace exact5;
using Rect=array<I,7>;

I read_parameter(){
    int u;
    require(bool(std::cin>>u)&&-300000<=u&&u<=300000,"coefficient");
    return ratio(u,100000);
}
struct Potential {
    I d0,u0,beta,l,r,a,b,c,e,f,g;
    void read(){
        for(I* v:{&d0,&u0,&beta,&l,&r,&a,&b,&c,&e,&f,&g}) *v=read_parameter();
    }
    I operator()(I d,I u,I t)const{
        I x=d-d0,y=u-u0;
        return (l+a*x+b*y+e*t)*x+(r+c*y+f*t)*y+g*sq(t);
    }
};

double cap(double t,double d){
    double v=std::clamp(t*d,-.999999,.999999),z=v*v;
    if(z<1.e-6)return d*d*v*(1./3+z/10);
    return d*d*(std::asin(v)-v*std::sqrt(1-z))/(2*z);
}
double norm(I x,I y){return std::hypot(x.center(),y.center());}
I error(I z,I second){
    return pt(max(Z(0),second.hi))*sq(pt(z.span()))/8;
}
const I gamma0=ratio(9,10),half_loss=ratio(6,100);
struct Slot{
    I d,u,x,y,area,wall;
};
struct Sector{
    int m,i,A,B,C,k,lo,hi,sign;
    bool fork;
    I base,c,s,H,S;
    Potential L,T;
    Rect full;
    long long count=0,excluded=0;
    void read(){
        require(bool(std::cin>>m>>i>>A>>B>>C>>k>>lo>>hi),"sector");
        require((m==5||m==6)&&0<=i&&i<=5&&0<A&&A<100&&0<B&&B<100&&0<C&&C<100
                &&0<=k&&k<=200&&lo>=-200&&hi<=200&&lo<hi,"data bounds");
        fork=i%3==0;sign=i<3?1:-1;
        H=read_parameter();S=read_parameter();
        for(I* v:{&base,&c,&s})
            require(bool(std::cin>>v->lo>>v->hi)&&-2*R<=v->lo&&v->lo<=v->hi&&v->hi<=2*R,"sector geometry");
        L.read();T.read();
        for(auto& z:full){
            int l,h;
            require(bool(std::cin>>l>>h)&&l>=-125&&l<=h&&h<=125,"box");
            z=hull(ratio(l,100),ratio(h,100));
        }
    }
    I left(I d)const{return L.beta-k*(d-L.d0)/100;}
    I right(I d)const{return T.beta-k*(d-T.d0)/100;}
    bool test(const Rect& box){
        auto [d,u,h,v,a,b,r]=box;
        I x=(1-d)*c+u*s,y=-(1-d)*s+u*c,X=(1-h)*c-v*s,Y=(1-h)*s+v*c;
        I ex=(fork?a:X)-x,ey=(fork?b:Y)-y,fx=X-a,fy=Y-b;
        I chord=sq(ratio(C,100));
        if((sq(ex)+sq(ey)).lo>chord.hi || (fork&&(sq(fx)+sq(fy)).lo>chord.hi)){
            ++excluded;return true;
        }
        I l=left(d),w=right(h),U=r*sign;
        auto shift=[](I D,int limit){
            return min(1.04/(limit*.01),.415/max(1.e-8,real(D.hi)))-1.e-11;
        };
        double sr=shift(d,A),tr=shift(h,B);
        double lq=max({lo*.01+1.e-11,real(l.hi)-sr,real(w.hi)-tr});
        double hq=min({hi*.01-1.e-11,real(l.lo)+sr,real(w.lo)+tr});
        if(lq>hq)return false;
        double area=base.center()+((1+d.center())*u.center()-(1+h.center())*v.center())/2;
        if(fork)area+=((x-X).center()*b.center()+(Y-y).center()*a.center())/2;
        else area+=(x.center()*Y.center()-y.center()*X.center())/2;
        double e=norm(ex,ey)/2,f=fork?norm(fx,fy)/2:0;
        auto df=[&](double q){
            return area+cap(2*(l.center()-q),d.center())+cap(2*(w.center()-q),h.center())
                -2*(cap(q+(fork?1:-1)*U.center(),e)+cap(q-U.center(),f));
        };
        if(df(lq)<=0)hq=lq;
        else if(df(hq)>=0)lq=hq;
        else for(int j=0;j<22;++j){
            double q=(lq+hq)/2;
            if(df(q)>0)lq=q;else hq=q;
        }
        I q=pt(proposal((lq+hq)/2));
        auto ok=[](I t,Z D,int limit){
            return t.absmax()*limit<=208*R&&100*ceilpart(t.absmax(),max(Z(0),D))<=83*R;
        };
        I tl=2*(l-q),trt=2*(w-q);
        if(100*q.lo<lo*R||100*q.hi>hi*R||!ok(tl,d.hi,A)||!ok(trt,h.hi,B))return false;
        Support n(ex.center(),ey.center()),p(fx.center(),fy.center());
        if(!ok(q+(fork?U:-U),max(ratio(C,200).hi,((ex*n.x+ey*n.y)/2).hi),C)
           ||(fork&&!ok(q-U,max(ratio(C,200).hi,((fx*p.x+fy*p.y)/2).hi),C)))return false;
        auto zcost=[&](I t,I D){
            return pt(max(Z(0),(-sq(t)*D+4*k*t*sq(D)/100).hi));
        };
        I loss=error(d,2*L.a+zcost(tl,d))+error(u,2*L.c)
              +error(h,-2*T.a+zcost(trt,h))+error(v,-2*T.c);
        I sec=2*(L.g-T.g);
        if(fork){
            sec=sec+2*(2*a-half_loss);
            loss=loss+error(b,2*gamma0);
        }
        loss=loss+error(r,sec);
        Slot lefts[4],rights[4];
        for(int j=0;j<4;++j){
            I D=pt(d[j&1]),V=pt(u[j>>1]),E=pt(h[j&1]),G=pt(v[j>>1]);
            lefts[j]={D,V,(1-D)*c+V*s,-(1-D)*s+V*c,q*(1+D)*V/2,pt(primitive(D,2*(left(D)-q)))/2};
            rights[j]={E,G,(1-E)*c-G*s,(1-E)*s+G*c,-q*(1+E)*G/2,pt(primitive(E,2*(right(E)-q)))/2};
        }
        for(int ir=0;ir<2;++ir){
            I rr=pt(r[ir]),tt=rr*sign;
            I start=q*base-H-S*rr-loss;
            I first[4],last[4];
            for(int j=0;j<4;++j){
                const Slot& z=lefts[j];const Slot& w=rights[j];
                first[j]=z.area+z.wall+L(z.d,z.u,rr);
                last[j]=w.area+w.wall-T(w.d,w.u,rr);
            }
            if(fork){
                for(int t=0;t<4;++t){
                    I X0=pt(a[t&1]),Y0=pt(b[t>>1]);
                    I v0=start+X0+gamma0*sq(Y0)-(gamma0+X0)*tt*Y0+(2*X0-half_loss)*sq(tt);
                    Z leftmin=100*R,rightmin=100*R;
                    for(int j=0;j<4;++j){
                        const Slot& z=lefts[j];const Slot& w=rights[j];
                        I d1=((X0-z.x)*n.x+(Y0-z.y)*n.y)/2,d2=((w.x-X0)*p.x+(w.y-Y0)*p.y)/2;
                        leftmin=min(leftmin,(first[j]+(q+tt)*(z.x*Y0-z.y*X0)/2).lo+2*primitive(d1,q+tt));
                        rightmin=min(rightmin,(last[j]+(q-tt)*(X0*w.y-Y0*w.x)/2).lo+2*primitive(d2,q-tt));
                    }
                    if(v0.lo+leftmin+rightmin<=0)return false;
                }
            }else{
                for(int j=0;j<4;++j)for(int t=0;t<4;++t){
                    const Slot& z=lefts[j];const Slot& w=rights[t];
                    I e0=((w.x-z.x)*n.x+(w.y-z.y)*n.y)/2;
                    I v0=start+first[j]+last[t]+(q-tt)*(z.x*w.y-z.y*w.x)/2;
                    if(v0.lo+2*primitive(e0,q-tt)<=0)return false;
                }
            }
        }
        ++count;return true;
    }
    void cover(Rect box){
        if(test(box))return;
        int j=0;
        for(int t=1;t<7;++t)if(box[t].span()>box[j].span())j=t;
        if(box[j].span()<2){
            std::fprintf(stderr,"Unresolved %d %d",m,i);
            for(I x:box)std::fprintf(stderr," %.15g",x.center());
            std::fprintf(stderr,"\n");std::exit(1);
        }
        Rect other=box;
        box[j].hi=other[j].lo=box[j].mid();
        cover(box);cover(other);
    }
};
}
int main(){
    bool seen[2][6]={};
    int total=0;
    std::cin>>std::ws;
    while(!std::cin.eof()){
        Sector v;v.read();
        require(5<=v.m&&v.m<=6&&0<=v.i&&v.i<6&&!seen[v.m-5][v.i],"sector list");
        seen[v.m-5][v.i]=true;
        ++total;
        v.cover(v.full);
        std::printf("%d sides, sector %d: %lld excluded, %lld positive.\n",v.m,v.i,v.excluded,v.count);
        std::fflush(stdout);std::cin>>std::ws;
    }
    require(total==12,"incomplete sector list");
}

