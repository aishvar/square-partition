// Fixed-angle six-coordinate comparison for the finite range.
// The input is generated and validated by five_finite.py in the same run.
#include "five_interval.hpp"
#include <iostream>
using namespace exact5;
namespace {
using V = array<double,4>;
struct Data {
    int m,steps[4],win;
    Z upper,budget;
    array<I,7> geom[2];
    array<I,10> root;
    void read() {
        std::cin>>m;
        for(int &x:steps)std::cin>>x;
        std::cin>>win>>upper>>budget;
        for(auto &r:geom)for(auto &x:r)std::cin>>x.lo>>x.hi;
        for(auto &x:root)std::cin>>x.lo>>x.hi;
        require(bool(std::cin) && (win==0||win==1) && budget>=0 && budget<R,
                "finite input");
    }
};
struct Half {
    I r[4],s[4],G[4],H[4][4],u,v;
    I k1,k2;
    Z d[4][4],rmax=0,smax=0;
    double cap1,cap2;
    double R0,S0,D0,G0,H0;
    Half(const Box& b,const Data& data,int side):u(b[2*side]),v(b[2*side+1]) {
        auto [a,al,ae,c,t,C,T]=data.geom[side];
        I w=b[4],h=b[5];
        int sig=side?-1:1;
        k1=c*t;k2=C*T;
        double x=u.center(),y=v.center(),z=sig*w.center(),f=h.center();
        Support n(x-z,y-f);
        for(int i=0;i<4;++i) {
            I x=pt(u[i/2]),y=pt(v[i%2]);
            r[i]=1-C*x-T*y;s[i]=1-c*x-t*y;
            rmax=max(rmax,r[i].hi);smax=max(smax,s[i].hi);
            I dl=(1+s[i])*(c*y-t*x),dh=(1+r[i])*(C*y-T*x);
            G[i]=a-ae-(dh-dl)/2;
            for(int j=0;j<4;++j) {
                I z=pt(sig*w[j/2]),h0=pt(h[j%2]);
                H[i][j]=a-al-(dl-(2+h0+y)*z+x*h0)/2;
                d[i][j]=(((x-z)*n.x+(y-h0)*n.y)/2).lo;
            }
        }
        cap1=min(1.399,.8299/real(rmax));cap2=min(1.399,.8299/real(smax));
        R0=1-C.center()*x-T.center()*y;S0=1-c.center()*x-t.center()*y;
        D0=std::hypot(x-z,y-f)/2;
        double l=(1+S0)*(c.center()*y-t.center()*x);
        G0=a.center()-ae.center()-((1+R0)*(C.center()*y-T.center()*x)-l)/2;
        H0=a.center()-al.center()-(l-(2+f+y)*z+x*f)/2;
    }
    bool bound(I p,I q,Z* lower)const {
        if(!valid(p,rmax)||!valid(p-q,smax)||!valid(q,ratio(495,1000).hi))return false;
        I A=(p-q)*k1-p*k2;
        Z penalty=max((A*sq(pt(u.span()))/8).hi,(-A*sq(pt(v.span()))/8).hi);
        for(int j=0;j<4;++j)lower[j]=100*R;
        for(int i=0;i<4;++i) {
            Z val=primitive(r[i],p)+primitive(s[i],p-q)+(p*G[i]).lo-penalty;
            for(int j=0;j<4;++j) {
                Z x=val+2*primitive(d[i][j],q.absmax())+(q*H[i][j]).lo;
                lower[j]=min(lower[j],x);
            }
        }
        return true;
    }
};
// Price proposals. These floating-point derivatives play no role in validating
// the selected four constants.
struct Cap {
    double area,rate;
    Cap(double d,double p) {
        double z=p*d;
        if(std::abs(z)<.01){
            area=d*d*z*(1./3+z*z*.1);
            rate=d*d*d*(1./3+.3*z*z);
        } else {
            double v=std::sqrt(1-z*z);
            area=(std::asin(z)-z*v)/(2*p*p);
            rate=(z*z*z/v-std::asin(z)+z*v)/(p*p*p);
        }
    }
};
struct Trial {
    const Box& box;
    const Data& data;
    Half a,b;
    double D,c;
    Trial(const Box& x,const Data& y):box(x),data(y),a(x,y,0),b(x,y,1),
        D(1+x[5].center()),c(.8299/(1+real(x[5].hi))) {}
    void clip(V& v)const {
        double A=min(1.399,a.cap1+a.cap2),B=min(1.399,b.cap1+b.cap2);
        double &p=v[0],&q=v[1],&P=v[2],&Q=v[3];
        q=std::clamp(q,-A,A);Q=std::clamp(Q,-B,B);
        if(q>Q+c){q=min({A,B+c,max({c-B,-A,(q+Q+c)/2})});Q=q-c;}
        if(Q>q+c){Q=min({B,A+c,max({c-A,-B,(Q+q+c)/2})});q=Q-c;}
        p=max(max(-a.cap1,q-a.cap2),min({p,a.cap1,q+a.cap2}));
        P=max(max(-b.cap1,Q-b.cap2),min({P,b.cap1,Q+b.cap2}));
    }
    V step(const V& v)const {
        auto [p,q,P,Q]=v;
        Cap x(a.R0,p),y(a.S0,p-q),z(a.D0,q),X(b.R0,P),Y(b.S0,P-Q),Z(b.D0,Q),h(D,q-Q);
        double g=a.G0-x.area-y.area,t=a.H0+y.area-2*z.area-h.area;
        double G=b.G0-X.area-Y.area,T=b.H0+Y.area-2*Z.area+h.area;
        double r=x.rate+y.rate,R=X.rate+Y.rate;
        double s=y.rate*x.rate/r+2*z.rate+h.rate,S=Y.rate*X.rate/R+2*Z.rate+h.rate;
        double f=t+g*y.rate/r,F=T+G*Y.rate/R,det=s*S-h.rate*h.rate;
        double dq=(f*S+F*h.rate)/det,dQ=(F*s+f*h.rate)/det;
        return {p+(g+dq*y.rate)/r,q+dq,P+(G+dQ*Y.rate)/R,Q+dQ};
    }
    bool test(const V& trial)const {
        I p=pt(proposal(trial[0])),q=pt(proposal(trial[1])),
          P=pt(proposal(trial[2])),Q=pt(proposal(trial[3]));
        if(!valid(q-Q,box[5].hi+R))return false;
        Z l[4],r[4];
        if(!a.bound(p,q,l)||!b.bound(P,Q,r))return false;
        for(int i=0;i<2;++i) {
            Z s=primitive(1+pt(box[5][i]),q-Q);
            for(int j=i;j<4;j+=2)if(s+l[j]+r[j]<=data.upper)return false;
        }
        return true;
    }
    bool prove()const {
        V v;
        for(int i=0;i<4;++i)v[i]=data.root[6+i].center();
        clip(v);
        if(test(v))return true;
        for(int j=0;j<4;++j) {
            v=step(v);clip(v);
            if(test(v))return true;
        }
        double g=a.G0,h=a.H0,G=b.G0,H=b.H0;
        for(double s:{1.,.5,1.6,0.}) {
            v={s*(2*g+h),s*(g+2*h),s*(2*G+H),s*(G+2*H)};
            clip(v);
            if(test(v))return true;
        }
        return false;
    }
};
const I centers[6]={u0,v0,u0,v0,I(0),h0};
Z counts[3]={};
void cover(const Box& b,const Data& a) {
    int k=0;
    bool local=a.win;
    Z dist=0;
    for(int i=0;i<6;++i) {
        if(b[i].span()>b[k].span())k=i;
        I err=b[i]-centers[i];
        dist+=(i<4?1:2)*sq(err).lo;
        if((b[i]-a.root[i]).absmax()>R/1000)local=false;
    }
    if(dist>10*a.budget || (sq(b[4])+sq(b[5])).lo>ratio(9,100).hi
       || (sq(b[0])+sq(b[1])).lo>ratio(16,100).hi
       || (sq(b[2])+sq(b[3])).lo>ratio(16,100).hi) {++counts[0];return;}
    if(local){++counts[2];return;}
    if(Trial(b,a).prove()){++counts[1];return;}
    if(b[k].span()<R/10000000000LL) {
        std::fprintf(stderr,"Unresolved m=%d, sides",a.m);
        for(int i:a.steps)std::fprintf(stderr," %d",i);
        for(I u:b)std::fprintf(stderr," %.11f",u.center());
        std::fprintf(stderr,"\n");std::exit(1);
    }
    auto [l,r]=split(b,k);
    cover(l,a);cover(r,a);
}
void verify(const Data& a) {
    Box b;
    for(int i=0;i<6;++i) {
        Z n=(i<4?10:5)*a.budget;
        Z d=Z(std::sqrt(real(n))*R)+10;
        require(d>=0 && floorpart(d,d)>=n,"outer box");
        I r=i<4?ratio(4,10):ratio(3,10);
        b[i]={max(-r.hi,centers[i].lo-d),min(r.hi,centers[i].hi+d)};
        require(b[i].lo<=b[i].hi,"empty outer box");
    }
    cover(b,a);
}
} // namespace
int main(int argc,char**argv) {
    require(argc==2,"supply number of cases generated by five_finite.py");
    int n=std::atoi(argv[1]);
    require(n>0,"no cases");
    for(int i=0;i<n;++i) {
        Data a;
        a.read();
        verify(a);
    }
    std::cin>>std::ws;
    require(std::cin.eof(),"extra cases");
    std::printf("Verified %d tuples. Outside %lld, vertex bounds %lld, local %lld\n",
                n,(long long)counts[0],(long long)counts[1],(long long)counts[2]);
}
