// Outward-rounded comparison of a full set of junction factors.
// The caller supplies the winning identifier and the count for each diagram.
#pragma once
// All coordinates here are displacements from the enclosed reference point.
#include "five_interval.hpp"
#include <iostream>
#include <bit>
using namespace exact5;
namespace {
constexpr int H=8,K=7,J=3;
using V=array<I,H>;
using Mat=array<V,H>;
using Short=array<Z,1<<H>;

// Use extra terms near the stationary configuration. This is the same
// positive-coefficient loss and geometric tail as in five_interval.hpp.
Z lower_F(I d,I t){
    if(d.lo<=0)return d.lo;
    Z y=ceilpart(d.lo,t.absmax()),z=ceilpart(y,y);
    require(z*10<=R*7,"primitive argument");
    int n=z*12<R?12:z*4<R?20:z*2<R?32:48;
    Z loss=ceildiv(10*coefficients[n],3);
    for(int j=n-1;j>=0;--j)loss=coefficients[j]+ceilpart(loss,z);
    return floorpart(d.lo,R-ceilpart(loss,z));
}
I read(){
    Z x,y;
    require(bool(std::cin>>x>>y)&&x<=y&&x>=-8*R&&y<=8*R,"bounds");
    return I(x,y);
}
struct Edge{
    int v,m,a,b,mask;
    I w,inv,cap,t0,F0,Ft,dx,dy;
    // X,Y give the two components of the affine distance vector.
    // T gives the price slope. G and S give the gradient and Hessian of
    // the area coefficient. Fx,Ft are derivatives of m F at the reference.
    V X{},Y{},T{},G{},Fx{};
    Mat S{};
    V d1{};
    I d0;
    I dmax;
    double lo,hi,loss,linear;
    void input(int n,int r){
        require(bool(std::cin>>v>>m>>a>>b>>mask)&&m>=1&&m<=2&&a>=0&&b>=0&&a<=r&&b<=r&&a!=b&&mask>0&&mask<(1<<n),"path");
        w=read();inv=read();cap=read();t0=read();F0=read();Ft=read();dx=read();dy=read();
        require(w.lo>0&&w.hi<=R&&inv.lo>0&&inv.hi<=3*R
                &&cap.lo>=R/4&&cap.hi<=2*R,"edge data");
        require(std::popcount(unsigned(mask))<=4&&m<=2
                &&t0.absmax()<=2*R&&F0.absmax()<=2*R&&Ft.absmax()<=R
                &&dx.absmax()<=R&&dy.absmax()<=R,"path constants");

        for(auto p:{&X,&Y,&T,&G})for(int j=0;j<n;++j)(*p)[j]=read();
        for(int j=0;j<n;++j)for(int k=0;k<n;++k)S[j][k]=read();
        for(int j=0;j<n;++j)Fx[j]=read();
        for(int j=0;j<n;++j){
            require(X[j].absmax()<=2*R&&Y[j].absmax()<=2*R&&T[j].absmax()<=2*R
                    &&G[j].absmax()<=2*R&&Fx[j].absmax()<=2*R,"path derivatives");
            for(int k=0;k<n;++k)require(S[j][k].absmax()<=R,"area Hessian");
        }
        for(int j=0;j<n;++j) if(!(mask>>j&1)){
            require(!X[j].absmax()&&!Y[j].absmax()&&!T[j].absmax()&&!G[j].absmax()&&!Fx[j].absmax(),"mask");
            for(int k=0;k<n;++k)require(!S[j][k].absmax()&&!S[k][j].absmax(),"mask row");
        }
    }
    static I point(I c,const V& u,const V& z,int n){
        for(int j=0;j<n;++j)if(u[j].absmax())c=c+u[j]*z[j];
        return c;
    }
    bool exclude(const V& z,int n){
        I x=point(dx,X,z,n);
        if(m==1){d0=dx;d1=X;dmax=x;return x.lo>cap.hi||x.hi<0;}
        I y=point(dy,Y,z,n);
        if(4*(sq(x)+sq(y)).lo>sq(cap).hi)return true;
        // The helper checks the proposed vector's squared norm.
        Support l(x.center(),y.center());
        d0=l.x*dx+l.y*dy;
        for(int j=0;j<n;++j)d1[j]=l.x*X[j]+l.y*Y[j];
        dmax=point(d0,d1,z,n);
        require(dmax.absmax()<=3*R,"projected range");
        return false;
    }
    // Only a suggestion for the price search. All price bounds and all
    // accepted comparisons are checked again using integer arithmetic.
    bool prepare(const V& z,const V& c,int n){
        I L=point(t0,T,z,n);double top=min((m==1?2.07:1.655)/cap.center(),.826/max(.0001,real(dmax.hi)));
        double w0=w.center();
        lo=(-top-real(L.lo))*w0;hi=(top-real(L.hi))*w0;
        if(lo>hi)return false;
        double d=max(0.,point(d0,d1,c,n).center());
        double t=t0.center(),r=std::clamp(t*d,-.999,.999);
        double grad=(abs(r)<1e-4?-r*(1./3+r*r*.1):-(std::asin(r)-r*std::sqrt(1-r*r))/(2*r*r))*d*d;
        double C=0;
        for(int j=0;j<n;++j){
            double p=G[j].center();
            for(int k=0;k<n;++k)if(S[j][k].absmax())p+=.5*S[j][k].center()*c[k].center();
            C+=p*c[j].center();
        }
        double dt=point(0,T,c,n).center();
        double k0=m*d*d*d/(3*std::pow(1.-.68*r*r,1.5));
        loss=k0/w0;linear=m*grad-Ft.center()+C-k0*dt;
        return true;
    }
    bool bound(const V& z,int n,I dv,V& cur,Short& scores)const {
        I dt=dv*inv,t=point(t0+dt,T,z,n);
        if(ceilpart(t.absmax(),cap.hi)>(m==1?208:166)*R/100||
           ceilpart(t.absmax(),max(Z(0),dmax.hi))>83*R/100)return false;
        I D(max(Z(0),dmax.lo),max(Z(0),dmax.hi));
        for(int j=0;j<n;++j)if(mask>>j&1){
            I g=point(G[j],S[j],z,n);
            I k=t*S[j][j]+2*T[j]*g;
            // F'' <= E/sqrt(1-t^2 d^2) - d^3 T_j^2/3 for d >= 0.
            // Use the reciprocal bound 2 only for a positive numerator.
            if(d1[j].absmax()||T[j].absmax()){
                I E=-sq(t)*D*sq(d1[j])-2*t*sq(D)*T[j]*d1[j];
                k=k+m*(pt(E.hi>0?2*E.hi:E.hi)-D*sq(D)*sq(T[j])/3);
            }
            cur[j]=cur[j]+w*k;
        }
        // Price differences are fixed for this whole box. Evaluate the
        // remainder at each vertex of the path's coordinate projection.
        const int all=(1<<n)-1,other=all^mask;
        for(int h=mask;;h=(h-1)&mask){
            V u;
            for(int j=0;j<n;++j)u[j]=pt(z[j][h>>j&1]);
            I d=point(d0,d1,u,n),dt1=point(dt,T,u,n),tt=t0+dt1;
            I tmp=-F0-Ft*dt1;
            for(int j=0;j<n;++j)if(mask>>j&1){
                I x=point(0,S[j],u,n);
                tmp=tmp+u[j]*(dt1*G[j]+tt*x/2-Fx[j]);
            }
            Z v0=(w*(tmp+pt(m*lower_F(d,tt)))).lo;
            for(int h0=other;;h0=(h0-1)&other){
                scores[h0|h]+=v0;
                if(!h0)break;
            }
            if(!h)break;
        }
        return true;
    }
};
struct Test{
    int id,f,n,r,k;
    Z radius;
    V full{},low{},high{};
    I margin;
    Mat V0{};
    Edge edge[K];
    long long outside=0,inside=0,good=0,trials=0;
    Z best=100*R;
    void input(){
        require(bool(std::cin>>id>>f>>n>>r>>k>>radius)&&n>0&&n<=H&&r>0&&r<=J&&k>0&&k<=K&&radius>=0&&radius<=R/50,"test");
        margin=read();
        require(margin.lo>=0&&margin.hi<R&&((id==winning_id)==(radius>0)),"local radius");
        for(int j=0;j<n;++j){
            I a=read(),b=read();
            require(a.lo<b.hi,"box");
            full[j]=I(a.lo,b.hi);
            require(full[j].absmax()<=R&&full[j].span()<=R,"coordinate range");
        }
        for(int j=0;j<r;++j){low[j]=read();high[j]=read();}
        for(int j=0;j<n;++j)for(int b=0;b<n;++b){
            V0[j][b]=read();
            require(V0[j][b].absmax()<=2*R,"quadratic coefficient");
        }
        for(int h=0;h<k;++h)edge[h].input(n,r);
    }
    bool prices(const V& z,V& out){
        double x[J+1]={},l[J],u[J];
        for(int j=0;j<r;++j){x[j]=l[j]=real(low[j].hi)+1e-9;u[j]=real(high[j].lo)-1e-9;}
        V center;for(int j=0;j<n;++j)center[j]=pt(z[j].mid());
        for(int j=0;j<k;++j)if(!edge[j].prepare(z,center,n))return false;
        for(int h=0;h<r;++h)for(int j=0;j<k;++j){
            Edge &e=edge[j];
            if(e.a!=r)x[e.a]=max(x[e.a],x[e.b]+e.lo);
            if(e.b!=r)x[e.b]=max(x[e.b],x[e.a]-e.hi);
        }
        for(int j=0;j<r;++j)if(x[j]>u[j])return false;
        for(int h=0;h<6;++h)for(int m=1;m<(1<<r);++m){
            double a=-10,b=10,c=1e-17,p=0;
            for(int j=0;j<r;++j)if(m>>j&1){a=max(a,l[j]-x[j]);b=min(b,u[j]-x[j]);}
            for(int j=0;j<k;++j){
                Edge& e=edge[j];int dir=(m>>e.a&1)-(m>>e.b&1);
                if(!dir)continue;
                double w=x[e.a]-x[e.b];
                p+=dir*(e.linear-e.loss*w);c+=e.loss;
                a=max(a,dir>0?e.lo-w:w-e.hi);
                b=min(b,dir>0?e.hi-w:w-e.lo);
            }
            double v=min(b,max(a,p/c));
            for(int j=0;j<r;++j)if(m>>j&1)x[j]+=v;
        }
        out[r]=0;
        for(int j=0;j<r;++j){
            out[j]=pt(std::abs(x[j])<6?Z(x[j]*R):Z(0));
            if(out[j].lo<low[j].hi||out[j].hi>high[j].lo)return false;
        }
        return true;
    }
    bool test(V& z){
        for(int j=0;j<k;++j)if(edge[j].exclude(z,n)){++outside;return true;}
        bool local=radius>0;
        for(int j=0;j<n;++j)if(z[j].absmax()>radius)local=false;
        if(local){++inside;return true;}
        V c,cur;
        if(!prices(z,c))return false;
        ++trials;
        Short vals{};
        for(int j=0;j<n;++j)cur[j]=V0[j][j];
        for(int j=0;j<k;++j){
            auto& e=edge[j];if(!e.bound(z,n,c[e.a]-c[e.b],cur,vals))return false;
        }
        Z charge=-margin.lo;
        for(int j=0;j<n;++j){
            Z s=z[j].span();
            charge+=ceildiv(ceilpart(max(Z(0),cur[j].hi),ceilpart(s,s)),8);
        }
        // Expand the quadratic part in the endpoint bits. Evaluate each coefficient once.
        V lo,span;
        for(int j=0;j<n;++j){lo[j]=pt(z[j].lo);span[j]=pt(z[j].span());}
        I v=0;
        Short G;
        G[0]=0;
        for(int j=0;j<n;++j){
            I c=Edge::point(0,V0[j],lo,n);
            v=v+c*lo[j];
            Z offset=(span[j]*(c+V0[j][j]*span[j]/2)).lo;
            Short delta;
            delta[0]=offset;
            for(int k=0;k<j;++k){
                Z d=(V0[j][k]*span[j]*span[k]).lo;
                for(int i=0;i<(1<<k);++i)delta[i+(1<<k)]=delta[i]+d;
            }
            for(int i=0;i<(1<<j);++i)G[i+(1<<j)]=G[i]+delta[i];
        }
        Z least=100*R;
        for(int h=0;h<(1<<n);++h){
            Z d=vals[h]+G[h]+(v/2).lo-charge;
            if(d<=128)return false;
            least=min(least,d);
        }
        best=min(best,least);++good;return true;
    }
    void cover(V z){
        if(test(z))return;
        int j=0;
        for(int i=1;i<n;++i)if(z[i].span()>z[j].span())j=i;
        if(z[j].span()<=R/10000000){
            std::fprintf(stderr,"unresolved %d %d %.10g\n",id,f,real(z[j].span()));
            for(int i=0;i<n;++i)std::fprintf(stderr," %.8f",z[i].center());
            std::fprintf(stderr,"\n");std::exit(1);
        }
        V other=z;other[j].hi=z[j].lo=z[j].mid();
        cover(z);cover(other);
    }
};
}
int main(){
    int id=-1,total=1;
    for(int j=0;j<total;++j){
        Test t{};
        t.input();
        if(j==0){
            id=t.id;
            total=factor_count(id);
            require(total>0,"diagram");
        }
        require(t.id==id&&t.f==j,"factor order");
        t.cover(t.full);
        std::printf("%d %d outside %lld global %lld local %lld attempts %lld margin %lld\n",
                    t.id,t.f,t.outside,t.good,t.inside,t.trials,static_cast<long long>(t.best));
        std::fflush(stdout);
    }
    std::cin>>std::ws;
    require(std::cin.eof(),"extra input");
}

