// One continuous cover of all angular and junction choices for m >= 9.
// Build with c++ -std=c++20 -O3 five_global.cpp -o five_global.
// Floating-point arithmetic proposes prices, support vectors and split axes.
// All comparisons discharging a box are integer enclosures.
#include "five_interval.hpp"
using namespace exact5;
namespace {
const I J=ratio(5,4),K=ratio(7,4),T=ratio(4,5);
const I C=ratio(65,1000),B=ratio(44,1000),cut=ratio(33,1000);
const I coef[6]={u0,v0,0,h0,l0,l0+e0};
struct Pair {
    Wall end[2];
    Z maxd=0;
    I adj;
    double cap;
    void set(I a,I u,I v) {
        for(int i=0;i<2;++i) {
            end[i].set(pt(a[i]),u,v);
            for(I d:end[i].d)maxd=max(maxd,d.hi);
        }
        adj=sq(pt(a.span()))/8;
        maxd+=(ratio(57,100)*adj).hi;
        cap=min(1.399,.8298/real(maxd));
    }
};
// Only for price proposals.
double caparea(double d,double t) {
    double z=d*t;
    if(std::abs(z)>.003 && std::abs(z)<1.)
        return (std::asin(z)-z*std::sqrt(1-z*z))/(2*t*t);
    return d*d*z*(1./3+z*z*.1);
}
struct Proof {
    I u,v,w,h,l,r,fu,fv,fw,fh,rr,offset;
    Pair a,b;
    I supp[4][4];
    Z links[4][4],spatial[4][4];
    double lp,lq,xb,xc,g1,h1,g2,h2,delta,cap,zmin,zmax;
    Proof(const Box& box):u(box[0]),v(box[1]),w(box[2]),h(box[3]),l(box[4]),r(box[5]) {
        double x=u.center(),y=v.center(),z=w.center(),t=h.center(),L=l.center(),U=r.center();
        double X=x-z,Y=y-t;
        delta=std::hypot(X,Y)/2;
        Support n(X,Y);
        a.set(r,u,v); b.set(l,u,v);
        rr=pt(proposal(std::hypot(real(u.absmax()),real(v.absmax()))+1.e-10));
        require(sq(rr).lo>=sq(u).hi+sq(v).hi && rr.lo>0 && rr.hi<=ratio(57,100).lo,
                "corner radii");
        fu=sq(pt(u.span()))/8;fv=sq(pt(v.span()))/8;
        fw=sq(pt(w.span()))/8;fh=sq(pt(h.span()))/8;
        offset=q0-J*(h-h0);
        zmin=real(offset.lo);zmax=real(offset.hi);
        cap=min(.6995,.4149/(1+real(h.hi)));
        xb=1-std::sin(U)*x+std::cos(U)*y;
        xc=1-std::sin(L)*x+std::cos(L)*y;
        double D1=(1+xc)*(y*std::sin(L)+x*std::cos(L)),D2=(1+xb)*(y*std::sin(U)+x*std::cos(U));
        double Ga=pi.center()/5-(U-L)/2,Ha=pi.center()/5-L/2;
        g1=Ga-(D2-D1)/2;h1=Ha-(D1-(2+t)*z+x*t-y*z)/2;
        g2=g1+.044*Ga;h2=h1+.044*Ha;
        double dl=L-l0.center(),de=U-L-e0.center();
        lp=p0.center()+3.239*(x-u0.center())+1.043*(y-v0.center())+.639*z
           -.468*(t-h0.center())-.53*dl-1.121*de;
        lq=q0.center()+.287*(x-u0.center())-.947*(y-v0.center())+1.644*z
           -1.203*(t-h0.center())-.651*dl-.304*de;
        for(int i=0;i<4;++i) {
            I x=pt(u[i/2]),y=pt(v[i%2]);
            for(int j=0;j<4;++j) {
                I z=pt(w[j/2]),t=pt(h[j%2]);
                links[i][j]=(((x-z)*n.x+(y-t)*n.y)/2).lo;
                supp[i][j]=((2+t+y)*z-x*t)/2;
                spatial[i][j]=((sq(x-u0)+sq(y-v0)+sq(z)+sq(t-h0))/10).hi;
            }
        }
    }
    // The whole-interval checks start here, after rounding the proposed prices.
    bool test(double x,double y,bool solo=false) const {
        double d=a.cap,e=b.cap,f=min(1.399,d+e);
        double lo=max(-f,solo?-2*cap:zmax-cap),hi=min(f,solo?2*cap:zmin+cap);
        if(lo>hi)return false;
        y=max(lo,min(y,hi));x=max(max(-d,y-e),min({d,y+e,x}));
        I p=pt(proposal(x)),q=pt(proposal(y));
        I t=solo?q:2*(q-offset);
        if(!valid(p,a.maxd)||!valid(p-q,b.maxd)||!valid(q,ratio(35,100).hi)
           ||!valid(t,R+h.hi))return false;
        I cost=rr*((1+(1+2*rr)*pt(p.absmax()))*a.adj
                     +(1+(1+2*rr)*pt((p-q).absmax()))*b.adj);
        if(!solo) {
            I bottom=4*J*pt(max(Z(0),offset.hi-q.lo))*sq(1+h)*200/111
                     -4*sq(J)*sq(1+h)*(1+h)/6;
            cost=cost+6*T*pt(max(Z(0),-w.lo))*fw+pt(max(Z(0),bottom.hi))*fh;
        }
        Z start[4],core[2][4];
        for(int i=0;i<2;++i) {
            I H=pt(h[i]);
            Z y=primitive(1+H,solo?q:2*(q-q0+J*(H-h0)))/(solo?1:2);
            for(int j=0;j<2;++j) {
                I z=pt(w[j]);
                start[2*j+i]=y+(solo?0:((alpha+K*(H-h0)-T*sq(z))*z).lo);
            }
        }
        Z target=cost.hi+(solo?ratio(324,100).hi:g0.hi);
        for(int i=0;i<4;++i) {
            Z a=100*R,b=100*R;
            for(int j=0;j<4;++j) {
                Z y=start[j]+(q*supp[i][j]).lo+2*primitive(links[i][j],q.absmax());
                a=min(a,y);b=min(b,y-spatial[i][j]);
            }
            core[0][i]=a-target;core[1][i]=b-target;
        }
        bool big=true,small=!solo;
        Z Y[2][2][4];
        for(int j=0;j<2;++j) for(int i=0;i<4;++i) {
            const auto &m=a.end[j],&n=b.end[j];
            Y[0][j][i]=primitive(m.d[i],p)-(p*m.D[i]/2).hi;
            Y[1][j][i]=primitive(n.d[i],p-q)+((p-q)*n.D[i]/2).lo;
        }
        for(int j=0;j<2;++j)for(int k=0;k<2;++k) {
            I dl=pt(l[k])-l0,de=pt(r[j]-l[k])-e0;
            I f=p*(pi/5-pt(r[j]-l[k])/2)+q*(pi/5-pt(l[k])/2);
            I m=(p-q)*b.end[k].pure-p*a.end[j].pure;
            Z H=f.lo+min(Z(0),(B*(f+(solo?I(0):C))).lo)-max((m*fu).hi,(-m*fv).hi);
            Z loss=((7*sq(dl)+11*sq(de)+7*dl*de)/100).hi;
            for(int i=0;i<4;++i) {
                Z y=Y[0][j][i]+Y[1][k][i]+H;
                big=big && core[0][i]+y>(solo?0:cut.hi);
                small=small && core[1][i]+y>loss;
                if(!big&&!small)return false;
            }
        }
        return true;
    }
    // A bisection heuristic in the price variables, never an acceptance test.
    bool prices(bool solo,bool high=false) const {
        double lo=max(-1.399,solo?-2*cap:zmax-cap),hi=min(1.399,solo?2*cap:zmin+cap);
        double A=a.cap,D=b.cap;
        lo=max(lo,-A-D);hi=min(hi,A+D);
        if(lo>hi)return false;
        double p=0,q=0,G=high?g2:g1,H=high?h2:h1;
        for(int t=0;t<7;++t){
            q=(lo+hi)/2;
            double L=max(-A,q-D),U=min(A,q+D);
            for(int j=0;j<8;++j) {
                p=(L+U)/2;
                if(G>caparea(xb,p)+caparea(xc,p-q))L=p;
                else U=p;
            }
            double gy=caparea(xc,p-q);
            double gp=G-caparea(xb,p)-gy;
            double gq=H+gy-2*caparea(delta,q)-caparea(1+h.center(),solo?q:2*q-zmin-zmax);
            if((q+D<A&&gp>0)||(q-D>-A&&gp<0))gq+=gp;
            if(gq>0)lo=q;else hi=q;
        }
        return test(p,q,solo);
    }
    int go() const {
        if(test(lp,lq))return 2;
        if(test(0.,0.,true)||test(2*g1+h1,g1+2*h1,true))return 3;
        if(test(2*g1+h1,g1+2*h1)||test(p0.center(),q0.center()))return 2;
        if(prices(false)||prices(false,true))return 2;
        if(prices(true))return 3;
        return 0;
    }
};
array<Z,5> count{};
void cover(const Box& box) {
    if(box[4].lo>box[5].hi || (sq(box[0])+sq(box[1])).lo>ratio(16,100).hi
       || (sq(box[2])+sq(box[3])).lo>ratio(9,100).hi) {++count[1];return;}
    bool local=true;
    int j=0;
    const int weights[6]={100,100,92,97,46,47};
    for(int i=0;i<6;++i) {
        if(box[i].span()*weights[i]>box[j].span()*weights[j]) j=i;
        if((box[i]-coef[i]).absmax()>(i<4?R/4000:R/2000)) local=false;
    }
    if(local) {++count[4];return;}
    int a=Proof(box).go();
    if(a) {++count[a];return;}
    auto [left,right]=split(box,j);
    cover(left);cover(right);
}
} // namespace
int main() {
    I u=radius(ratio(2,5)),w=radius(ratio(3,10)),l{0,ratio(629,100).hi};
    cover({u,u,w,w,l,l});
    std::printf("Outside %lld, augmented %lld, one-sided %lld, local %lld\n",
                (long long)count[1],(long long)count[2],(long long)count[3],(long long)count[4]);
}
