// Four comparisons for the seven-leaf tree in an equilateral triangle.
// Input: interval enclosures from triangle_seven_local.py, on the 2^-50 grid.
#include "five_interval.hpp"
#include <iostream>

namespace {
using namespace exact5;
using Quad=array<I,4>;
using Triple=array<I,3>;
using Choice=array<int,3>;
constexpr int side[7]={0,0,1,1,1,2,2};
constexpr int first[4]={1,3,6,4}, last[4]={2,-1,0,5};
Z local;
int limit[11];
I root3,corner;
Normal N[3];
I slopes[3][2],bounds[3][2],poly[3][3];

void input(I& u) {
    require(bool(std::cin>>u.lo>>u.hi) && u.lo>=-4*R && u.lo<=u.hi && u.hi<=4*R,"enclosure");
}

void init() {
    require(bool(std::cin>>local)&&local>0&&local<R/100,"local radius");
    for(int& n:limit) require(bool(std::cin>>n)&&n>0&&n<=120,"path bound");
    auto read=[](I& x,int scale) {
        int n;
        require(bool(std::cin>>n)&&n>=-2*scale&&n<=2*scale,"coefficient");
        x=ratio(n,scale);
    };
    for(auto& a:slopes)for(I& x:a)read(x,100);
    for(auto& a:bounds)for(I& x:a)read(x,100);
    for(auto& a:poly)for(I& x:a)read(x,1000);
    input(root3);
    corner=-4*root3/7;
    N[0]={1,0}; N[1]={ratio(-1,2),root3/2}; N[2]={ratio(-1,2),-root3/2};
}

I distance(int i,I x,I y) {
    auto [c,s]=N[side[i]];
    return 1-c*x-s*y;
}

// Used only for suggesting a corner price. The choices are rechecked below.
double cap(double t,double d) {
    double q=std::clamp(t*d,-.999999,.999999),z=q*q;
    if(z<1.e-6)return d*d*q*(1./3+z/10);
    return d*d*(std::asin(q)-q*std::sqrt(1-q*q))/(2*z);
}

bool propose(int a,int b,I x,I y,I l,I r,I& p) {
    auto wall=[&](int i) {
        auto [c,s]=N[side[i]];
        I d=distance(i,x,y);
        return std::pair{d,-(1+d)*(c*y-s*x)/2};
    };
    auto [d,f]=wall(a);
    auto [e,g]=wall(b);
    auto slack=[](I z,I d,int i) {
        return min(207.99999999/limit[i],.8299999999/max(1.e-9,real(d.hi)))-real(z.span())/2;
    };
    double h=slack(l,d,a),j=slack(r,e,b);
    double L=l.center(),U=r.center();
    double lo=max({-2.2+1.e-10,L-h,U-j}),hi=min({2.2-1.e-10,L+h,U+j});
    if(!(lo<=hi))return false;
    auto der=[&](double q) {
        return corner.center()-f.center()+g.center()+cap(L-q,d.center())-cap(q-U,e.center());
    };
    if(der(lo)<=0)hi=lo;
    else if(der(hi)>=0)lo=hi;
    else for(int i=0;i<30;++i) {
        double m=(lo+hi)/2;
        if(der(m)>0)lo=m;
        else hi=m;
    }
    p=pt(Z(R*((lo+hi)/2)));
    return 10*p.absmax()<=22*R;
}

bool valid_curve(I b,Z d,int i) {
    return b.absmax()*limit[i]<=208*R && ceilpart(b.absmax(),max(Z(0),d))*100<=83*R;
}

// With price b and signed distance d affine, the pure price second
// derivative is nonpositive. Below d=0 the primitive is linear.
I upper(I b,I d,I db,I dd) {
    I z(max(Z(0),d.lo),max(Z(0),d.hi));
    I num=-sq(b)*z*sq(dd)-2*b*sq(z)*db*dd;
    return pt(2*max(Z(0),num.hi));
}

struct Pair {
    int k;
    Quad ref,grad;
    Triple prices,dp;
    I F;
    long long excluded=0,near=0,global=0,branches=0;
    void read(int j) {
        k=j;
        for(I& x:ref)input(x);
        for(I& x:prices)input(x);
        input(F);
        for(I& x:grad)input(x);
        for(I& x:dp)input(x);
    }

    // Unused prices may be kept at their reference values.
    bool used(int i)const {
        return i==0?k<2:i==1?k==1||k==3:k>=2;
    }
    int offset(int i)const {return i==0&&k==1?0:2;}
    I affine(int i,const Quad& delta)const {
        int j=offset(i);
        return prices[i]+slopes[i][0]*delta[j]+slopes[i][1]*delta[j+1];
    }
    Triple evaluate(const Choice& mode,const Quad& delta)const {
        Triple p;
        for(int i=0;i<3;++i) {
            if(!used(i))p[i]=prices[i];
            else if(mode[i]==1)p[i]=affine(i,delta);
            else p[i]=bounds[i][mode[i]/2];
        }
        return p;
    }
    Triple deriv(const Choice& mode,int j)const {
        Triple p{0,0,0};
        for(int i=0;i<3;++i)
            if(used(i)&&mode[i]==1&&offset(i)==(j/2)*2)p[i]=slopes[i][j%2];
        return p;
    }

    // Arm prices followed by the signed link coefficient.
    Triple coefficients(const Triple& p,I q)const {
        auto [u,s,t]=p;
        switch(k) {
          case 0:return {-q,q-u,u};
          case 1:return {u-s,0,s};
          case 2:return {t-q,q,-t};
          default:return {s-q,q-t,t-s};
        }
    }

    I potential(const Quad& d)const {
        auto f=[](int j,I x,I y) {return poly[j][0]*sq(x)+poly[j][1]*x*y+poly[j][2]*sq(y);};
        auto [a,b,x,y]=d;
        I v=k==1?-f(0,a,b)-f(1,x,y)-f(2,x,y):f(k==0?0:k-1,x,y);
        for(I z:d)v=v-sq(z)/1000;
        return v;
    }
    I second(int j)const {
        int r=2*(j%2);
        I v=0;
        if(k==1)v=j<2?-poly[0][r]:-poly[1][r]-poly[2][r];
        else if(j>=2)v=poly[k==0?0:k-1][r];
        return 2*(v-ratio(1,1000));
    }

    bool compare(const Quad& box,const Quad& delta,const Choice& mode,const Support& n) {
        auto [x,y,h,v]=box;
        Triple p=evaluate(mode,delta);
        auto [u,s,t]=p;
        int a=first[k],b=last[k],l=7+k;
        I q=0;
        if(k!=1 && !propose(a,b,x,y,k==0?I(0):k==2?t:s,k==0?u:k==2?I(0):t,q))return false;
        auto [left,right,w]=coefficients(p,q);
        I e=((h-x)*n.x+(v-y)*n.y)/2;
        if(!valid_curve(left,distance(a,x,y).hi,a)
           || (k!=1&&!valid_curve(right,distance(b,x,y).hi,b))
           || !valid_curve(w,max(e.hi,ratio(limit[l],200).hi),l))return false;

        // Four separate second-derivative bounds on the entire box.
        Quad de{-n.x/2,-n.y/2,n.x/2,n.y/2},dc{v,-h,-y,x};
        Z penalty=0;
        for(int j=0;j<4;++j) {
            auto [dl,dr,dw]=coefficients(deriv(mode,j),0);
            I z=second(j)+2*upper(w,e,dw,de[j])+dw*dc[j];
            auto arm=[&](int i,I r,I db) {
                auto [c,s0]=N[side[i]];
                I d=1-c*x-s0*y,o=c*y-s0*x;
                I dd=j==0?-c:j==1?-s0:I(0),du=j==0?-s0:j==1?c:I(0);
                return upper(r,d,db,dd)-r*dd*du-db*((1+d)*du+dd*o);
            };
            z=z+arm(a,left,dl);
            if(k!=1)z=z+arm(b,right,dr);
            penalty+=(pt(max(Z(0),z.hi))*sq(pt(box[j].span()))/8).hi;
        }
        for(int mask=0;mask<16;++mask) {
            Quad z,d;
            I base=-F+corner*q;
            for(int j=0;j<4;++j) {
                z[j]=pt(box[j][(mask>>j)&1]);
                d[j]=z[j]-ref[j];
                base=base-grad[j]*d[j];
            }
            auto [X,Y,H,V]=z;
            Triple P=evaluate(mode,d);
            for(int i=0;i<3;++i)base=base-dp[i]*(P[i]-prices[i]);
            auto [L,U,W]=coefficients(P,q);
            auto cost=[&](int i,I r) {
                auto [c,s0]=N[side[i]];
                I D=1-c*X-s0*Y;
                return primitive(D,r)-(r*(1+D)*(c*Y-s0*X)/2).hi;
            };
            I E=((H-X)*n.x+(V-Y)*n.y)/2;
            Z value=(base+potential(d)+W*(X*V-Y*H)/2).lo+2*primitive(E,W)+cost(a,L);
            if(k!=1)value+=cost(b,U);
            if(value<=penalty)return false;
        }
        return true;
    }

    bool certify(const Quad& box) {
        auto [x,y,h,v]=box;
        auto outside=[&](I a,I b) {
            for(auto [c,s]:N)if((c*a+s*b).lo>R)return true;
            return false;
        };
        auto exceeds=[&](int i,I a,I b) {return distance(i,a,b).lo>ratio(limit[i],100).hi;};
        if(outside(x,y)||outside(h,v)||exceeds(first[k],x,y)
           || (k!=1&&exceeds(last[k],x,y)) || (k==0&&exceeds(3,h,v))
           || (sq(x-h)+sq(y-v)).lo>sq(ratio(limit[7+k],100)).hi) {
            ++excluded;
            return true;
        }
        Quad delta;
        Z rad=0;
        for(int i=0;i<4;++i) {
            if(box[i].span()>R)return false;
            delta[i]=box[i]-ref[i];
            rad=max(rad,delta[i].absmax());
        }
        if(rad<=local) {
            ++near;
            return true;
        }
        Support n((h-x).center(),(v-y).center());
        // At a clip boundary prove the inequality on the whole box for
        // every affine rule that can be active anywhere in it.
        int modes[3]={1,1,1};
        for(int i=0;i<3;++i)if(used(i)) {
            I val=affine(i,delta),a=bounds[i][0],b=bounds[i][1];
            modes[i]=(val.lo<=a.hi?1:0)|(val.hi>=a.lo&&val.lo<=b.hi?2:0)|(val.hi>=b.lo?4:0);
            require(modes[i]!=0,"clipping cases");
        }
        int count=0;
        for(int i=0;i<3;++i)if(modes[0]>>i&1)
          for(int j=0;j<3;++j)if(modes[1]>>j&1)
            for(int r=0;r<3;++r)if(modes[2]>>r&1) {
                if(!compare(box,delta,{i,j,r},n))return false;
                ++count;
            }
        ++global;
        branches+=count;
        return true;
    }

    void cover(Quad box) {
        if(certify(box))return;
        int i=0;
        for(int j=1;j<4;++j)if(box[j].span()>box[i].span())i=j;
        if(box[i].span()<2) {
            std::fprintf(stderr,"Unresolved pair %d at",k);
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
    init();
    for(int i=0;i<4;++i) {
        Pair p;
        p.read(i);
        I d(-2*R,2*R);
        p.cover({d,d,d,d});
        std::printf("Pair %d: %lld excluded, %lld global (%lld branches), %lld local.\n",
                    i,p.excluded,p.global,p.branches,p.near);
        std::fflush(stdout);
    }
    std::cin>>std::ws;
    require(std::cin.eof(),"extra input");
}
