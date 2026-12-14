// Continuous wall certificates for a seven-region partition, m >= 16.
// Unit vectors and corner points arrive with component errors <= 10^-15.
// Length totals and score tables are in units of 10^-8.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {
using namespace std;
using Z = long long;
using Wide = __int128;
constexpr int G=256;
constexpr Z H=1000000000000000LL;
constexpr Z Margin=5000;

void require(bool ok, const char* msg) {
    if(!ok) {cerr<<"Failed "<<msg<<"\n";exit(1);}
}

struct Point {
    Z x,y;
    void read(Z bound) {
        require(bool(cin>>x>>y) && -bound<=x && x<=bound && -bound<=y && y<=bound,"point");
    }
    Point operator-(Point p)const{return {x-p.x,y-p.y};}
    Wide dot(Point p)const{return Wide(x)*p.x+Wide(y)*p.y;}
    Wide error()const{return abs(x)+abs(y);}
};

Z ceil_units(Wide a) {
    return Z(a/H+(a%H>0));
}

struct Data {
    Z sec;
    Point start[G+1],end[G+1],vertex[G+1][5];
    void read() {
        require(bool(cin>>sec) && H<sec && sec<2*H,"radius");
        for(int i=0;i<=G;i++) {
            start[i].read(H);
            end[i].read(H);
            for(auto& p:vertex[i])p.read(2*H);
        }
    }
    Z jump(Point q)const {
        // In units of 10^-8, with input points in millionths.
        Wide v=10000*q.dot(q);
        Z j=Z(sqrt((long double)v));
        require(j>=0 && j<3000000000LL,"edge root");
        if(Wide(j)*j<v)++j;
        require(Wide(j)*j>=v,"edge rounding");
        return ceil_units(Wide(j)*sec);
    }
    Z endpoint(int i,Point v)const {
        Point n{-v.y,v.x};
        Wide value=n.dot(vertex[i][0]);
        for(auto p:vertex[i])value=max(value,n.dot(p));
        return ceil_units(100*(value+n.error()));
    }
};

struct Step {Point point;Z distance;};
struct Body {
    Step left[G+1],right[G+1];
    Z perimeter;
    void read(const Data& data) {
        int n;
        require(bool(cin>>n)&&1<=n&&n<=256,"body");
        vector<Point> q(n);
        for(auto& v:q)v.read(10000000);
        vector<Z> cost(n);
        perimeter=0;
        for(int i=0;i<n;i++) {
            cost[i]=data.jump(q[(i+1)%n]-q[i]);
            perimeter+=cost[i];
        }
        auto support=[&](Point u) {
            int j=0;
            for(int i=1;i<n;i++)if((q[i]-q[j]).dot(u)>0)j=i;
            for(int i=0;i<n;i++)if(i!=j) {
                Point d=q[j]-q[i];
                require(d.dot(u)>d.error(),"support direction");
            }
            return j;
        };
        int initial=support(data.start[0]);
        // Each increment is less than a quarter turn. For a CCW convex
        // polygon, advance along edges to the next supporting vertex.
        auto sweep=[&](const Point* normals,Step* out) {
            int j=initial;
            Z length=0;
            for(int i=0;i<=G;i++) {
                int k=support(normals[i]);
                while(j!=k) {
                    length+=cost[j];
                    j=(j+1)%n;
                }
                out[i]={q[k],length};
            }
        };
        sweep(data.start,left);
        sweep(data.end,right);
        require(left[G].distance==perimeter &&
                right[G].distance==perimeter+right[0].distance,"full circuit");
    }
};

struct Certificate {
    Z lo[2*G][6],hi[2*G][6];
    void read(int k,const Data& data) {
        Z base;
        require(bool(cin>>base)&&-30*100000000LL<=base&&base<=30*100000000LL,"base");
        vector<Body> q(k);
        for(auto& b:q)b.read(data);
        auto cost=[&](int i,int l,int r) {
            auto a=q[(i+k-1)%k].right[r],b=q[i].left[l];
            return a.distance-b.distance+data.endpoint(r,a.point-b.point);
        };
        // Endpoint zero is fixed. The last run finishes one full turn later.
        base-=q.back().perimeter+cost(0,0,0);
        for(int j=0;j<k-1;j++) {
            for(int i=0;i<G;i++)lo[i+G][j]=hi[i+G][j]=(j==0?base:0)-cost(j+1,i,i+1);
            for(int i=G-1;i;i--) {
                lo[i][j]=min(lo[2*i][j],lo[2*i+1][j]);
                hi[i][j]=max(hi[2*i][j],hi[2*i+1][j]);
            }
        }
    }
};

using Cell=array<int,6>;
struct Coverage {
    int n,mode;
    vector<pair<int,int>> order;
    vector<Certificate> family;
    Z accepted=0,excluded=0,tests=0,worst=10000000000LL;
    array<int,2*G> lo{},hi{};
    Coverage() {
        for(int i=0;i<G;i++)lo[i+G]=i,hi[i+G]=i+1;
        for(int i=G-1;i;i--)lo[i]=lo[2*i],hi[i]=hi[2*i+1];
    }
    bool possible(const Cell &c)const {
        int a[8]={},b[8]={},l[7],h[7];
        for(int i=0;i<n;i++) {
            a[i+1]=max(a[i],lo[c[i]]);
            b[i+1]=hi[c[i]];
            if(a[i+1]>=b[i+1])return false;
        }
        a[n+1]=b[n+1]=G;
        for(int i=n;i>0;i--)b[i]=min(b[i+1],b[i]);
        for(int i=0;i<=n;i++) {
            l[i]=a[i+1]-b[i];
            h[i]=b[i+1]-a[i];
            if(mode==2&&(1000*l[i]>=305*G||1000*h[i]<=96*G))return false;
        }
        if(mode==1&&1000*a[1]>=96*G&&1000*b[1]<=305*G)return false;
        for(auto [i,j]:order)if(l[i]>=h[j])return false;
        return true;
    }
    void check(Cell c,const vector<int>& active) {
        if(!possible(c)){++excluded;return;}
        vector<int> keep;
        keep.reserve(active.size());
        for(int id:active) {
            const auto& w=family[id];
            ++tests;
            Z lower=0,upper=0;
            for(int j=0;j<n;j++) {
                lower+=w.lo[c[j]][j];
                upper+=w.hi[c[j]][j];
            }
            if(lower>Margin) {
                ++accepted;
                worst=min(worst,lower);
                return;
            }
            if(upper>Margin)keep.push_back(id);
        }
        int split=int(min_element(c.begin(),c.begin()+n)-c.begin());
        require(c[split]<G,"uncovered cell");
        c[split]*=2;
        check(c,keep);
        c[split]++;
        check(c,keep);
    }
    void run(const Data& data) {
        string key;
        int k,m,count;
        require(bool(cin>>key>>k>>mode>>m>>count)&&5<=k&&k<=7&&0<=mode&&mode<=2
                &&0<=m&&m<=14&&count>0&&count<=10000,"header");
        n=k-1;
        for(int i=0;i<m;i++) {
            int u,v;
            require(bool(cin>>u>>v)&&0<=u&&u<k&&0<=v&&v<k&&u!=v,"order");
            order.emplace_back(u,v);
        }
        family.resize(count);
        vector<int> active;
        for(int i=0;i<count;i++) {
            family[i].read(k,data);
            active.push_back(i);
        }
        Cell c;
        c.fill(1);
        check(c,active);
        cout<<key<<" witnesses "<<count<<" excluded "<<excluded<<" accepted "<<accepted
            <<" tests "<<tests<<" slack units "<<worst<<endl;
    }
};
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Data data;
    data.read();
    int m;
    require(bool(std::cin>>m)&&m==15,"family count");
    for(int i=0;i<m;i++)Coverage().run(data);
    std::cin>>std::ws;
    require(std::cin.eof(),"extra records");
}
