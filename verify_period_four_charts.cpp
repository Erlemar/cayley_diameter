// Read verify_period_four.py output and emit the finite layouts still requiring
// individual stable placements. Build as C++17.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Pattern=std::array<int,4>;
using Int=long long;

int mod(int x,int n) { return (x%n+n)%n; }
int floordiv(int x,int n) { return (x-mod(x,n))/n; }
int ceildiv(int x,int n) { return (x+n-1)/n; }

int band(int s) {
    static constexpr int initial[]={0,14,14,14,14,14,14,16,26,28,28,28,28,30,32,
                                     38,40,42,42,42,44,46,50,52,54,56};
    static constexpr int tail[]={56,58,60,62,64,66,68,70,70};
    return s<26?initial[s]:tail[(s-26)%9]+16*((s-26)/9);
}
int ends(int s) {
    static const std::array<int,89> costs=[] {
        std::array<int,89> out{};
        for (int n=0;n<89;++n) for (int j=0;j<=n;++j)
            out[n]=std::max(out[n],band(j)+band(n-j));
        return out;
    }();
    if (s<89) return costs.at(s);
    return costs[80+(s-80)%9]+16*((s-80)/9);
}

struct Route {
    std::string mask;
    int phase[2],batch[2],excess[2],num,den;
    bool available() const { return mask!="-"; }
};
struct Middle {
    int period,initial,waste,reach,fixed[2]{},baseline,raw_loss;
    const Route& route;
    Middle(const Pattern& d,int n,int D,const Route& plan):period(plan.mask.size()),
        initial(0),waste(0),reach(D),baseline(0),raw_loss(0),route(plan) {
        for (int i=0;i<period;++i) {
            int v=plan.mask[i]-'0';
            initial+=v;
            if (!d[i%4]) ++fixed[v];
            int cost=v!=(d[i%4]>0)?std::abs(d[i%4]):0;
            waste+=cost;
            if (i<n%period) {baseline+=v;raw_loss+=cost;}
        }
        baseline+=(n/period)*initial;
        raw_loss+=(n/period)*waste;
        for (int side=0;side<2;++side) for (int u=0;u<D;++u) {
            int i=side?n-D+u:u, v=d[i%4], target=i+v;
            if (target>=0 && target<n) continue;
            int original=plan.mask[i%period]-'0';
            baseline+=int(target<0)-original;
            if (original!=(v>0)) raw_loss-=std::abs(v);
        }
    }
    bool fits(int n,int b,Int budget) const {
        int change=b-baseline;
        int can_flip=waste?period/2:fixed[change<0];
        if (change && !can_flip) return false;
        int prefix=change?reach+period*ceildiv(std::abs(change),can_flip):0;
        if (prefix>n-reach) return false;
        int left=prefix+2*reach,right=n-2*reach;
        Int price=2LL*(raw_loss+(waste?reach*std::abs(change):0));
        for (int back=0;back<2;++back) {
            int first=left+mod(route.phase[back]-left,period);
            int batches=std::max(0,(right-first)/(2*route.batch[back]));
            int missing=(back?n-b:b)-batches*route.batch[back];
            if (missing<0) throw std::logic_error("Incorrect batch count");
            price+=batches*route.excess[back]+ends(missing);
        }
        return price<=budget;
    }
};

void enumerate(const Pattern& d,const Route& route,Int& uniform,Int& local,Int& remaining) {
    int norm=0,D=0,moved=0,total=0;
    for (int v:d) {norm+=std::abs(v);D=std::max(D,std::abs(v));moved+=v!=0;total+=v;}
    int t0=total/4;
    // At 1000 repeats, the norm, sign count and lambda cut exclude all
    // patterns outside the certified list. Pages on period four prove this.
    int last=999;
    if (route.available()) {
        int P=route.mask.size(), per_loss=0;
        for (int i=0;i<P;++i)
            if ((route.mask[i]=='1')!=(d[i%4]>0)) per_loss+=std::abs(d[i%4]);
        int A=per_loss?2:P,L=per_loss?2*D+P/2:std::abs(t0)+(P==4?0:P/2);
        int c0=A*L+2*P+5*D+route.batch[0]+route.batch[1];
        int y=A+(per_loss?D:0);
        int bound=t0*t0+2*c0+50+y*y;
        if (per_loss) bound+=2*P*D+2*D*L;
        last=std::max(last,ceildiv(bound*route.den,route.num));
        if (last>30000) throw std::logic_error("Unexpected asymptotic threshold");
    }
    for (int m=std::max(5,ceildiv(D,2));m<=last;++m) {
        if (9*m*norm>944*m+1632) {
            if (9*norm>944) break;
            continue;
        }
        int n=4*m,winding=0,length=0;
        Pattern targets;
        for (int i=0;i<4;++i) {
            int r=mod(d[i],n);
            targets[i]=i+r;
            winding+=r;
        }
        winding/=4;
        for (int j=0;j<4;++j) for (int i=0;i<j;++i)
            length+=std::abs(floordiv(targets[j]-targets[i],4));
        Int q=Int(winding)*(n-winding)-Int(m)*length;
        Int top=4LL*m*m, cap=(top+4)/3;
        int allowance=(16*n+220)/9;
        if (q>allowance) continue;
        int width=static_cast<int>(std::sqrt(allowance-q+4));
        int positive=m*moved-winding;
        int first=std::max(2*m-width,positive);
        int final=std::min(2*m+width,positive+(4-moved)*m);
        if (first>final) continue;
        Route dummy{"0000",{0,0},{3,3},{0,0},1,1};
        Middle middle(d,n,D,route.available()?route:dummy);
        for (int b=first;b<=final;++b) {
            Int adjacent=Int(b)*(n-b)-q;
            Int budget=3*(cap-((cap-adjacent)&1)+2)-1-adjacent;
            if (band(b)+band(n-b)<=budget) {++uniform;continue;}
            if (route.available() && middle.fits(n,b,budget)) {++local;continue;}
            ++remaining;
            std::cout<<m;
            for (int v:d) std::cout<<" "<<v;
            std::cout<<" "<<b<<"\n";
        }
    }
}
}
int main() {
    Pattern d;
    Route route;
    Int uniform=0,local=0,remaining=0;
    int patterns=0;
    while (std::cin>>d[0]>>d[1]>>d[2]>>d[3]>>route.mask
            >>route.phase[0]>>route.batch[0]>>route.excess[0]
            >>route.phase[1]>>route.batch[1]>>route.excess[1]>>route.num>>route.den) {
        enumerate(d,route,uniform,local,remaining);
        ++patterns;
    }
    if (!std::cin.eof()) throw std::logic_error("Malformed pattern row");
    std::cerr<<"Patterns "<<patterns<<" uniform "<<uniform<<" periodic "<<local
             <<" finite layouts "<<remaining<<"\n";
}
