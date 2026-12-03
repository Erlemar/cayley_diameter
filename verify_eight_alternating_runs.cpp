// Two ordinary gathers at each of the four fixed gaps, with arbitrary gap widths.
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>

namespace {
using Row=std::array<int,9>;
using Slots=std::array<int,4>;
struct Request {int name,before;};
using Plan=std::vector<Request>;
int bit(int i) {return 1<<i;}
void gather(Plan &plan,const Row &source,const Row &target,int selected) {
    int active=511;
    for (int p:target) if (selected&bit(p)) {
        int before=0;
        for (int x:source) {
            if (x==p) break;
            before|=bit(x);
        }
        if (active&before) plan.push_back({p,active&before});
        active^=bit(p);
    }
}
int excess(int a,int b) {
    int z=a*b%3;
    return 2*z+6*(std::min(a,b)==1 && z>0)+6*(a*b==1);
}
struct Prices {
    std::array<std::array<Plan,8>,8> plans;
    explicit Prices(const Slots &dest) {
        for (int picked=0;picked<8;++picked) for (int cut=0;cut<4;++cut) for (int flip=0;flip<2;++flip) {
            Row a{},b{};
            int j=0,sel=bit(7);
            for (int t=0;t<4;++t) {
                int i=(t+cut)%4;
                int from=int(std::find(dest.begin(),dest.end(),i)-dest.begin());
                a[j]=2*i; b[j++]=2*from;
                if ((dest[i]+4-cut)%4>t) sel|=bit(2*i);
                if (i<3) {
                    a[j]=b[j]=2*i+1; ++j;
                    if (picked&bit(i)) sel|=bit(2*i+1);
                } else {
                    a[j]=b[j]=7+flip; ++j;
                    a[j]=b[j]=8-flip; ++j;
                }
            }
            Plan &plan=plans[picked][2*cut+flip];
            gather(plan,a,b,sel); gather(plan,b,a,511^sel);
        }
    }
    int worst(const Slots &widths) const {
        Row w{};
        for (int i=0;i<4;++i) w[2*i]=widths[i];
        int largest=0;
        std::array<int,512> sums{};
        for (w[1]=1;w[1]<=4;++w[1]) for (w[3]=1;w[3]<=4;++w[3]) for (w[5]=1;w[5]<=4;++w[5])
        for (w[7]=0;w[7]<=4;++w[7]) for (w[8]=0;w[8]<=4;++w[8]) {
            if (!w[7] && !w[8]) continue;
            for (int m=1;m<512;++m) sums[m]=sums[m&(m-1)]+w[__builtin_ctz(unsigned(m))];
            for (const auto &choices:plans) {
                int best=1000;
                for (const Plan &plan:choices) {
                    int cost=0;
                    for (auto r:plan) cost+=excess(w[r.name],sums[r.before]);
                    best=std::min(best,cost);
                    if (best<=largest) break;
                }
                largest=std::max(largest,best);
            }
        }
        return largest;
    }
};
}
int main() {
    Slots dest{0,1,2,3};
    do {
        bool fixed=false;
        for (int i=0;i<4;++i) fixed|=dest[i]==i;
        if (fixed) continue;
        Prices prices(dest);
        for (int code=0;code<256;++code) {
            Slots w{};
            for (int i=0;i<4;++i) w[i]=1+(code>>(2*i)&3);
            bool valid=true;
            for (int i=0;i<4;++i) valid&=w[i]==w[dest[i]];
            if (!valid) continue;
            for (int i:dest) std::cout<<i<<' ';
            for (int v:w) std::cout<<v<<' ';
            std::cout<<prices.worst(w)<<'\n';
        }
    } while (std::next_permutation(dest.begin(),dest.end()));
}
