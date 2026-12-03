// Count prescribed increasing runs, with sign and circular travel, on odd circles.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Count=std::int64_t;
using Pair=std::array<Count,2>;
using Histogram=std::array<Pair,161>;
using WideHistogram=std::array<std::array<__int128_t,2>,161>;

int distance(int x,int y,int n) {
    int v=(x-y+n)%n;
    return std::min(v,n-v);
}

Histogram census(int n, int d, int run, int max_pairs) {
    int labels=n-run, edge_count=1<<(labels-1), range=labels*(n/2);
    // Select exact exterior join sets that are matchings with at most max_pairs edges.
    std::vector<int> coefficient(edge_count);
    for(int t=0;t<edge_count;++t)
        coefficient[t]=(!(t&(t<<1)) && __builtin_popcount(unsigned(t))<=max_pairs);
    for(int bit=1;bit<edge_count;bit*=2)
        for(int t=0;t<edge_count;++t) if(t&bit) coefficient[t]-=coefficient[t^bit];
    WideHistogram answer{};
    std::array<__int128_t,2> ungraded{};
    std::array<Count,17> factorial{1};
    for(int i=1;i<=labels;++i)factorial[i]=factorial[i-1]*i;
    for(int edges=0;edges<edge_count;++edges) {
        if(!coefficient[edges]) continue;
        std::vector<int> starts{0};
        for(int i=1;i<labels;++i) if(!(edges&(1<<(i-1)))) starts.push_back(i);
        int blocks=starts.size(),full=(1<<blocks)-1;
        starts.push_back(labels);
        std::vector<int> width(blocks),weight(full+1);
        int odd=0;
        int travel[17][16]{};
        for(int j=0;j<blocks;++j) {
            width[j]=starts[j+1]-starts[j];
            odd|=(width[j]%2)<<j;
            for(int a=0;a+width[j]<=labels;++a)
                travel[a][j]=width[j]*distance((d+run+a)%n,run+starts[j],n);
        }
        if(blocks<=1)continue;
        // Independent counts with travel omitted. Two odd-width free blocks
        // cancel the signed sum by exchanging consecutive odd-block ranks.
        auto permutations=[&](int free,bool signed_count) {
            return signed_count && __builtin_popcount(unsigned(free&odd))>1
                ? Count(0) : factorial[__builtin_popcount(unsigned(free))];
        };
        int last=1<<(blocks-1);
        for(int sign=0;sign<2;++sign) {
            Count ways=permutations(full,sign)-permutations(full^1,sign)
                -permutations(full^last,sign)+permutations(full^last^1,sign);
            ungraded[sign]+=__int128_t(coefficient[edges])*ways;
        }
        for(int s=1;s<=full;++s) weight[s]=weight[s&(s-1)]+width[__builtin_ctz(unsigned(s))];
        // The range for each subset is only as wide as its total number of labels permits.
        std::vector<int> base(full+2),low(full+1,range+1),high(full+1,-1);
        for(int s=0;s<=full;++s) base[s+1]=base[s]+1+weight[s]*(n/2);
        std::vector<Pair> dp(base.back());
        dp[0][0]=1; low[0]=high[0]=0;
        for(int s=0;s<full;++s) {
            if(high[s]<0) continue;
            for(int rest=full^s;rest;rest&=rest-1) {
                int j=__builtin_ctz(unsigned(rest)),add=1<<j,t=s|add;
                if((!s && !j) || (t==full && j==blocks-1)) continue;
                int c=travel[weight[s]][j];
                int flip=(width[j]%2) && (__builtin_popcount(unsigned((s&odd)>>(j+1)))%2);
                low[t]=std::min(low[t],low[s]+c); high[t]=std::max(high[t],high[s]+c);
                auto* dest=dp.data()+base[t]+c;
                const auto* from=dp.data()+base[s];
                for(int v=low[s];v<=high[s];++v) {
                    dest[v][0]+=from[v][flip];
                    dest[v][1]+=from[v][1-flip];
                }
            }
        }
        for(int v=low[full];v<=high[full];++v) for(int p=0;p<2;++p)
            answer[v][p]+=__int128_t(coefficient[edges])*dp[base[full]+v][p];
    }
    Histogram result{};
    for(int v=0;v<=range;++v) for(int p=0;p<2;++p) {
        assert(answer[v][p]>=0 && answer[v][p]<=Count(20922789888000LL));
        result[v][p]=Count(answer[v][p]);
    }
    Pair sums{};
    for(const auto& x:result)for(int p=0;p<2;++p)sums[p]+=x[p];
    assert(sums[0]+sums[1]==ungraded[0] && sums[0]-sums[1]==ungraded[1]);
    return result;
}

Histogram direct(int n,int d,int run,int max_pairs) {
    std::vector<int> labels(n-run);
    std::iota(labels.begin(),labels.end(),run);
    Histogram result{};
    do {
        if(labels.front()==run || labels.back()==n-1) continue;
        int edges=0,sign=0,travel=0;
        for(int i=0;i<n-run;++i) {
            if(i && labels[i]==labels[i-1]+1) edges|=1<<(labels[i]-run-1);
            for(int j=0;j<i;++j) sign^=labels[j]>labels[i];
            travel+=distance((run+d+i)%n,labels[i],n);
        }
        if(!(edges&(edges<<1)) && __builtin_popcount(unsigned(edges))<=max_pairs) ++result[travel][sign];
    } while(std::next_permutation(labels.begin(),labels.end()));
    return result;
}

int main(){
#ifdef NDEBUG
    std::cerr<<"Enable assertions."<<std::endl;
    return 2;
#endif
    for(int run:{5,6}) for(int n:{9,11,13}) for(int d=0;d<n;++d)
        assert(census(n,d,run,9-run)==direct(n,d,run,9-run));
    std::cout<<"Checked every travel bin and both signs at 66 small placements."<<std::endl;
    Count upper=0;
    for(int run:{5,6}) for(int d=run==5?9:10;d<=10;++d) {
        auto answer=census(21,d,run,9-run);
        Pair total{},band{};
        Count odd_band=0;
        for(int v=0;v<=160;++v) for(int p=0;p<2;++p) {
            total[p]+=answer[v][p];
            if(v+run*d>=135 && v+run*d<=179) band[p]+=answer[v][p];
            if(p && v+run*d>=124 && v+run*d<=183) odd_band+=answer[v][p];
        }
        if(run==5) {
            assert((total==Pair{8713397014350LL,8713394015216LL}));
            assert((band==(d==9 ? Pair{3910545895263LL,3910545716330LL}
                               : Pair{5456894611798LL,5456894180049LL})));
            std::cout<<"displacement "<<d<<" before "<<total[0]<<" "<<total[1]
                     <<" within band "<<band[0]<<" "<<band[1]<<std::endl;
            assert(odd_band==(d==9 ? 6876866844900LL : 7808621167364LL));
        } else {
            assert(total[1]==536058047356LL && odd_band==524042912082LL);
        }
        upper+=42*odd_band;
        std::cout<<"Unique maximal run "<<run<<" displacement "<<d<<" odd before "<<total[1]
                 <<" odd travel 124 through 183 "<<odd_band<<std::endl;
    }
    assert(upper==638800298822532LL);
    std::cout<<"Long-run odd candidates after the travel and run restrictions "<<upper<<std::endl;
}
