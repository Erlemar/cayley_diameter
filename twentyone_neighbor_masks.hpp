// If a board misses its signed cap, every rank turn misses the opposite cap one lower.
// Each such neighbor must retain its half-circle mask at every rank origin.
#pragma once
#include <array>
#include <fstream>
#include <set>
#include <stdexcept>
#include <vector>

class RankTurnMasks {
    int n, half, full;
    std::vector<unsigned char> allowed;
    std::vector<int> toggles;
    int rotate(int mask,int offset) const {
        if (!offset) return mask;
        return ((mask & ((1<<(n-offset))-1))<<offset) | (mask>>(n-offset));
    }
public:
    struct Test {int base, previous, origin;};
    using Tests=std::array<std::vector<Test>,22>;

    static std::vector<int> read_active_masks(int n,const char* path) {
        std::ifstream in(path);
        const int full=(1<<n)-1,h=n/2;
        std::vector<unsigned char> seen(full+1),live(full+1);
        int m,mirror,steps,skip;
        while (in>>m>>mirror>>steps) {
            if(m<0 || m>full || __builtin_popcount(unsigned(m))!=h || seen[m]++ || (steps&m) || (steps&~full))
                throw std::runtime_error("Invalid lower graph");
            for (int i=0;i<h;++i) if(!(in>>skip)) throw std::runtime_error("Incomplete endpoints");
            live[m]=steps!=0;
        }
        if(!in.eof())throw std::runtime_error("Unreadable lower graph");
        std::vector<int> accepted;
        for (int x=0;x<=full;++x) if(live[x]) {
            int reverse=0;
            for (int y=x;y;y&=y-1) reverse|=1<<((h-1-__builtin_ctz(unsigned(y))+n)%n);
            if(live[reverse])accepted.push_back(x);
        }
        return accepted;
    }

    RankTurnMasks(int size,const std::vector<int>& masks):
        n(size),half(n/2),full((1<<n)-1),allowed(full+1),toggles(full+1) {
        for (int m:masks) {
            if (m<0 || m>full || __builtin_popcount(unsigned(m))!=half || allowed[m])
                throw std::invalid_argument("Invalid lower-budget mask");
            allowed[m]=1;
            for (int x=0;x<n;++x) toggles[m^(1<<x)]|=1<<x;
        }
    }
    Tests prepare(int red,const std::vector<int>& ranks) const {
        Tests tests;
        int known=0;
        for (int r:ranks) {
            if (r<0 || r>=n || (known&(1<<r))) throw std::invalid_argument("Invalid named rank");
            known|=1<<r;
        }
        for (int o=0;o<n;++o) {
            int arc=rotate((1<<half)-1,o);
            std::set<int> sources;
            for (int start=0;start<n;++start) for (int dir:{-1,1}) {
                int source=arc;
                for (int j=0;j<4;++j) if (arc&(1<<((start+j)%n))) {
                    source^=1<<((start+j)%n);
                    source^=1<<((start+(j+4+dir)%4)%n);
                }
                sources.insert(source);
            }
            for (int a:sources) {
                int best=22,chosen=0,prev=0;
                for (int base=0;base<4;++base) {
                    int start=(base&1?red:0)|(base&2?full^red:0);
                    int diff=start^a, subset=0;
                    if (diff&~known) continue;
                    for (int j=0;j<int(ranks.size());++j)
                        if (diff&(1<<ranks[j])) subset|=1<<j;
                    int last=subset?32-__builtin_clz(unsigned(subset)):0;
                    if (last<best || (last==best && __builtin_popcount(unsigned(subset))<__builtin_popcount(unsigned(prev)))) {
                        best=last;chosen=base;prev=subset;
                    }
                }
                if (best<=int(ranks.size()))
                    tests[best].push_back({chosen,best?prev^(1<<(best-1)):0,o});
            }
        }
        return tests;
    }
    template<class Images>
    int forbidden(const std::vector<Test>& tests,int root,int depth,const Images& images) const {
        int permit=full;
        for (const auto& t:tests) {
            int target=(t.base&1?root:0)|(t.base&2?full^root:0);
            for (int p=t.previous;p;p&=p-1) target^=1<<images[__builtin_ctz(unsigned(p))];
            int relative=rotate(target,t.origin?n-t.origin:0);
            if (!depth) {
                if (!allowed[relative]) return full;
            } else {
                permit&=rotate(toggles[relative],t.origin);
                if (!permit) return full;
            }
        }
        return full^permit;
    }
};
