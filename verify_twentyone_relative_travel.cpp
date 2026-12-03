// Enumerate indecomposable long intervals at a prescribed total rightward travel.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
#ifdef RELATIVE_TRAVEL_CIRCLE_SIZE
constexpr int n = RELATIVE_TRAVEL_CIRCLE_SIZE;
#else
constexpr int n = 21;
#endif
static_assert(n>=5 && n<=21 && n%2==1);
constexpr unsigned full = (1u<<n)-1;
using Board = std::array<int,n>;
using Tally = std::array<std::uint64_t,7>;

bool contiguous[1u<<n];
bool common_interval(const Board& p) {
    unsigned mask = 0;
    for (int i=0;i<8;++i) mask |= 1u<<p[i];
    for (int i=0;i<n;++i) {
        unsigned nine = mask | (1u<<p[(i+8)%n]);
        if (contiguous[mask] || contiguous[nine] || contiguous[nine | (1u<<p[(i+9)%n])])
            return true;
        mask = nine ^ (1u<<p[i]);
    }
    return false;
}

struct Enumeration {
    int minimum, maximum, length;
    std::ostream& boards;
    Board p{};
    std::array<Tally,21> totals{};
    void account(int area, int moved) {
        if (area<minimum) return;
        auto& row = totals[area];
        if (moved<=9) { ++row[0]; return; }
        unsigned seen = 0;
        int inv = 0;
        bool involution = true;
        for (int i=0;i<n;++i) {
            inv += __builtin_popcount(seen>>(p[i]+1));
            seen |= 1u<<p[i];
            involution = involution && p[p[i]]==i;
        }
        if (seen!=full) throw std::logic_error("Incomplete permutation");
        if (inv<=18) { ++row[1]; return; }
        if (involution) { ++row[2]; return; }
        int longest=1, run=1;
        for (int i=1;i<n+4;++i) {
            run = p[i%n]==(p[(i-1)%n]+1)%n ? run+1 : 1;
            longest=std::max(longest,run);
        }
        if (longest>=((inv&1)?5:4)) { ++row[3]; return; }
        if (common_interval(p)) { ++row[4]; return; }
        Board invp{},reverse{},inverse_reverse{};
        for (int i=0;i<n;++i) invp[p[i]]=i;
        for (int i=0;i<n;++i) {
            int j=(length-1-i+n)%n;
            reverse[i]=(length-1-p[j]+n)%n;
            inverse_reverse[i]=(length-1-invp[j]+n)%n;
        }
        if (p>invp || p>reverse || p>inverse_reverse) { ++row[5]; return; }
        ++row[6];
        boards<<area;
        for (int x:p) boards<<' '<<x;
        boards<<'\n';
    }

    void visit(int i, unsigned rows, unsigned cols, int area, int moved) {
        const int h = __builtin_popcount(rows);
        if (i==n) {
            if (rows || cols) throw std::logic_error("Incomplete matching");
            account(area,moved);
            return;
        }
        const int end = i<length ? length-1 : n-1;
        auto possible = [&](int next) {
            if (next<0 || next>end-i || (i<length-1 && !next)) return false;
            const int obligatory = std::max(length-2-i,0);
            return area+next+obligatory<=maximum;
        };
        unsigned here = 1u<<i;
        if (possible(h)) {
            p[i]=i;
            visit(i+1,rows,cols,area+h,moved);
            for (unsigned r=rows;r;r&=r-1) {
                unsigned bit=r&-r;
                p[__builtin_ctz(bit)]=i;
                visit(i+1,(rows^bit)|here,cols,area+h,moved+1);
            }
            for (unsigned c=cols;c;c&=c-1) {
                unsigned bit=c&-c;
                p[i]=__builtin_ctz(bit);
                visit(i+1,rows,(cols^bit)|here,area+h,moved+1);
            }
        }
        if (possible(h+1)) visit(i+1,rows|here,cols|here,area+h+1,moved+1);
        if (h && possible(h-1)) {
            for (unsigned c=cols;c;c&=c-1) {
                unsigned cb=c&-c;
                for (unsigned r=rows;r;r&=r-1) {
                    unsigned rb=r&-r;
                    p[__builtin_ctz(rb)]=i;
                    p[i]=__builtin_ctz(cb);
                    visit(i+1,rows^rb,cols^cb,area+h-1,moved+1);
                }
            }
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]);
    if (lo<0 || hi<lo || hi>17) return 2;
    std::ofstream out(argv[3]);
    if (!out) return 2;
    for (unsigned m=1;m<full;++m)
        contiguous[m]=__builtin_popcount(m^(((m<<1)&full)|(m>>(n-1))))==2;
    int first=n==21?14:1;
    for (int length=first;length<=std::min(n,hi+1);++length) {
        Enumeration e{lo,hi,length,out};
        e.visit(0,0,0,0,0);
        for (int a=lo;a<=hi;++a) {
            std::cout<<"Area "<<a<<" length "<<length;
            for (auto v:e.totals[a]) std::cout<<' '<<v;
            std::cout<<std::endl;
        }
    }
    return out ? 0 : 2;
}
