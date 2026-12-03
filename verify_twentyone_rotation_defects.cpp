// Check every target rotation of a relative order at a fixed low defect.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include "twentyone_signed_window_screen.hpp"

namespace relative_21 {
#define WRAPPED4_HIGH_LAYER_LIBRARY
#include "verify_twentyone_high_layers.cpp"
}

bool covered_sharp_board(const int*,int);

namespace {
using relative_21::Board;
constexpr int sites=21;

struct Counts {
    std::uint64_t tested=0, by_layer=0, by_run=0, by_neighbor=0, by_travel=0, by_window=0, charts=0, missed=0;
};

int agreeing_length(int mask) {
    int longest=0, current=0;
    for(int i=0;i<2*sites;++i) {
        current=(mask&(1<<(i%sites))) ? 0 : current+1;
        longest=std::max(longest,current);
    }
    return longest;
}

bool consistently_oriented(const std::vector<int>& p,int q) {
    int cycles=0,seen=0;
    bool forward=true,backward=true;
    for (int start=0;start<int(p.size());++start) if (!(seen&(1<<start))) {
        int descents=0,ascents=0,i=start;
        do {
            seen|=1<<i;
            descents+=p[i]<i;
            ascents+=p[i]>i;
            i=p[i];
        } while (i!=start);
        ++cycles;
        forward&=descents==1;
        backward&=ascents==1;
    }
    // On these fixed-free cyclically oriented blocks the sum of their separate
    // defects is m-cycles. Any crossing between two blocks raises the total.
    return (forward || backward) && q==int(p.size())-cycles;
}

std::vector<std::vector<int>> winding_two_cores(int m,int q) {
    int breaks=q-m+4;
    if (breaks<3 || breaks>m || breaks%2==0) throw std::runtime_error("Invalid cycle breaks");
    std::vector<std::vector<int>> orders;
    for (int mask=0;mask<(1<<m);++mask) if (__builtin_popcount(unsigned(mask))==breaks) {
        std::vector<int> ends,p(m),inverse(m);
        for (int i=0;i<m;++i) {
            p[i]=(i+1)%m;
            if (mask&(1<<i)) ends.push_back(i);
        }
        for (int j=0;j<breaks;++j) p[ends[j]]=(ends[(j+1)%breaks]+1)%m;
        int actual=0,wraps=0;
        for (int i=0;i<m;++i) {
            inverse[p[i]]=i;
            actual+=std::abs(i-p[i]);
            wraps+=p[i]<i;
            for (int j=0;j<i;++j) actual-=p[j]>p[i];
        }
        if (actual!=q || wraps!=2) throw std::runtime_error("Incorrect winding-two core");
        orders.push_back(std::move(p));
        orders.push_back(std::move(inverse));
    }
    return orders;
}

std::vector<std::vector<int>> two_block_cores(int m,int q) {
    if (q!=m-2) throw std::runtime_error("Two moving blocks require defect m-2");
    std::vector<std::vector<int>> orders;
    for (int size=3;size<=m-2;++size) {
        std::vector<int> next(m);
        for (int i=0;i<m;++i) next[i]=i+1;
        next[size-1]=0;
        next[m-1]=size;
        for (int a=0;a<size;++a) for (int b=a+1;b<size;++b) for (int c=b+1;c<size;++c) {
            std::vector<int> core=next;
            core[a]=next[b];
            core[b]=next[c];
            core[c]=next[a];
            for (int s=0;s<m;++s) {
                std::vector<int> p(m),inverse(m);
                for (int i=0;i<m;++i) {
                    int tail=(i+s)%m,head=(core[i]+s)%m;
                    p[tail]=head;
                    inverse[head]=tail;
                }
                orders.push_back(std::move(p));
                orders.push_back(std::move(inverse));
            }
        }
    }
    return orders;
}

bool has_central_common_interval(const Board& p) {
    static const auto consecutive=[] {
        std::vector<unsigned char> flags(1<<sites);
        for (int i=0;i<sites;++i) {
            int mask=0;
            for (int j=0;j<10;++j) {
                mask|=1<<((i+j)%sites);
                if (j>=7) flags[mask]=1;
            }
        }
        return flags;
    }();
    int mask=0;
    for (int j=0;j<7;++j) mask|=1<<p[j];
    for (int i=0;i<sites;++i) {
        mask|=1<<p[(i+7)%sites];
        int nine=mask|(1<<p[(i+8)%sites]);
        if (consecutive[mask] || consecutive[nine] || consecutive[nine|(1<<p[(i+9)%sites])]) return true;
        mask^=1<<p[i];
    }
    return false;
}

void verify(int q,int moved,int part,int parts,const SignedWindowScreen& screen,const std::string& mode) {
    const int sign=q%2, cap=38-sign;
    constexpr int required[2][11]={{3,3,3,3,3,3,4,4,5,5,5},{3,3,3,3,3,3,4,5,6,6,7}};
    auto orders=mode=="--two-runs"?winding_two_cores(moved,q):
                (mode=="--two-blocks" || mode=="--geometric-blocks")?two_block_cores(moved,q):relative_21::cores(moved,q);
    if (mode=="--oriented")
        orders.erase(std::remove_if(orders.begin(),orders.end(),
                     [&](const auto& order) {return !consistently_oriented(order,q);}),orders.end());
    if (mode=="--one-crossing")
        orders.erase(std::remove_if(orders.begin(),orders.end(),[&](const auto& order) {
            int excedances=0;
            for (int i=0;i<moved;++i) excedances+=order[i]>i;
            return q-excedances!=1 && q-(moved-excedances)!=1;
        }),orders.end());
    std::array<Counts,11> counts{};
    int supports=0;
    for(int mask=0;mask<(1<<sites);++mask) {
        if(__builtin_popcount(unsigned(mask))!=moved || !relative_21::first_support(mask)) continue;
        if((supports++)%parts!=part) continue;
        int fixed_run=agreeing_length(mask);
        std::vector<int> widths,points;
        for(int b=0;b<=10;++b) {
            counts[b].tested+=orders.size();
            if(b*(sites-b)-q>=100) counts[b].by_layer+=orders.size();
            else if(fixed_run>=required[sign][b]) counts[b].by_run+=orders.size();
            else widths.push_back(b);
        }
        if(widths.empty()) continue;
        for(int i=0;i<sites;++i) if(mask&(1<<i)) points.push_back(i);
        Board relative;
        std::iota(relative.begin(),relative.end(),0);
        for(const auto& order:orders) {
            for(int i=0;i<moved;++i) relative[points[i]]=points[order[i]];
            if (mode=="--geometric-blocks" && has_central_common_interval(relative)) {
                for (int b:widths) ++counts[b].by_window;
                continue;
            }
            int runs=0;
            for(int i=0;i<sites;++i) runs+=relative[(i+1)%sites]!=(relative[i]+1)%sites;
            if(runs<=12-sign) {
                for(int b:widths) ++counts[b].by_run;
                continue;
            }
            // At defect eight any strict decrease reaches an odd order of defect at most seven.
            if(q==8 && (relative_21::has_defect_decreasing_turn(relative) ||
                        relative_21::has_defect_decreasing_turn(relative_21::inverse_of(relative)))) {
                for(int b:widths) ++counts[b].by_neighbor;
                continue;
            }
            for(int b:widths) {
                auto& row=counts[b];
                Board p;
                int travel=0;
                for(int i=0;i<sites;++i) {
                    p[i]=(relative[i]+b)%sites;
                    int diff=std::abs(p[i]-i);
                    travel+=std::min(diff,sites-diff);
                }
                if(travel<(sign?124:135) || travel>(sign?183:179)) { ++row.by_travel; continue; }
                if(!screen.all(p) || !screen.all(relative_21::inverse_of(p))) { ++row.by_window; continue; }
                ++row.charts;
                if(!covered_sharp_board(p.data(),cap)) {
                    ++row.missed;
                    std::cout<<"Open";
                    for(int x:p) std::cout<<' '<<x;
                    std::cout<<std::endl;
                }
            }
        }
    }
    for(int b=0;b<=10;++b) {
        const auto& r=counts[b];
        if(r.tested!=r.by_layer+r.by_run+r.by_neighbor+r.by_travel+r.by_window+r.charts)
            throw std::runtime_error("Incomplete census");
        std::cout<<"Defect "<<q<<" support "<<moved<<" shift "<<b<<" orders "<<orders.size()
                 <<" bracelets "<<supports<<" tests "<<r.tested<<" layers "<<r.by_layer<<" runs "<<r.by_run
                 <<" neighbors "<<r.by_neighbor<<" travel "<<r.by_travel
                 <<" windows "<<r.by_window<<" charts "<<r.charts<<" open "<<r.missed<<std::endl;
        if(r.missed) throw std::runtime_error("A physical chart remains open");
    }
}
}

int main(int argc,char** argv) {
    if (argc==5 && std::string(argv[2])=="--cycle-batch") {
        int moved=std::stoi(argv[3]),break_limit=std::stoi(argv[4]);
        if (moved<10 || moved>sites || break_limit<3) return 2;
        SignedWindowScreen screen(argv[1],38-(moved-1)%2);
        for (int r=3;r<=std::min(break_limit,moved);r+=2) {
            int q=moved+r-4,neighbor=sites-moved+r-1;
            if (std::min(q,neighbor)>8) verify(q,moved,0,1,screen,"--two-runs");
        }
        return 0;
    }
    if(argc!=6 && argc!=7) return 2;
    std::string mode=argc==7?argv[6]:"";
    if (argc==7 && mode!="--oriented" && mode!="--two-runs" && mode!="--one-crossing" &&
        mode!="--two-blocks" && mode!="--geometric-blocks") return 2;
    int q=std::stoi(argv[2]), m=std::stoi(argv[3]), part=std::stoi(argv[4]), parts=std::stoi(argv[5]);
    if(q<6 || (q>11 && mode!="--two-runs" && mode!="--two-blocks" && mode!="--geometric-blocks") ||
       m<10 || m>sites || m>=2*q || parts<1 || part<0 || part>=parts) return 2;
    SignedWindowScreen screen(argv[1],38-q%2);
    verify(q,m,part,parts,screen,mode);
    return 0;
}
