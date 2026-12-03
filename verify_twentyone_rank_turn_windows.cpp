// Apply the lower signed cap to every rank-turn neighbor of a marked half-circle window.
#include "twentyone_neighbor_masks.hpp"
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>

namespace {
int population(int x) {return __builtin_popcount(unsigned(x));}
int rotate(int m,int t,int n) {
    t=(t%n+n)%n;
    return t ? ((m&((1<<(n-t))-1))<<t)|(m>>(n-t)) : m;
}
int image(int m,const std::vector<int>& p) {
    int result=0;
    for (int j=m;j;j&=j-1) result|=1<<p[__builtin_ctz(unsigned(j))];
    return result;
}

struct Criterion {int base,toggled,origin;};
struct BoundaryFilter {
    int n,h,full,red;
    std::vector<unsigned char> allowed;
    std::array<std::vector<Criterion>,3> criteria;
    BoundaryFilter(int size,const std::vector<int>& masks):
        n(size),h(n/2),full((1<<n)-1),red((1<<h)-1),allowed(full+1) {
        for(int m:masks)allowed[m]=1;
        RankTurnMasks neighbors(n,masks);
        auto tests=neighbors.prepare(red,{0,h-1,h,n-1});
        for(int d=0;d<=4;++d)for(const auto& t:tests[d]) {
            int toggled=t.previous|(d?1<<(d-1):0);
            if((toggled&3)==3)throw std::logic_error("A four-mark test depends on both red pins");
            criteria[toggled&3].push_back({t.base,toggled,t.origin});
        }
    }
    bool passes(int group,int m,int r,int c,int z) const {
        for(const auto& t:criteria[group]) {
            int target=(t.base&1?m:0)|(t.base&2?full^m:0);
            if(t.toggled&3)target^=1<<r;
            if(t.toggled&4)target^=1<<c;
            if(t.toggled&8)target^=1<<z;
            if(!allowed[rotate(target,-t.origin,n)])return false;
        }
        return true;
    }
    void filter(int m,std::vector<std::uint16_t>& rows) const {
        std::vector<int> in,out;
        for(int j=0;j<n;++j)((m&(1<<j))?in:out).push_back(j);
        for(int z=0;z<=h;++z) {
            std::array<std::uint16_t,11> as{},bs{};
            for(int c=0;c<=h;++c)if(c!=z && passes(0,m,0,out[c],out[z])) {
                for(int i=0;i<h;++i) {
                    if(passes(1,m,in[i],out[c],out[z]))as[i]|=1<<c;
                    if(passes(2,m,in[i],out[c],out[z]))bs[i]|=1<<c;
                }
            }
            for(int a=0;a<h;++a)for(int b=0;b<h;++b)rows[(a*h+b)*(h+1)+z]&=as[a]&bs[b];
        }
    }
};

// Independent literal oracle: explicitly twist the ranks and look at each possible completion.
void controls() {
    constexpr int n=7,h=3,full=127,red=7;
    const std::vector<int> pins{0,h-1,h,n-1};
    std::vector<int> masks;
    for(int m=0;m<=full;++m)if(population(m)==h && ((m*43)%19>=4))masks.push_back(m);
    RankTurnMasks neighbor(n,masks);
    std::array<std::vector<std::pair<int,int>>,n> arcs;
    for(int o=0;o<n;++o) {
        int interval=rotate(red,o,n);
        std::set<int> changed;
        for(int s=0;s<n;++s)for(int sign:{-1,1}) {
            std::vector<int> p(n);std::iota(p.begin(),p.end(),0);
            for(int j=0;j<4;++j)p[(s+j)%n]=(s+(j+sign+4)%4)%n;
            changed.insert(image(interval,p));
        }
        for(int a:changed)arcs[o].emplace_back(a,o);
    }
    std::vector<std::vector<int>> orders{pins,{6,2,5,1},{3,0,4,1,6,2,5}};
    std::uint64_t checks=0;
    for(const auto& rs:orders) {
        auto tests=neighbor.prepare(red,rs);
        std::vector<int> p(n);std::iota(p.begin(),p.end(),0);
        do {
            const int root=image(red,p);
            bool accepted=true;
            std::array<int,n> sites{};
            int known=0;
            for(int d=0;d<=int(rs.size());++d) {
                int banned=neighbor.forbidden(tests[d],root,d,sites);
                if(d) {sites[d-1]=p[rs[d-1]];known|=1<<rs[d-1];}
                accepted=accepted && (d ? !(banned&(1<<sites[d-1])) : !banned);
                bool direct=true;
                for(const auto& row:arcs)for(auto [a,o]:row) {
                    // A source set has fixed image iff both unnamed color classes lie on one side.
                    int loose_red=red&~known,loose_blue=(full^red)&~known;
                    if((a&loose_red) && ((full^a)&loose_red))continue;
                    if((a&loose_blue) && ((full^a)&loose_blue))continue;
                    int v=rotate(image(a,p),-o,n);
                    if(!std::binary_search(masks.begin(),masks.end(),v))direct=false;
                }
                if(accepted!=direct)throw std::logic_error("Literal rank turn disagrees with the prefix test");
                ++checks;
            }
        } while(std::next_permutation(p.begin(),p.end()));
    }
    // At nine sites the boundary layout has the same separated pin pattern as at 21.
    constexpr int m=9,k=4;std::vector<int> allowed;
    for(int z=0;z<(1<<m);++z)if(population(z)==k && (z*37)%23>=5)allowed.push_back(z);
    BoundaryFilter f(m,allowed);RankTurnMasks literal(m,allowed);
    auto tests=literal.prepare(15,{0,3,4,8});
    std::uint64_t quads=0;
    for(int u=0;u<(1<<m);++u)if(population(u)==k) {
        std::vector<int> ins,outs;for(int j=0;j<m;++j)((u&(1<<j))?ins:outs).push_back(j);
        std::vector<std::uint16_t> rows(k*k*(k+1),(1<<(k+1))-1);f.filter(u,rows);
        for(int a=0;a<k;++a)for(int b=0;b<k;++b)if(a!=b)
        for(int c=0;c<=k;++c)for(int z=0;z<=k;++z)if(c!=z) {
            std::array<int,4> vals{ins[a],ins[b],outs[c],outs[z]};
            bool pass=!literal.forbidden(tests[0],u,0,vals);
            for(int d=1;d<=4;++d)
                pass=pass && !(literal.forbidden(tests[d],u,d,vals)&(1<<vals[d-1]));
            if(pass!=bool(rows[(a*k+b)*(k+1)+z]&(1<<c)))throw std::logic_error("Factored boundary disagrees");
            ++quads;
        }
    }
    std::cout<<"Literal seven-site prefix checks "<<checks<<"; nine-site boundary records "<<quads<<std::endl;
}

void scan(const char* low,const char* upper,const char* output) {
    auto masks=RankTurnMasks::read_active_masks(21,low);
    BoundaryFilter filter(21,masks);
    std::ifstream in(upper,std::ios::binary);
    std::ofstream out(output,std::ios::binary);
    if(!in || !out)throw std::runtime_error("Cannot open the input or output relation");
    std::uint32_t header[2],m;
    if(!in.read((char*)header,8) || header[0]!=0x57344d4b || header[1]!=21)throw std::runtime_error("Invalid mark header");
    out.write((const char*)header,8);
    std::vector<unsigned char> seen(1<<21);
    std::vector<std::uint16_t> data(1100);
    std::uint64_t before=0,after=0,nonempty=0,previous=0,records=0;
    while(in.read((char*)&m,4)) {
        if(m>=seen.size() || seen[m]++ || population(m)!=10 || !in.read((char*)data.data(),2200))
            throw std::runtime_error("Incomplete or repeated marked row");
        auto count=[&](){unsigned v=0;for(auto row:data)v+=population(row);return v;};
        int old=count();filter.filter(m,data);int now=count();
        previous+=old>0;nonempty+=now>0;before+=old;after+=now;++records;
        out.write((const char*)&m,4);out.write((const char*)data.data(),2200);
    }
    if(!in.eof() || in.gcount() || !out)throw std::runtime_error("Incomplete relation");
    std::cout<<"Lower masks "<<masks.size()<<" boundary conditions "<<filter.criteria[0].size()+filter.criteria[1].size()+filter.criteria[2].size()
             <<" records "<<records<<" nonempty "<<previous<<' '<<nonempty<<" tuples "<<before<<' '<<after<<std::endl;
}
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--controls") {controls();return 0;}
    if(argc==5 && std::string(argv[1])=="--filter") {scan(argv[2],argv[3],argv[4]);return 0;}
    return 2;
}
