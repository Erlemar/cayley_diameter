// Exact two-sign census for intersections of circular-footrule balls about rotations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Counts=std::array<std::uint64_t,2>;
int distance(int a,int b,int n) {
    int d=std::abs(a-b);
    return std::min(d,n-d);
}

class Census {
    int n,radius;
    unsigned full;
    std::vector<int> phases;
    std::vector<std::array<signed char,3>> lower;
    std::vector<unsigned char> status;
    using Layer=std::unordered_map<std::uint64_t,Counts>;

    bool available(unsigned mask,int rows) {
        if (status[mask]) return status[mask]==1;
        for (unsigned t=0;t<phases.size();++t) {
            // The unassigned sites have the opposite net supply on each arc.
            // Both halves therefore have this same minimum transportation cost.
            int path[21]{},current=0;
            for(int j=0;j<n;++j) {
                int i=(j-phases[t]+n)%n;
                current+=(i<rows)-int((mask>>j)&1u);
                path[j]=current;
            }
            if(current) throw std::logic_error("Unbalanced transport counts");
            std::nth_element(path,path+n/2,path+n);
            int mid=path[n/2],cost=0;
            for(int j=0;j<n;++j) cost+=std::abs(path[j]-mid);
            if(2*cost>radius) {status[mask]=2;return false;}
            lower[mask][t]=static_cast<signed char>(cost);
        }
        status[mask]=1;
        return true;
    }
    static void add(std::uint64_t& a,std::uint64_t b) {
        if(a>std::numeric_limits<std::uint64_t>::max()-b) throw std::overflow_error("Count overflow");
        a+=b;
    }
public:
    Census(int sites,int r,std::vector<int> centers):n(sites),radius(r),full((1u<<sites)-1),
        phases(std::move(centers)),lower(full+1),status(full+1) {}
    Counts run() {
        Layer layer,next;
        layer[0]={1,0};
        for (int i=0;i<n;++i) {
            next.clear();
            for(const auto& [key,counts]:layer) {
                unsigned mask=unsigned(key>>18);
                int cost[3]={int(key&63),int((key>>6)&63),int((key>>12)&63)};
                for(unsigned free=full^mask;free;free&=free-1) {
                    unsigned bit=free&-free,larger=mask|bit;
                    if(!available(larger,i+1)) continue;
                    int j=__builtin_ctz(bit);
                    unsigned signature=0;
                    bool fits=true;
                    for(unsigned t=0;t<phases.size();++t) {
                        int c=cost[t]+distance((i+phases[t])%n,j,n);
                        if(c+lower[larger][t]>radius) {fits=false;break;}
                        signature|=unsigned(c)<<(6*t);
                    }
                    if(!fits) continue;
                    int parity=__builtin_popcount(mask>>(j+1))&1;
                    auto& dst=next[(std::uint64_t(larger)<<18)|signature];
                    add(dst[parity],counts[0]);
                    add(dst[1-parity],counts[1]);
                }
            }
            layer.swap(next);
        }
        Counts result{};
        for(const auto& [key,counts]:layer) {
            if((key>>18)!=full) throw std::logic_error("Incomplete permutation");
            add(result[0],counts[0]);
            add(result[1],counts[1]);
        }
        return result;
    }
};
}
int main(int argc,char** argv) {
    if(argc!=4) return 2;
    int n=std::stoi(argv[1]),radius=std::stoi(argv[2]);
    if(n<5 || n>21 || n%2==0 || radius<0 || radius>63) return 2;
    std::string code=argv[3];
    if(code!="0" && code!="01" && code!="02" && code!="012") return 2;
    std::vector<int> phases;
    for(char c:code) phases.push_back(c-'0');
    auto c=Census(n,radius,phases).run();
    std::cout<<"Circle "<<n<<' '<<radius<<' '<<code<<' '<<c[0]<<' '<<c[1]<<std::endl;
}
