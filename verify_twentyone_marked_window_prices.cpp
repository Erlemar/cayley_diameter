// Tabulate the four named endpoints of the authenticated 10+11 physical chart.
#include "uniform_bridge_prices.hpp"
#include <fstream>
#include <limits>

namespace {
constexpr int n=21, K=1<<n, full=K-1, h=10, blue=11;
int rot(int m) { return (m>>1)|((m&1)<<(n-1)); }
#include "w4variedchart.hpp"

using Digits=std::array<std::uint16_t,h*h*blue>;
constexpr int index_of(int a,int b,int z) { return (a*h+b)*blue+z; }
constexpr int blue_bits=(1<<blue)-1;
struct Prices {
    JointChart chart;
    std::vector<Digits> by_distance;
    std::vector<bool> informative;

    Prices(int cap, int alternatives) : chart(h,cap) {
        chart.alternatives(alternatives);
        int greatest=0;
        for (int v:chart.distance) if (v!=255) greatest=std::max(greatest,v);
        by_distance.resize((greatest+1)*n);
        informative.resize(by_distance.size());
        for (int d=0;d<=greatest;++d) for (int e=0;e<n;++e) {
            auto &row=by_distance[d*n+e];
            for (int l=0;l<h;++l) for (int r=0;r<h;++r) if (l!=r)
                for (int z=0;z<blue;++z) for (int c=0;c<blue;++c) if (c!=z) {
                    int price=chart.H[chart.group(l,r,c,z)][((cap+d)%2)*n+e];
                    if (!price) throw std::runtime_error("missing four-mark price");
                    if (d+price>cap) row[index_of(l,r,z)]|=1<<c;
                    else informative[d*n+e]=true;
                }
        }
    }

    Digits tabulate(int mask, bool control) const {
        std::array<int,h> red{};
        std::array<int,blue> other{};
        int red_count=0,blue_count=0;
        for (int site=0;site<n;++site) {
            if (mask&(1<<site)) red[red_count++]=site;
            else other[blue_count++]=site;
        }
        if (red_count!=h || blue_count!=blue) throw std::runtime_error("invalid physical mask");
        Digits result{};
        for (int a=0;a<h;++a) for (int b=0;b<h;++b) if (a!=b)
            for (int z=0;z<blue;++z) result[index_of(a,b,z)]=blue_bits^(1<<z);
        int shifted=mask;
        for (int t=0;t<n;++t,shifted=rot(shifted)) {
            int key=chart.distance[shifted]*n+(n-t)%n;
            if (!informative[key]) continue;
            const auto &allowed=by_distance[key];
            for (std::size_t k=0;k<=chart.alternate.size();++k) {
                const auto &s=k?chart.alternate[k-1][shifted]:chart.slot[shifted];
                std::array<int,h> red_id{};
                std::array<int,blue> blue_id{}, original{};
                for (int a=0;a<h;++a) red_id[a]=s[(red[a]+n-t)%n];
                for (int z=0;z<blue;++z) {
                    blue_id[z]=s[(other[z]+n-t)%n]-h;
                    original.at(blue_id[z])=1<<z;
                }
                std::array<std::uint16_t,1<<blue> preimage{};
                for (int v=1;v<=blue_bits;++v)
                    preimage[v]=preimage[v&(v-1)]|original[__builtin_ctz(unsigned(v))];
                for (int a=0;a<h;++a) for (int b=0;b<h;++b) if (a!=b) {
                    const auto *p=allowed.data()+index_of(red_id[a],red_id[b],0);
                    auto *out=result.data()+index_of(a,b,0);
                    for (int z=0;z<blue;++z) out[z]&=preimage[p[blue_id[z]]];
                }
            }
        }
        if (control) for (int a=0;a<h;++a) for (int z=0;z<blue;++z) {
            int b=(a+1+(mask+z)%(h-1))%h, c=(z+1+(mask+a)%(blue-1))%blue;
            bool actual=(result[index_of(a,b,z)]&(1<<c))!=0;
            if (actual!=chart.escapes(mask,red[a],red[b],other[c],other[z]))
                throw std::runtime_error("literal four-mark control failed");
        }
        return result;
    }
};
}

int main(int argc,char **argv) {
    if (argc!=4 && argc!=5) return 2;
    int cap=std::stoi(argv[1]), alternatives=argc==5?std::stoi(argv[4]):2;
    if (cap<36 || cap>38 || alternatives<0) return 2;
    Prices prices(cap,alternatives);
    std::ifstream graph(argv[2]);
    std::ofstream out(argv[3],std::ios::binary);
    std::uint32_t header[2]={0x57344d4b,n};
    out.write(reinterpret_cast<const char*>(header),sizeof header);
    int m,mirror,steps,live=0,controls=0;
    std::uint64_t allowed=0;
    while (graph>>m>>mirror>>steps) {
        int end;
        for (int k=0;k<h;++k) if (!(graph>>end)) return 1;
        if (!steps) continue;
        bool control=(live++%647)==0;
        auto row=prices.tabulate(m,control);
        if (control) controls+=h*blue;
        for (int v:row) allowed+=__builtin_popcount(unsigned(v));
        std::uint32_t mask=m;
        out.write(reinterpret_cast<const char*>(&mask),sizeof mask);
        out.write(reinterpret_cast<const char*>(row.data()),sizeof row);
    }
    if (!graph.eof() || !out) return 1;
    std::cout<<"Four-mark masks "<<live<<" admissible ordered quadruples "<<allowed
             <<" literal checks "<<controls<<'\n';
}
