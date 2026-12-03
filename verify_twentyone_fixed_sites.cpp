// Test every position of a prescribed number of fixed labels on 21 sites.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"
#define WRAPPED4_HALF_WALK_LIBRARY
#include "verify_odd_half_walks.cpp"

namespace fixed_sites {
using Prices = std::array<short_intervals::Prices,2>;
constexpr int size = 21, all_sites = (1<<size)-1, half = 1023;
int rotate(int m,int j) { return odd_half::rotate(m,j,size); }
int reflect(int m) {
    int result = 0;
    for (int i=0; i<size; ++i) if (m & (1<<i)) result |= 1<<((size-i)%size);
    return result;
}

struct Counts {
    std::uint64_t fixed_sets=0, orbits=0, closed=0, nine=0, parity=0, inverse=0;
    std::uint64_t direct=0, preliminary=0, missed=0;
};

class Check {
    int cap, root=0;
    unsigned stamp=0;
    const Prices& prices;
    const Charts& charts;
    odd_half::Graph graph;
    std::array<int,size> origins{}, relative_fixed{};
    std::array<std::vector<unsigned>,size+1> returns;
    std::array<std::vector<int>,size+1> active;
    Board position{};
    std::array<int,2> max_staying{};

    bool allowed(int time,int vertex,int e) const {
        // The omitted rank is -1 in these coordinates. Its image tests
        // equality even at sites outside the prescribed fixed set.
        int f = relative_fixed[time];
        bool fixed_rank = (f & (1<<20)) != 0;
        return fixed_rank == (e==(1<<20)) && !((graph.masks[vertex]^half)&f);
    }
    bool chart(const Board& x, int budget) const {
        return charts.alternative(x,budget,false) || charts.alternative(inverse_board(x),budget,false);
    }
    void terminal(int sign) {
        ++count.closed;
        if ((count.closed-1)%1024==0) {
            int used=0, fixed=0;
            for (int i=0; i<size; ++i) {
                used |= 1<<position[i];
                if (position[i]==i) fixed |= 1<<i;
            }
            require(used==all_sites && fixed==relative_fixed[0],
                    "Closed walk reconstructed the wrong fixed set");
            std::vector<int> labels(position.begin(),position.end());
            require(odd_half::sign_of(labels)==sign,"Closed walk reconstructed the wrong sign");
        }
        if (certified_interval_mask(prices,position,cap,size,false)) return;
        ++count.nine;
        if ((sign<0) != bool(cap&1)) return;
        ++count.parity;
        auto inv=inverse_board(position);
        if (certified_interval_mask(prices,inv,cap)) return;
        ++count.inverse;
        if (chart(position,cap)) { ++count.direct; return; }
        for (const Board& base : {position,inv}) for (int j=0; j<size; ++j) for (int d : {1,3}) {
            if (chart(move(base,j,d),cap-1)) { ++count.preliminary; return; }
        }
        ++count.missed;
    }
    void visit(int t,int v,int sign) {
        if (t==size) {
            require(v==root,"Fixed-site path failed to close");
            terminal(sign);
            return;
        }
        for (auto step : graph.forward[v]) {
            if (returns[t+1][step.next]!=stamp || !allowed(t,v,step.omitted)) continue;
            int e=__builtin_ctz(unsigned(step.omitted));
            position[(origins[t]+20)%size]=(origins[t]+e)%size;
            visit(t+1,step.next,sign*step.sign);
        }
    }
    void check_set(int f) {
        int best=f, least=int(graph.masks.size())+1;
        for (int j=0; j<size; ++j) {
            int q=rotate(f,j), possible=0;
            for (int m : graph.masks) possible += !((m^half)&q);
            if (possible<least) { least=possible; best=q; }
        }
        for (int j=0; j<size; ++j) relative_fixed[j]=rotate(best,origins[j]);
        for (root=0; root<int(graph.masks.size()); ++root) {
            if ((graph.masks[root]^half)&best) continue;
            ++stamp;
            active[size]={root};
            returns[size][root]=stamp;
            for (int t=size-1; t>=0; --t) {
                active[t].clear();
                for (int v : active[t+1]) for (auto step : graph.backward[v]) {
                    int pred=step.next;
                    if (returns[t][pred]==stamp || !allowed(t,pred,step.omitted)) continue;
                    returns[t][pred]=stamp;
                    active[t].push_back(pred);
                }
            }
            if (returns[0][root]==stamp) visit(0,root,1);
        }
    }
public:
    Counts count;
    Check(const Prices& p,const Charts& c,int budget)
        : cap(budget), prices(p), charts(c), graph(size,p[1][cap&1],cap) {
        for (auto& v : returns) v.resize(graph.masks.size());
        for (int j=0; j<size; ++j) origins[j]=10*j%size;
        for (int w : {9,10}) for (int m=0; m<=all_sites; ++m)
            if (odd_half::bits(m)==w && p[w-9][cap&1][m]>cap)
                max_staying[w-9]=std::max(max_staying[w-9],odd_half::bits(m&((1<<w)-1)));
        std::cout<<"Budget "<<cap<<" maximum sites staying in a surviving nine- and ten-site arc "
                 <<max_staying[0]<<" "<<max_staying[1]<<std::endl;
    }
    void run(int fixed_count) {
        count={};
        // Every fixed site belongs to exactly w of the 21 arcs of width w.
        if (9*fixed_count>size*max_staying[0] || 10*fixed_count>size*max_staying[1]) {
            std::cout<<"Budget "<<cap<<" fixed "<<fixed_count<<" excluded by the arc average"<<std::endl;
            return;
        }
        for (int f=0; f<=all_sites; ++f) if (odd_half::bits(f)==fixed_count) {
            int mirror=reflect(f), best=f;
            bool ok=true;
            for (int j=0; j<size; ++j) {
                int q=rotate(f,j);
                if (odd_half::bits(q&511)>max_staying[0] || odd_half::bits(q&half)>max_staying[1]) {
                    ok=false; break;
                }
                best=std::min({best,q,rotate(mirror,j)});
            }
            if (!ok) continue;
            ++count.fixed_sets;
            if (best!=f) continue;
            ++count.orbits;
            check_set(f);
        }
        std::cout<<"Budget "<<cap<<" fixed "<<fixed_count<<" eligible sets "<<count.fixed_sets
                 <<" set orbits "<<count.orbits<<" closed walks "<<count.closed<<" nine "<<count.nine
                 <<" requested sign "<<count.parity<<" after inverse "<<count.inverse
                 <<" direct charts "<<count.direct<<" turn and chart "<<count.preliminary
                 <<" uncovered "<<count.missed<<std::endl;
        require(!count.missed,"Fixed-site certificate left an uncovered board");
    }
};
}
int main(int argc,char** argv) {
    if (argc!=6) {
        std::cerr<<"Pass the profile text, twelve-site table directory, budget, first fixed count, last fixed count.\n";
        return 2;
    }
    int cap=std::stoi(argv[3]), lo=std::stoi(argv[4]), hi=std::stoi(argv[5]);
    require(37<=cap && cap<=39 && 0<=lo && lo<=hi && hi<=21,"Invalid budget or fixed-site range");
    auto prices=short_intervals::after_four_crossings(cap<39);
    Charts charts(read_profiles(argv[1]),argv[2]);
    fixed_sites::Check check(prices,charts,cap);
    for (int k=hi; k>=lo; --k) check.run(k);
}
