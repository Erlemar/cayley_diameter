// Compile with C++17 and thread support. Pass shortened_grid_profiles.txt,
// the directory with the seven twelve-site distance tables, and a worker count.
#define WRAPPED4_ARC_LIBRARY
#include "verify_twentyone_arcs.cpp"
#include <memory>

namespace {
#include "twentyone_arc_transport.hpp"
#include "twentyone_rank_profiles.hpp"
#include "twentyone_ordered_windows.hpp"
#include "twentyone_inverse_windows.hpp"
#include "twentyone_three_marks.hpp"

void flank_terminals(MarkedTransport& transport,const OrderedWindow& nine) {
    for (int side=0; side<2; ++side) for (int t=0; t<n; ++t) {
        int arc=rotate_right((1<<9)-1,(n-t)%n), offset=(side-t+n)%n;
        for (int i=0; i<9; ++i) for (int j=0; j<12; ++j) {
            int inside=(t+i)%n, outside=(t+9+j)%n, mask=arc|(1<<outside);
            int first=side ? outside : inside, last=side ? inside : outside;
            int group=side ? nine.group(9,i,12,j) : nine.group(i,9,j,12);
            for (int p=0; p<2; ++p) {
                int cost=nine.terminal[group][p*n+offset];
                if (cost<=0 || cost%2!=p) throw std::logic_error("Invalid neighboring arc cost");
                transport.seeds[cost].push_back({transport.index[mask],InverseWindows::rank_at(mask,first),
                                                  InverseWindows::rank_at(mask,last)});
            }
        }
    }
}

void require_reflections(WindowGraph& graph,Bits& active) {
    Row ref(count), index(count,-1);
    std::vector<std::array<int,9>> rows;
    for (int m=1; m<count; ++m) {
        int i=__builtin_ctz(unsigned(m));
        ref[m]=ref[m&(m-1)]|(1<<((8-i+n)%n));
        if (!active[m]) continue;
        index[m]=int(rows.size());
        auto& row=rows.emplace_back();
        for (const auto& e : graph[m]) if (active[e.to])
            row[InverseWindows::rank_at(m,e.removed)]|=1<<e.added;
    }
    for (int m=0; m<count; ++m) {
        auto& edges=graph[m];
        if (index[m]<0) { edges.clear(); continue; }
        edges.erase(std::remove_if(edges.begin(),edges.end(),[&](const Edge& e){
            int from=ref[e.to];
            if (index[e.to]<0 || index[from]<0 || index[ref[m]]<0) return true;
            int removed=(9-e.added+n)%n, added=(9-e.removed+n)%n;
            return !(rows[index[from]][InverseWindows::rank_at(from,removed)]&(1<<added));
        }),edges.end());
        active[m]=!edges.empty();
    }
}
}

#ifndef WRAPPED4_INVERSE_LIBRARY
int main(int argc,char** argv) {
    if (argc!=4 && (argc!=5 || std::string(argv[4])!="pairs-only")) return 2;
    int workers=std::stoi(argv[3]);
    if (workers<1) return 2;
    constexpr int cap=41;
    const Prices prices=read_profiles(argv[1]);
    Bounds bounds;
    for (int w : {9,10}) for (int p : {0,1}) bounds[w-9][p]=mask_bounds(prices,w,p);
    LocalRankPrices a(9,argv[2]),b(12,argv[2]),c(10,argv[2]),d(11,argv[2]);
    OrderedWindow nine(a,b,cap),ten(c,d,cap);
    nine.add_gatherings();
    ten.add_gatherings();
    Marked marked{MarkedArcs(9,prices[12],bounds[0]),MarkedArcs(10,prices[11],bounds[1])};
    std::unique_ptr<ThreeMarks> triple;
    for (auto& arc : marked) {
        int w=arc.width;
        MarkedTransport transport(arc,MarkedArcs::local(w,prices[n-w]));
        if (w==10) flank_terminals(transport,nine);
        transport.solve(arc,cap,[](int,const auto&){});
        if (w==10 && argc==4) triple=std::make_unique<ThreeMarks>(arc,transport,prices,a,b,cap);
    }
    OrderedTests tests{nine,ten,marked[0]};
    if (triple) tests.pair=[&](int m,int out,int in,int v,int l,int r){return triple->pair(m,out,in,v,l,r);};
    std::unique_ptr<InverseWindows> inverse;
    AdditionalWindows additional{
        [&](WindowGraph& graph,Bits& active) {
            require_reflections(graph,active);
            tests.trim(graph,active);
            require_reflections(graph,active);
            inverse=std::make_unique<InverseWindows>(graph);
            std::cout<<"Starting inverse-window enumeration"<<std::endl;
        },
        [&](const WindowHistory& h,const std::array<int,n>& pos,int step){return tests.possible(h,pos,step);},
        [&](int first,int m){return inverse->canonical(first,m);},
        [&](int first,int d,const auto& labels,int used,const auto& known){return inverse->possible(first,d,labels,used,known);},
        workers
    };
    exclude(bounds,1,cap,3,&marked,true,&additional);
    std::cout<<"Every odd permutation on 21 sites sorts within 41 turns. The diameter is at most 42.\n";
}
#endif
