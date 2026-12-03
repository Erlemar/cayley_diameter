// Build the seven twelve-site files as in twenty_certificate.txt.
// Pass shortened_grid_profiles.txt and the directory containing those seven files.
#define WRAPPED4_ARC_LIBRARY
#include "verify_twentyone_arcs.cpp"

namespace {
#include "twentyone_rank_profiles.hpp"
#include "twentyone_ordered_windows.hpp"
}

int main(int argc,char** argv) {
    if (argc!=3) return 2;
    Prices prices=read_profiles(argv[1]);
    Bounds bounds;
    for (int w : {9,10}) for (int p : {0,1}) bounds[w-9][p]=mask_bounds(prices,w,p);
    Marked marked{MarkedArcs(9,prices[12],bounds[0]),MarkedArcs(10,prices[11],bounds[1])};
    for (auto& arc : marked) arc.extend(40,42);
    LocalRankPrices a(9,argv[2]),b(12,argv[2]),c(10,argv[2]),d(11,argv[2]);
    OrderedWindow nine(a,b,42),ten(c,d,42);
    OrderedTests tests{nine,ten,marked[0]};
    AdditionalWindows additional{
        [&](WindowGraph& g,Bits& active){tests.trim(g,active);},
        [&](const WindowHistory& h,const std::array<int,n>& pos,int step){return tests.possible(h,pos,step);}
    };
    exclude(bounds,0,42,3,&marked,true,&additional);
    std::cout<<"Every even permutation on 21 sites sorts within 42 moves. The diameter is at most 43.\n";
}
