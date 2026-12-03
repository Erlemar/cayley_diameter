// Enumerate and price a range of relative defects without storing its moving orders.
#define WRAPPED4_MOVING_CENSUS_LIBRARY
#include "verify_seven_long_runs.cpp"
#define WRAPPED4_MULTIPLE_GAPS_LIBRARY
#include "verify_eight_multiple_gaps.cpp"

int main(int argc,char** argv) {
    if (argc<5 || argc>7) return 2;
    int fixed=std::stoi(argv[1]),low=std::stoi(argv[2]),high=std::stoi(argv[3]);
    if (fixed<1 || fixed>3 || low<6 || high<low || high>39) return 2;
    std::ofstream unproved(argv[4]);if (!unproved) return 1;
    GapPrices prices(unproved);
    ::MovingRunCensus search(fixed,high,1,9);
    search.prefix_search=true;search.mixed_widths_only=true;search.minimum_defect=low;
    if (argc>=6) {
        search.required_singletons=std::stoi(argv[5]);
        if (search.required_singletons!=-1 && (search.required_singletons<1 || search.required_singletons>search.k-2)) return 2;
    }
    if (argc==7) {
        search.support_cap=std::stoi(argv[6]);
        if (search.support_cap<search.k || search.support_cap>43) return 2;
    }
    std::uint64_t rows=0,orbits=0;
    search.accept=[&](int q,const std::vector<int>& order,const std::vector<int>& gaps) {
        ++rows;
        Profile core{order,gaps,q};
        if (!core.canonical()) return;
        ++orbits;prices.check(core,9,true,true);
    };
    search.run();
    const auto &v=prices.counts;
    std::cout<<"Orders "<<rows<<" orbits "<<orbits<<" assignments "<<v.profiles<<" cutoff "<<v.cutoff
             <<" packet "<<v.sorted<<" residual "<<v.open<<std::endl;
    return unproved?0:1;
}
