// Literal moving cores and independently expandable fixed gaps for ten runs.
#define WRAPPED4_MOVING_CENSUS_LIBRARY
#include "verify_seven_long_runs.cpp"
#define WRAPPED4_COMPATIBLE_ROUTES_LIBRARY
#define WRAPPED4_END_BLOCKS 11
#include "verify_nine_compatible_routes.cpp"

int main(int argc,char** argv) {
    std::string mode=argc>1?argv[1]:"";
    if (argc==7 && mode=="--remaining-cores") {
        int f=std::stoi(argv[2]), singles=std::stoi(argv[3]);
        int lo=std::stoi(argv[4]), hi=std::stoi(argv[5]), k=10-f;
        if (f<1 || f>4 || singles<2 || singles>std::min(5,k-2) ||
            lo<14 || lo>hi || hi>27) return 2;
        std::ofstream out(argv[6]);
        if (!out) return 1;
        GapPrices prices(out);
        ::MovingRunCensus search(f,hi,1,10);
        search.prefix_search=true;
        search.minimum_defect=lo;
        search.required_singletons=singles;
        search.support_cap=hi+std::min(k/2,singles);
        // (805) bounds any violation by adjacent distance plus 32 in threefold
        // units. (826) handles six or more singletons outside the donor.
        constexpr int ceiling[]={32,32,32,32,32,32,0,0,0,0};
        std::uint64_t orders=0,orbits=0;
        search.accept=[&](int q,const Order& p,const Order& gaps) {
            ++orders;
            Profile core{p,gaps,q};
            if (!core.canonical()) return;
            ++orbits;
            prices.check(core,10,false,false,ceiling);
        };
        search.run();
        const auto& v=prices.counts;
        std::cout<<"Orders "<<orders<<" orbits "<<orbits<<" assignments "<<v.profiles
                 <<" cutoff "<<v.cutoff<<" packet "<<v.sorted<<" residual "<<v.open<<'\n';
        return out ? 0 : 1;
    }
    if (argc==3 && (mode=="--nonunit-control" || mode=="--one-unit-control" || mode=="--one-long-control")) {
        int f=std::stoi(argv[2]);
        if (f<1 || f>4) return 2;
        int k=10-f;
        int units=mode=="--nonunit-control"?0:(mode=="--one-unit-control"?1:k-1);
        std::map<Shape,int> results[2];
        for (int method=0;method<2;++method) {
            ::MovingRunCensus search(f,27,units?1:2,10);
            search.prefix_search=method==1;
            search.minimum_defect=12;
            search.support_cap=2*k-units+2;
            if (units) search.required_singletons=units;
            search.accept=[&](int q,const Order& p,const Order& cuts) {
                if (!results[method].emplace(Shape{p,cuts},q).second)
                    throw std::logic_error("Repeated moving layout");
            };
            search.run();
        }
        if (results[0]!=results[1]) throw std::logic_error("Direct target-order control failed");
        std::cout<<"Independent "<<(units?"mixed":"nonunit")<<" layouts "<<results[0].size()<<'\n';
        return 0;
    }
    if (argc==4 && (mode=="--nonunit-movers" || mode=="--one-moving-singleton" || mode=="--one-long-mover")) {
        int f=std::stoi(argv[2]);
        if (f<1 || f>4) return 2;
        std::ofstream output(argv[3]);
        if (!output) return 1;
        GapPrices prices(output);
        int k=10-f;
        bool nonunit=mode=="--nonunit-movers",one_unit=mode=="--one-moving-singleton";
        ::MovingRunCensus search(f,27,nonunit?2:1,10);
        // The two support bounds are (656) and (750).
        search.required_singletons=nonunit?0:(one_unit?1:k-1);
        search.support_cap=27+std::min(k/2,search.required_singletons);
        search.minimum_defect=12;search.prefix_search=true;
        if (f==1) search.minimum_support=13;
        std::uint64_t count=0,canonical=0;
        constexpr int ceiling[]={32,32,32,32,32,32,32,32,32,32};
        constexpr int high_units[]={32,32,32,32,32,32,32,0,0,0};
        search.accept=[&](int q,const Order& p,const Order& cuts) {
            ++count;
            Profile core{p,cuts,q};
            if (!core.canonical()) return;
            ++canonical;prices.check(core,10,false,false,nonunit?ceiling:high_units);
        };
        search.run();const auto& v=prices.counts;
        std::cout<<"Orders "<<count<<" orbits "<<canonical<<" assignments "<<v.profiles<<" cutoff "<<v.cutoff
                 <<" packet "<<v.sorted<<" residual "<<v.open<<std::endl;
        return output?0:1;
    }
    if (argc==4 && std::string(argv[1])=="--moving-singletons") {
        int f=std::stoi(argv[2]);
        if (f!=2 && f!=3) return 2;
        int k=10-f;
        std::ofstream residual(argv[3]);
        if (!residual) return 1;
        GapPrices prices(residual);::MovingRunCensus search(f,k*k/4,1,10);
        search.prefix_search=true;search.minimum_defect=7;search.required_singletons=k;
        std::uint64_t count=0,canonical=0;
        search.accept=[&](int q,const Order& p,const Order& cuts) {
            ++count;Profile shape{p,cuts,q};
            if (!shape.canonical()) return;
            ++canonical;prices.check(shape,10,false);
        };
        search.run();auto v=prices.counts;
        std::cout<<"Orders "<<count<<" orbits "<<canonical<<" assignments "<<v.profiles<<" cutoff "<<v.cutoff
                 <<" packet "<<v.sorted<<" residual "<<v.open<<'\n';
        return residual?0:1;
    }
    if (argc==5 && std::string(argv[1])=="--small-cores") {
        int f=std::stoi(argv[2]),low=std::stoi(argv[3]),high=std::stoi(argv[4]);
        if (f<1 || f>5 || low<6 || low>high || high>27) return 2;
        ::MovingRunCensus search(f,high,1,10);
        search.prefix_search=true;search.minimum_defect=low;search.support_cap=8;
        search.accept=[&](int q,const Order& p,const Order& cuts) {
            std::cout<<q<<' '<<p.size();
            for (int x:p) std::cout<<' '<<x;
            for (int x:cuts) std::cout<<' '<<x;
            std::cout<<'\n';
        };
        search.run();return 0;
    }
    if (argc==2 && std::string(argv[1])=="--price") {
        Packets packets(9,"");int f,q,m;std::uint64_t seen=0,closed=0;
        while (std::cin>>f>>q>>m) {
            if (f<1 || f>5 || q<6 || m<1 || m>q+(10-f)/2) return 2;
            Profile profile{Order(m),Order(f),q};
            for (int& v:profile.permutation) if (!(std::cin>>v)) return 2;
            for (int& cut:profile.cuts) if (!(std::cin>>cut)) return 2;
            int code,c,d,old;if (!(std::cin>>code>>c>>d>>old)) return 2;
            ++seen;int cost=profile_price(profile,code,c,d,old,packets,10);
            if (!cost) {++closed;continue;}
            std::cout<<f<<' '<<q<<' '<<m;
            for (int v:profile.permutation) std::cout<<' '<<v;
            for (int cut:profile.cuts) std::cout<<' '<<cut;
            std::cout<<' '<<code<<' '<<c<<' '<<d<<' '<<cost<<'\n';
        }
        std::cerr<<"Lifted assignments "<<seen<<" two-ended closures "<<closed<<" remaining "<<seen-closed<<'\n';
        return std::cin.eof()?0:1;
    }
    if (argc!=5) return 2;
    int f=std::stoi(argv[1]),low=std::stoi(argv[2]),high=std::stoi(argv[3]);
    if (f<1 || f>5 || low<6 || high<low || high>27) return 2;
    std::ofstream output(argv[4]);if (!output) return 1;
    GapPrices prices(output);::MovingRunCensus search(f,high,1,10);
    search.prefix_search=true;search.minimum_defect=low;
    if (f==1) search.minimum_support=13; // (401) handles one interval of at most twelve sites.
    constexpr int ceilings[10]={46,50,50,50,50,50,50,38,24,24}; // (737)
    // At a possible violation (805) gives the uniform excess 32.
    // For eight or nine non-donor singletons (806) proves the cap directly.
    constexpr int current_ceilings[10]={32,32,32,32,32,32,32,32,0,0};
    constexpr int seven_singletons[10]={32,32,32,32,32,32,32,0,0,0}; // (810)
    const int* cutoff=low>=14?seven_singletons:(low>=11?current_ceilings:(low>=9?ceilings:nullptr));
    std::uint64_t count=0,canonical=0;
    search.accept=[&](int q,const std::vector<int>& p,const std::vector<int>& cuts) {
        ++count;Profile shape{p,cuts,q};
        if (!shape.canonical()) return;
        ++canonical;prices.check(shape,10,false,false,cutoff);
    };
    search.run();auto v=prices.counts;
    std::cout<<"Orders "<<count<<" orbits "<<canonical<<" assignments "<<v.profiles<<" cutoff "<<v.cutoff
             <<" packet "<<v.sorted<<" residual "<<v.open<<std::endl;
    return output?0:1;
}
