// Five fixed runs force five moving slots, each filled by one whole run.
#define WRAPPED4_MULTIPLE_GAPS_LIBRARY
#include "verify_eight_multiple_gaps.cpp"

int main(int argc,char** argv) {
    if (argc!=8) return 2;
    int low=std::stoi(argv[1]),high=std::stoi(argv[2]),floor=std::stoi(argv[3]);
    int min_width=std::stoi(argv[4]),part=std::stoi(argv[5]),parts=std::stoi(argv[6]);
    bool require_unit=min_width==-1;
    if (require_unit) min_width=1;
    if (low<0 || high<low || high>99 || floor<0 || floor>150 || min_width<1 ||
        part<0 || part>=parts) return 2;
    std::ofstream remaining(argv[7]);
    if (!remaining) return 1;
    int ceilings[]={46,76,82,88,92,96,100,104,104,104};
    for (int& c:ceilings) c=std::min(c,floor);
    GapPrices prices(remaining);
    Order target{0,1,2,3,4};
    long long all=0,orbits=0,tiny=0;
    int derangements=0;
    do {
        bool fixed=false;
        for (int i=0;i<5;++i) fixed|=target[i]==i;
        if (fixed) continue;
        if (derangements++%parts!=part) continue;
        Order cycle(5,-1),length;
        for (int i=0;i<5;++i) if (cycle[i]<0) {
            int id=length.size(),size=0;
            for (int j=i;cycle[j]<0;j=target[j]) {cycle[j]=id;++size;}
            length.push_back(size);
        }
        Order width(length.size(),min_width);
        auto visit=[&](auto&& self,int index,int twice_charge)->void {
            if (index<int(length.size())) {
                for (int w=min_width;twice_charge+length[index]*w*w<=2*high;++w) {
                    width[index]=w;
                    self(self,index+1,twice_charge+length[index]*w*w);
                }
                return;
            }
            if (require_unit && std::find(width.begin(),width.end(),1)==width.end()) return;
            Order start{0},permutation,cuts;
            for (int i=0;i<5;++i) start.push_back(start.back()+width[cycle[i]]);
            int q=0;
            for (int i=0;i<5;++i) {
                int w=width[cycle[i]];
                q+=w*std::abs(start[target[i]]-start[i]);
                for (int j=0;j<i;++j) if (target[j]>target[i]) q-=w*width[cycle[j]];
                for (int j=0;j<w;++j) permutation.push_back(start[target[i]]+j);
                cuts.push_back(start[i+1]);
            }
            if (2*q<twice_charge) throw std::runtime_error("disjoint interval charge");
            if (q<low || q>high) return;
            ++all;Profile profile{permutation,cuts,q};
            if (!profile.canonical()) return;
            ++orbits;
            if (permutation.size()<=6) {++tiny;return;}
            prices.check(profile,10,false,false,ceilings);
        };
        visit(visit,0,0);
    } while (std::next_permutation(target.begin(),target.end()));
    if (derangements!=44) return 1;
    auto v=prices.counts;
    std::cout<<"Orders "<<all<<" orbits "<<orbits<<" small "<<tiny<<" assignments "<<v.profiles
             <<" cutoff "<<v.cutoff<<" packet "<<v.sorted<<" residual "<<v.open<<'\n';
    return remaining?0:1;
}
