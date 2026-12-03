// Isolate the ten-run residue classes that need literal width or imbalance information.
#define WRAPPED4_PACKET_MAX_RUNS 10
#define WRAPPED4_END_BLOCKS 11
#define WRAPPED4_UNIFORM_ENDS_LIBRARY
#include "verify_nine_uniform_ends.cpp"

namespace {
constexpr int k = 9;
#include "ten_run_physical_defect.hpp"
struct Residue {
    int excess, color, c, d;
    Order base, target;
};

void record(std::ostream& out,const Order& target,const Widths& width,int color,int c,int d,int value) {
    out<<value<<' '<<color<<' '<<c<<' '<<d;
    for (int j=0;j<k;++j) out<<' '<<int(width.w[j]);
    for (int x:target) out<<' '<<x;
    out<<'\n';
}

void residue_search(int limit,int part,int parts,int first,int last,std::ostream& out,bool screened=false) {
    Packets prices(9,"");
    CensusOfRuns search(10,prices,limit);
    search.physical_orders=true;
    search.minimum_units=first;
    search.maximum_units=last;
    PhysicalFloor floor;
    if(screened) search.allowed_floor=[&](const Order& target,const Widths& w,int color,int c,int d) {
        return floor(target,w,color,c,d);
    };
    std::uint64_t tests=0,remaining=0;
    search.improve=[&](const Order& t,const Widths& w,int color,int c,int d,int threshold) {
        ++tests;
        return uniform_ends(t,w,color,c,d,threshold,prices);
    };
    // inspect retains the original limit in every column throughout the shard.
    search.inspect=[&](const Order& t,const Widths& w,int color,int c,int d,int value) {
        ++remaining;
        record(out,t,w,color,c,d,value);
    };
    search.run(part,parts);
    if(screened){
        std::cout<<"Floor checks "<<floor.calls<<" layouts "<<floor.layouts<<" impossible "<<floor.impossible
                 <<" two-ended "<<tests<<" left "<<remaining<<std::endl;
        return;
    }
    std::cout<<"fixed limit "<<limit<<" tests "<<tests<<" remaining "<<remaining<<std::endl;
}

struct Lifts {
    Packets prices{9,""};
    int minimum_deficit;
    std::uint64_t residues=0, widths=0, compatible=0, imbalances=0, priced=0, open=0;
    explicit Lifts(int lower) : minimum_deficit(lower) {}

    void check(const Residue& r,const Order& width) {
        ++widths;
        Order src(k),dst(k);
        int total=0;
        for (int i=0;i<k;++i) {src[i]=total;total+=width[i];}
        int inversions=0,footrule=0,at=0;
        for (int j=0;j<k;++j) {
            int i=r.target[j];
            dst[i]=at;at+=width[i];
            footrule+=width[i]*std::abs(dst[i]-src[i]);
            for (int z=0;z<j;++z) if (r.target[z]>i) inversions+=width[i]*width[r.target[z]];
        }
        int q=footrule-inversions;
        if (q<=10 || q>r.excess-5) return; // (752), or this uniform excess alone.
        int support=0,code=0,positive=r.c;
        bool red=r.c>=2,blue=r.d>=2;
        Order cuts;
        for (int i=0;i<k;++i) {
            bool selected=(r.color>>i)&1;
            if (selected) positive+=width[i];
            if (dst[i]!=src[i]) {
                if (selected!=(dst[i]>src[i])) return;
                support+=width[i];
            } else {
                if (width[i]!=r.base[i]) return; // Fixed widths have already been contracted.
                if (r.c<=1 && r.d<=1 && width[i]>r.c+r.d) return;
                if (cuts.size()>=3) return; // Five fixed runs are (733).
                code|=(width[i]-1+4*int(selected))<<(3*cuts.size());
                cuts.push_back(support);
                if (width[i]>=2 && (r.c>=2 || r.d>=2)) {
                    if (selected) red=true; else blue=true;
                }
            }
        }
        int fixed=1+int(cuts.size());
        if (support<=6 || (fixed==1 && support<=12)) return;
        if (support>q+(10-fixed)/2) throw std::logic_error("Moving support exceeds (656)");
        ++compatible;

        int imbalance=2*positive-(total+r.c+r.d);
        int allowance=r.excess;
        // Every enlarged imbalance is congruent to the current one modulo three.
        // Only |e| with q+floor(e²/4)+4 smaller than the known excess can matter.
        for (int e=0;q+e*e/4+4<r.excess;++e) {
            int deficit=q+e*e/4;
            if (deficit<minimum_deficit) continue;
            for (int value:{e,-e}) {
                if ((value-imbalance)%3 || (value>imbalance && !red) || (value<imbalance && !blue)) continue;
                allowance=std::min(allowance,deficit+4);
            }
        }
        if (allowance==r.excess) {++imbalances;return;}
        Order start(k);
        at=0;
        for (int i:r.target) if (src[i]!=dst[i]) {start[i]=at;at+=width[i];}
        Profile core{{},cuts,q};
        core.cuts.push_back(support);
        for (int i=0;i<k;++i) if (src[i]!=dst[i])
            for (int j=0;j<width[i];++j) core.permutation.push_back(start[i]+j);
        core.moving(10);
        ++priced;
        int left=profile_price(core,code,r.c,r.d,r.excess,prices,10);
        if (!left || left<=allowance) return;
        ++open;
        std::cout<<"Open "<<fixed<<' '<<q<<' '<<support;
        for (int x:core.permutation) std::cout<<' '<<x;
        for (int gap:core.cuts) std::cout<<' '<<gap;
        std::cout<<' '<<code<<' '<<r.c<<' '<<r.d<<' '<<left<<' '<<allowance<<'\n';
    }

    void run(const Residue& r) {
        ++residues;
        int high=r.excess-5;
        // At most three internal fixed runs, each reduced to at most four sites.
        // The largest moving support is q+floor((10-f)/2) with f>=1.
        int cap=high+16;
        Order width=r.base;
        int spare=cap-std::accumulate(width.begin(),width.end(),0);
        auto enumerate=[&](auto&& self,int i,int left)->void {
            while (i<k && r.base[i]==1) ++i;
            if (i==k) {check(r,width);return;}
            for (int extra=0;extra<=left;extra+=3) {
                width[i]=r.base[i]+extra;
                self(self,i+1,left-extra);
            }
            width[i]=r.base[i];
        };
        if (spare>=0) enumerate(enumerate,0,spare);
    }
};
}

#ifndef WRAPPED4_TEN_GEOMETRY_LIBRARY
int main(int argc,char** argv) {
    std::string mode=argc>1?argv[1]:"";
    if ((mode=="--types" || mode=="--physical-types") && argc==8) {
        int limit=std::stoi(argv[2]),i=std::stoi(argv[3]),parts=std::stoi(argv[4]);
        int low=std::stoi(argv[5]),high=std::stoi(argv[6]);
        if (limit<0 || limit>50 || i<0 || i>=parts || low<0 || high>9 || low>high) return 2;
        std::ofstream out(argv[7]);
        if (!out) return 1;
        residue_search(limit,i,parts,low,high,out,mode=="--physical-types");
        return out?0:1;
    }
    if (mode!="--lift" || argc!=3) return 2;
    int floor=std::stoi(argv[2]);
    if (floor<0 || floor>38) return 2;
    Lifts pass(floor);
    Residue r{0,0,0,0,Order(k),Order(k)};
    while (std::cin>>r.excess) {
        if (!(std::cin>>r.color>>r.c>>r.d) || r.color<0 || r.color>=(1<<k) || r.c<0 || r.d<0 ||
               r.c>4 || r.d>4 || !r.c && !r.d || r.excess>42 || r.excess<=floor+4) return 2;
        for (int& x:r.base) if (!(std::cin>>x) || x<1 || x>4) return 2;
        for (int& x:r.target) if (!(std::cin>>x)) return 2;
        Order sorted=r.target;
        std::sort(sorted.begin(),sorted.end());
        for (int i=0;i<k;++i) if (sorted[i]!=i) return 2;
        pass.run(r);
    }
    std::cout<<"Residues "<<pass.residues<<" width vectors "<<pass.widths<<" compatible "<<pass.compatible
             <<" excluded by imbalance "<<pass.imbalances<<" literal prices "<<pass.priced
             <<" open "<<pass.open<<std::endl;
    return std::cin.eof()?0:2;
}
#endif
