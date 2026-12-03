// Bounds for an eight-site interval and its thirteen-site complement on 21 sites.
// Arguments: shortened_grid_profiles.txt, twelve-site table directory, optional offset and budget.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"
#define WRAPPED4_SHORT_INTERVAL_LIBRARY
#include "verify_short_interval_extensions.cpp"

namespace eight_interval {
using Interior = std::array<Byte,8>;
using Exterior = std::array<int,13>;
using Red = std::array<Cost,4>;
using Thresholds = std::array<std::array<int,10>,4>;
struct Group { Red cost; std::vector<Interior> orders; };

bool dominates(const Red& a, const Red& b) {
    for (int shape=0; shape<4; ++shape) for (int i=0; i<=9; ++i)
        if (a[shape][i]<b[shape][i]) return false;
    return true;
}

struct InsideOrders {
    std::array<std::vector<Group>,2> groups;
    std::array<std::vector<Red>,2> maxima;

    explicit InsideOrders(const Child& nine) {
        std::array<std::map<Red,std::vector<Interior>>,2> by_cost;
        Interior y;
        std::iota(y.begin(),y.end(),0);
        do {
            Red red;
            for (int s : {0,1}) for (int t : {0,1}) {
                std::array<Byte,9> order;
                for (int i=0; i<8; ++i) order[i+s]=y[i]+t;
                order[s ? 0 : 8]=t ? 0 : 8;
                red[2*s+t]=nine.profile(order.data());
            }
            by_cost[red[0][0]%2][red].push_back(y);
        } while (std::next_permutation(y.begin(),y.end()));
        for (int p : {0,1}) for (auto& item : by_cost[p]) {
            groups[p].push_back({item.first,std::move(item.second)});
            auto& v=maxima[p];
            if (std::any_of(v.begin(),v.end(),[&](const Red& a){return dominates(a,item.first);}))
                continue;
            v.erase(std::remove_if(v.begin(),v.end(),[&](const Red& a){return dominates(item.first,a);}),v.end());
            v.push_back(item.first);
        }
        require(groups[0].size()==10807 && groups[1].size()==14186,"Incorrect interior profile groups");
        require(maxima[0].size()==1 && maxima[1].size()==7,"Incorrect maximal interior rows");
    }
};

struct PivotPath {
    int length;
    std::array<int,12> remaining;
    std::array<int,13> rank{};
};
using Paths = std::array<std::array<PivotPath,2>,13>;

Paths pivot_paths() {
    Paths paths;
    auto shifted=[](int v,int start,int step) {
        return v>=start && v<start+4 ? start+(v-start+4-step)%4 : v;
    };
    for (int s : {0,1}) {
        int end=s ? 12 : 0;
        Exterior dist;
        dist.fill(99);
        dist[end]=0;
        for (int pass=0; pass<13; ++pass) for (int v=0; v<13; ++v)
            for (int a=0; a<=9; ++a) for (int d : {1,3})
                dist[v]=std::min(dist[v],1+dist[shifted(v,a,d)]);
        for (int i=0; i<13; ++i) {
            auto& path=paths[i][s];
            path.length=dist[i];
            Exterior board;
            std::iota(board.begin(),board.end(),0);
            for (int v=i; v!=end;) {
                bool moved=false;
                for (int a=0; a<=9 && !moved; ++a) for (int d : {1,3}) {
                    int next=shifted(v,a,d);
                    if (dist[next]+1!=dist[v]) continue;
                    std::rotate(board.begin()+a,board.begin()+a+d,board.begin()+a+4);
                    v=next;
                    moved=true;
                    break;
                }
                require(moved,"Missing pivot trip");
            }
            require(board[end]==i,"Pivot trip missed its endpoint");
            int j=0;
            for (int v=0; v<13; ++v) if (v!=end) {
                path.remaining[j]=board[v];
                path.rank[board[v]]=j++;
            }
        }
    }
    return paths;
}

struct Counts {
    std::uint64_t roots=0, orders=0, first=0, single=0, detour=0, boards=0, one_more=0;
};

struct Certificate {
    Charts charts;
    InsideOrders inside;
    Paths paths=pivot_paths();
    short_intervals::Prices nine=short_intervals::known_prices(9);
    short_intervals::Prices ten=short_intervals::known_prices(10);

    Certificate(const Prices& prices,const char* directory)
        : charts(prices,directory),inside(charts.left) {}

    int nearest(int i) const { return paths[i][1].length<paths[i][0].length; }

    // The two exterior endpoints flank all eight interior labels. Their two nine-site
    // windows and their common ten-site extension must all fail for a violation.
    bool possible(int e,int last,int first,int cap) const {
        int shift=(e-1+n)%n;
        int m=rotate_right(255 | (1<<(8+last)),shift);
        int a=(8+last+n-shift)%n, b=(8+first+n-shift)%n;
        return nine[cap%2][m]>cap && ten[cap%2][m|(1<<b)]>cap &&
               nine[cap%2][rotate_right(m^(1<<a)^(1<<b),1)]>cap;
    }

    Cost complementary_cost(const Exterior& label,int site,int rank,int s,int t) const {
        std::array<Byte,12> order;
        for (int i=0; i<12; ++i)
            order[i]=paths[rank][t].rank[label[paths[site][s].remaining[i]]];
        return charts.right.profile(order.data());
    }

    // Clear every maximal eight-site cost vector for which this actual cut fits.
    void try_pivot(const Exterior& label,int site,int rank,int s,int t,int e,int cap,
                   int& sign,int& candidates) const {
        auto blue=complementary_cost(label,site,rank,s,t);
        int paid=paths[site][s].length+paths[rank][t].length;
        int p=(cap+paid+blue[0])%2;
        if (sign<0) {
            sign=p;
            candidates=(1<<inside.maxima[p].size())-1;
        }
        require(sign==p,"Pivot parity changed");
        int offset=(e+s-t+n)%n;
        for (int bits=candidates; bits; bits&=bits-1) {
            int j=__builtin_ctz(unsigned(bits));
            if (charts.direct(inside.maxima[p][j][2*s+t],blue,offset,cap-paid))
                candidates^=1<<j;
        }
    }

    void add_thresholds(const Exterior& label,int e,int cap,Thresholds& need) const {
        for (int i=0; i<13; ++i) for (int s : {0,1}) for (int t : {0,1}) {
            int rank=label[i],offset=(e+s-t+n)%n;
            int paid=paths[i][s].length+paths[rank][t].length;
            auto blue=complementary_cost(label,i,rank,s,t);
            for (int cut=std::max(0,offset-12); cut<=std::min(9,offset); ++cut) {
                int bound=cap-paid+1-blue[offset-cut]-charts.crossing[offset][cut];
                need[2*s+t][cut]=std::max(need[2*s+t][cut],bound);
            }
        }
    }

    static bool above(const Red& cost,const Thresholds& need) {
        for (int shape=0; shape<4; ++shape) for (int i=0; i<=9; ++i)
            if (cost[shape][i]<need[shape][i]) return false;
        return true;
    }

    void refine(const Exterior& label,int e,int cap,int sign,Counts& counts,
                const std::function<bool(const Board&)>& further={}) const {
        Thresholds need{};
        add_thresholds(label,e,cap,need);
        std::vector<int> candidates;
        const auto& groups=inside.groups[sign];
        for (int i=0; i<int(groups.size()); ++i)
            if (above(groups[i].cost,need)) candidates.push_back(i);
        for (int side : {0,1}) for (int at=0; at<=9 && !candidates.empty(); ++at)
            for (int step : {1,3}) {
                Exterior v=label;
                if (side==0) std::rotate(v.begin()+at,v.begin()+at+step,v.begin()+at+4);
                else for (int& rank : v) if (rank>=at && rank<at+4)
                    rank=at+(rank-at+step)%4;
                add_thresholds(v,e,cap-1,need);
                candidates.erase(std::remove_if(candidates.begin(),candidates.end(),[&](int i){
                    return !above(groups[i].cost,need);
                }),candidates.end());
                if (candidates.empty()) break;
            }
        if (candidates.empty()) return;
        ++counts.detour;
        for (int i : candidates) for (const Interior& y : groups[i].orders) {
            Board x;
            for (int j=0; j<8; ++j) x[j]=(y[j]+e)%n;
            for (int j=0; j<13; ++j) x[8+j]=(label[j]+e+8)%n;
            ++counts.boards;
            if (charts.either_direction(x,cap)) continue;
            bool sorted=false;
            for (const Board& base : {x,inverse_board(x)}) for (int at=0; at<n && !sorted; ++at)
                for (int shift : {1,3}) if (charts.either_direction(move(base,at,shift),cap-1)) {
                    sorted=true;
                    break;
                }
            if (!sorted && further) sorted=further(x);
            require(sorted,"Labeled board still needs a physical word");
            ++counts.one_more;
        }
    }

    void test(const Exterior& site,const Exterior& label,int e,int cap,Counts& counts,
              const std::function<void(const Exterior&,int)>& on_survivor={}) const {
        ++counts.orders;
        int sign=-1,remaining=-1;
        try_pivot(label,site[0],0,nearest(site[0]),0,e,cap,sign,remaining);
        if (!remaining) return;
        ++counts.first;
        for (int rank : {12,label[0],label[12]}) {
            try_pivot(label,site[rank],rank,nearest(site[rank]),nearest(rank),e,cap,sign,remaining);
            if (!remaining) return;
        }
        for (int paid=0; paid<=6; ++paid) for (int rank=0; rank<13; ++rank)
            for (int s : {0,1}) for (int t : {0,1}) {
                if (paths[site[rank]][s].length+paths[rank][t].length!=paid) continue;
                try_pivot(label,site[rank],rank,s,t,e,cap,sign,remaining);
                if (!remaining) return;
            }
        ++counts.single;
        if (on_survivor) on_survivor(label,sign);
        else refine(label,e,cap,sign,counts);
    }

    Counts verify(int e,int cap) const {
        Counts counts;
        for (int i=0; i<13; ++i) for (int j=0; j<13; ++j) if (i!=j && possible(e,i,j,cap))
            for (int l=0; l<13; ++l) for (int r=0; r<13; ++r) if (l!=r && possible(-e,l,r,cap)) {
                Exterior site,label;
                site.fill(-1);
                label.fill(-1);
                bool ok=true;
                auto assign=[&](int rank,int where) {
                    if ((site[rank]>=0 && site[rank]!=where) ||
                        (label[where]>=0 && label[where]!=rank)) ok=false;
                    else {site[rank]=where; label[where]=rank;}
                };
                assign(12,i); assign(0,j); assign(l,12); assign(r,0);
                if (!ok) continue;
                ++counts.roots;
                Exterior unused_ranks,unused_sites;
                int a=0,b=0;
                for (int v=0; v<13; ++v) {
                    if (site[v]<0) unused_ranks[a++]=v;
                    if (label[v]<0) unused_sites[b++]=v;
                }
                require(a==b,"Unbalanced exterior");
                do {
                    for (int h=0; h<a; ++h) {
                        site[unused_ranks[h]]=unused_sites[h];
                        label[unused_sites[h]]=unused_ranks[h];
                    }
                    test(site,label,e,cap,counts);
                } while (std::next_permutation(unused_sites.begin(),unused_sites.begin()+a));
            }
        std::cout<<"offset "<<e<<" budget "<<cap<<" classes "<<counts.roots
                 <<" exterior "<<counts.orders<<" first "<<counts.first<<" all pivots "<<counts.single
                 <<" after detours "<<counts.detour<<" labeled "<<counts.boards
                 <<" extra turns "<<counts.one_more<<std::endl;
        return counts;
    }
};
}

#ifndef WRAPPED4_EIGHT_INTERVAL_LIBRARY
int main(int argc,char** argv) {
    if (argc!=3 && argc!=5) throw std::runtime_error("Pass the profile file and table directory, optionally offset and budget");
    eight_interval::Certificate check(read_profiles(argv[1]),argv[2]);
    if (argc==5) {check.verify(std::stoi(argv[3]),std::stoi(argv[4])); return 0;}
    const std::array<eight_interval::Counts,4> expected{{
        {64,23224320,224521,0,0,0,0}, {1225,444528000,16926538,4124,432,9577,0},
        {64,23224320,332104,1400,96,2146,0}, {400,145152000,1678914,8465,1494,31958,0}
    }};
    for (int e=7; e<=10; ++e) {
        auto c=check.verify(e,e<=8 ? 37 : 38);
        const auto& t=expected[e-7];
        require(c.roots==t.roots && c.orders==t.orders && c.first==t.first &&
                c.single==t.single && c.detour==t.detour && c.boards==t.boards && c.one_more==t.one_more,
                "Unexpected census of exterior orders or full boards");
    }
}
#endif
