// Complete the two odd eight-site interval bounds on 21 labeled sites.
// Pass the profile file, twelve-site table directory, physical word bank, offset, thread count.
#define WRAPPED4_EIGHT_INTERVAL_LIBRARY
#include "verify_twentyone_eight_intervals.cpp"
#include <bitset>
#include <thread>

namespace far_eight {
using eight_interval::Exterior;
using eight_interval::Certificate;
using eight_interval::Counts;
using Mask = std::uint64_t;
constexpr int exterior_subsets = 1<<13, cap = 37;
int cyclic(int i) { return (i+2*n)%n; }

// Relative to the same interval origin, transport up to three physical turns on either side.
Bits near_arc(int width) {
    Bits distance(1<<n, 4);
    int arc=(1<<width)-1;
    std::vector<int> level{arc};
    distance[arc]=0;
    for (int g=1; g<=3; ++g) {
        std::vector<int> next;
        for (int m : level) for (int j=0; j<n; ++j) {
            int r=rotate_right(m,j), t=r&15;
            for (int u : {(t>>1)|((t&1)<<3), ((t<<1)&15)|(t>>3)}) {
                int v=rotate_right(r^t^u,cyclic(-j));
                if (distance[v]>g) { distance[v]=g; next.push_back(v); }
            }
        }
        level.swap(next);
    }
    return distance;
}

short_intervals::Prices eight_prices(const Certificate& cert) {
    using namespace short_intervals;
    auto price=unrestricted();
    for (int m=0; m<size; ++m) if (population(m)==8)
        for (int p : {0,1}) for (int c=34+p; c<40+p; c+=2)
            if (!escapes(m,c,cert.nine[p],cert.ten[p])) { price[p][m]=c; break; }
    for (int j=0; j<::n; ++j) {
        int m=short_intervals::rotate_right(255,j);
        price[0][m]=std::min<int>(price[0][m],38);
        if (std::min(j,::n-j)<=8) price[1][m]=std::min<int>(price[1][m],37);
    }
    propagate(price,8);
    return price;
}

struct SubsetMask {
    int id;
    std::array<int,4> near{}, affordable{};
    bool covers(const SubsetMask& b) const {
        for (int g=0; g<=3; ++g)
            if ((near[g]&b.affordable[g]) || (affordable[g]&b.near[g])) return true;
        return false;
    }
};

struct SubsetCuts {
    std::vector<std::bitset<exterior_subsets>> covers;
    std::vector<int> rows;
    SubsetCuts(const Certificate& cert,int e) : covers(exterior_subsets) {
        const auto eight=eight_prices(cert);
        for (int w : {8,9,10}) {
            auto distance=near_arc(w);
            const auto& price=w==8 ? eight : w==9 ? cert.nine : cert.ten;
            for (int interior : {0,1}) {
                std::array<std::vector<SubsetMask>,2> nodes;
                for (int side : {0,1}) for (int m=0; m<exterior_subsets; ++m) {
                    if (short_intervals::population(m)+8*interior!=w) continue;
                    SubsetMask u{m};
                    int absolute=rotate_right((m<<8)|(interior ? 255 : 0),cyclic(-side*e));
                    for (int j=0; j<n; ++j) {
                        int v=rotate_right(absolute,j), g=distance[v];
                        if (g<=3) u.near[g]|=1<<j;
                        for (int t=0; t<=3; ++t) if (price[1^(t%2)][v]+t<=cap)
                            u.affordable[t]|=1<<j;
                    }
                    nodes[side].push_back(u);
                }
                for (const auto& a : nodes[0]) for (const auto& b : nodes[1])
                    if (a.covers(b)) covers[a.id].set(b.id);
            }
        }
        for (int m=0; m<exterior_subsets; ++m) if (covers[m].any()) rows.push_back(m);
        std::sort(rows.begin(),rows.end(),[&](int i,int j){return covers[i].count()>covers[j].count();});
        require(rows.size()==(e==9 ? 144u : 91u),"Incorrect exterior subset census");
    }
    bool sorts(const Exterior& label) const {
        int image[4][16]{};
        for (int block=0; block<4; ++block) {
            int limit=1<<std::min(4,13-4*block);
            for (int m=1; m<limit; ++m) image[block][m]=image[block][m&(m-1)] |
                (1<<label[4*block+short_intervals::index_of(m)]);
        }
        for (int m : rows) {
            int target=image[0][m&15]|image[1][(m>>4)&15]|image[2][(m>>8)&15]|image[3][m>>12];
            if (covers[m].test(target)) return true;
        }
        return false;
    }
};

// Project the simultaneous maximal vectors onto the source-pivot shape.
std::vector<Cost> side_maxima(const Certificate& cert,int side,int p) {
    std::vector<Cost> rows;
    auto dominates=[](const Cost& x,const Cost& y) {
        for (int j=0; j<=9; ++j) if (x[j]<y[j]) return false;
        return true;
    };
    for (const auto& red : cert.inside.maxima[p]) {
        const Cost& a=red[2*side];
        if (std::any_of(rows.begin(),rows.end(),[&](const Cost& b){return dominates(b,a);})) continue;
        rows.erase(std::remove_if(rows.begin(),rows.end(),[&](const Cost& b){return dominates(a,b);}),rows.end());
        rows.push_back(a);
    }
    return rows;
}

struct FirstPivot {
    std::array<std::array<Mask,256>,13> fails{};
    std::array<Mask,2> parity{};
    std::array<Mask,13> at_site{};
    bool endpoints[2][13][13]{};
    int where_first[13]{},where_last[13]{};
    FirstPivot(const Certificate& cert,int e) {
        Mask bit=1, modes[2][4]{};
        for (int s : {0,1}) for (int g=0; g<=3; ++g) for (int b : {0,1})
            for (const Cost& red : side_maxima(cert,s,(cap+g+b)%2)) {
                require(bit!=0,"Too many first-pivot modes");
                parity[b]|=bit; modes[s][g]|=bit;
                for (int j=0; j<=12; ++j) {
                    int i=e+s-j;
                    int limit=i<0 || i>9 ? 0 : cap-g+1-red[i]-cert.charts.crossing[e+s][i];
                    for (int v=std::max(0,limit); v<256; ++v) fails[j][v]|=bit;
                }
                bit<<=1;
            }
        for (int i=0; i<13; ++i) {
            int side=cert.nearest(i);
            const auto& trip=cert.paths[i][side];
            require(trip.length<=3,"First pivot exceeds three turns");
            at_site[i]=modes[side][trip.length];
            where_first[i]=trip.rank[0]; where_last[i]=trip.rank[12];
            for (int j=0; j<13; ++j) if (i!=j) for (int dir : {0,1})
                endpoints[dir][i][j]=cert.possible(dir ? -e : e,i,j,cap);
        }
    }
};

Board representative(const Board& x) {
    Board best=x;
    for (const Board& base : {x,inverse_board(x)}) for (int j=0; j<n; ++j) for (int d : {-1,1}) {
        Board y;
        for (int i=0; i<n; ++i) y[i]=cyclic(d*(int(base[cyclic(j+d*i)])-j));
        best=std::min(best,y);
    }
    return best;
}

std::set<Board> checked_words(const std::string& path) {
    std::ifstream f(path);
    require(bool(f),"Cannot open far-interval word bank");
    std::set<Board> orbits;
    std::string line;
    while (std::getline(f,line)) {
        if (line.empty() || line.front()=='#') continue;
        std::istringstream in(line);
        Board x;
        int seen=0;
        for (auto& v : x) {
            int rank=-1;
            require(bool(in>>rank) && rank>=0 && rank<n && !(seen&(1<<rank)),"Invalid word-bank board");
            v=rank; seen|=1<<rank;
        }
        Board y=x;
        int length,g;
        require(bool(in>>length) && length>=0 && length<=cap,"Invalid physical word length");
        for (int j=0; j<length; ++j) {
            require(bool(in>>g) && g!=0 && g>=-n && g<=n,"Invalid physical turn");
            y=move(y,std::abs(g)-1,g>0 ? 1 : 3);
        }
        std::string extra;
        require(!(in>>extra) && std::is_sorted(y.begin(),y.end()),"Word did not sort its stated board");
        require(orbits.insert(representative(x)).second,"Duplicate exceptional orbit");
    }
    return orbits;
}

struct CensusResult {
    Counts cuts;
    std::uint64_t first=0, after_subsets=0, exceptions=0;
    std::set<Board> terminal;
};

void check_range(const Certificate& cert,const SubsetCuts& subsets,const FirstPivot& first,
                 int e,State begin,State end,CensusResult& result) {
    const auto& blue=cert.charts.right;
    auto& c=result.cuts;
    auto terminal=[&](const Board& board) {
        ++result.exceptions;
        result.terminal.insert(representative(board));
        return true;
    };
    const std::function<void(const Exterior&,int)> refine=[&](const Exterior& label,int sign) {
        if (subsets.sorts(label)) return;
        ++result.after_subsets;
        cert.refine(label,e,cap,sign,c,terminal);
    };
    for (State inv=begin; inv<end; ++inv) {
        Mask bits=first.fails[6][blue.radius[6][inv]];
        for (int j=5; j>=0 && bits; --j) bits&=first.fails[j][blue.radius[j][inv]];
        bits&=first.parity[blue.radius[0][inv]%2];
        if (!bits) continue;
        State state=blue.graph.inverse(inv);
        for (int j=7; j<=12 && bits; ++j) bits&=first.fails[j][blue.radius[12-j][state]];
        if (!bits) continue;
        Order order=blue.graph.decode(state);
        int last=std::find(order.begin(),order.end(),11)-order.begin();
        for (int i=0; i<13; ++i) if (bits&first.at_site[i]) {
            ++result.first;
            const auto& remain=cert.paths[i][cert.nearest(i)].remaining;
            if (!first.endpoints[0][remain[last]][i]) continue;
            int l=i==12 ? 0 : 1+order[first.where_last[i]];
            int r=i==0 ? 0 : 1+order[first.where_first[i]];
            if (!first.endpoints[1][l][r]) continue;
            Exterior label,sites;
            label[i]=0; sites[0]=i;
            for (int j=0; j<12; ++j) { label[remain[j]]=1+order[j]; sites[1+order[j]]=remain[j]; }
            cert.test(sites,label,e,cap,c,refine);
        }
    }
}

void run(const char* profiles,const char* dir,const char* bank,int e,int threads) {
    require((e==9 || e==10) && threads>0,"Use offset nine or ten and a positive thread count");
    const Certificate cert(read_profiles(profiles),dir);
    const SubsetCuts subsets(cert,e);
    const FirstPivot first(cert,e);
    const State total=cert.charts.right.graph.total, block=65536;
    require(total==479001600,"Incorrect twelve-site state count");
    std::vector<CensusResult> results(threads);
    std::atomic<State> next{0};
    std::vector<std::thread> work;
    for (int i=0; i<threads; ++i) work.emplace_back([&,i] {
        for (;;) {
            State begin=next.fetch_add(block);
            if (begin>=total) return;
            check_range(cert,subsets,first,e,begin,std::min(begin+block,total),results[i]);
        }
    });
    for (auto& t : work) t.join();
    std::array<std::uint64_t,8> sums{};
    std::set<Board> exceptional;
    for (const auto& r : results) {
        const Counts& c=r.cuts;
        const std::array<std::uint64_t,8> row{r.first,c.orders,c.single,r.after_subsets,c.detour,c.boards,c.one_more,r.exceptions};
        for (unsigned i=0; i<row.size(); ++i) sums[i]+=row[i];
        exceptional.insert(r.terminal.begin(),r.terminal.end());
    }
    std::cout<<"offset "<<e<<" first, endpoints, pivots, subsets, detours, boards, extra, word bank:";
    for (auto v : sums) std::cout<<' '<<v;
    std::cout<<"; exceptional orbits "<<exceptional.size()<<std::endl;
    const std::array<std::uint64_t,8> expected=e==9 ?
        std::array<std::uint64_t,8>{528926529,220404992,3318595,2429610,946630,31663604,9606,2} :
        std::array<std::uint64_t,8>{528199607,393104450,6679943,5337517,2135899,95503028,81195,156};
    require(expected==sums && exceptional.size()==(e==9 ? 2u : 120u),"Incorrect exterior or labeled census");
    const auto known=checked_words(bank);
    for (const auto& x : exceptional) require(known.count(x),"Missing physical word for surviving orbit");
    std::cout<<"Certified every odd common eight-site interval at offset "<<e<<" within 37 physical turns."<<std::endl;
}
}
int main(int argc,char** argv) {
    require(argc==6,"Pass profiles, table directory, word bank, offset and thread count");
    far_eight::run(argv[1],argv[2],argv[3],std::stoi(argv[4]),std::stoi(argv[5]));
}
