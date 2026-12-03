// Certify boards commuting with a reflection of the 21-cycle.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"
#define WRAPPED4_HALF_WALK_LIBRARY
#include "verify_odd_half_walks.cpp"

namespace reflected {
using Pair = std::array<std::uint64_t,2>;
using Prices = std::array<short_intervals::Prices,2>;

// The reflection sends physical site j to -j. In a normalized h-window
// its image is read in reversed coordinates, j -> h-1-j.
int reflect_mask(int mask,int axis,int size) {
    int result=0;
    for (; mask; mask&=mask-1) {
        int j=__builtin_ctz(unsigned(mask));
        result|=1<<((axis-j+size)%size);
    }
    return result;
}

struct HalfWalks {
    const odd_half::Graph& graph;
    std::vector<int> roots;
    std::vector<std::vector<Pair>> suffix;
    Pair total{};
    int ends=0;

    explicit HalfWalks(const odd_half::Graph& g) : graph(g), suffix(g.h+1) {
        int size=g.n, h=g.h;
        for (auto& layer:suffix) layer.resize(g.masks.size());
        std::vector<bool> both(g.masks.size());
        for (int v=0; v<int(g.masks.size()); ++v) {
            int m=g.masks[v], reflected=reflect_mask(m,h-1,size);
            both[v]=g.index[reflected]>=0;
            if (m==reflected) roots.push_back(v);
            // The last half-window starts at rank 1. Its physical sites
            // choose one member of each opposite pair and omit site zero.
            int positive=odd_half::rotate(m,size-1,size);
            if (!both[v] || (positive&1) || (positive&reflect_mask(positive,0,size))) continue;
            int sign=odd_half::bits(positive>>(h+1))&1;
            suffix[h][v][sign]=1;
            ++ends;
        }
        for (int depth=h-1; depth>=0; --depth) {
            for (int v=0; v<int(g.masks.size()); ++v) if (both[v]) {
                for (const auto& step:g.forward[v]) for (int sign:{0,1})
                    suffix[depth][v][sign]+=suffix[depth+1][step.next][sign];
            }
        }
        for (int root:roots) for (int sign:{0,1}) total[sign]+=suffix[0][root][sign];
    }
};

Pair brute_force(int size,const std::vector<unsigned char>& permitted) {
    int h=size/2;
    std::vector<int> pairs(h), sites(size);
    std::iota(pairs.begin(),pairs.end(),1);
    Pair found{};
    do {
        for (int signs=0; signs<(1<<h); ++signs) {
            for (int j=1; j<=h; ++j) {
                int p=pairs[j-1];
                sites[j]=(signs&(1<<(j-1))) ? size-p : p;
                sites[size-j]=size-sites[j];
            }
            bool pass=true;
            for (int i=0; i<size && pass; ++i) {
                int m=0;
                for (int j=0; j<h; ++j) m|=1<<sites[(i+j)%size];
                pass=permitted.empty() || permitted[odd_half::rotate(m,i,size)];
            }
            if (pass) ++found[odd_half::sign_of(sites)<0];
        }
    } while (std::next_permutation(pairs.begin(),pairs.end()));
    return found;
}

void check_small() {
    for (int size:{3,5,7,9,11,13}) for (bool restricted:{false,true}) {
        std::vector<unsigned char> permitted;
        if (restricted) {
            permitted.resize(1<<size);
            for (int m=0; m<int(permitted.size()); ++m)
                permitted[m]=((std::uint32_t(m+1)*2654435761u)>>28)!=0;
        }
        odd_half::Graph graph(size,permitted,0);
        HalfWalks paths(graph);
        require(paths.total==brute_force(size,permitted),"Reflection path count failed the labeled test");
        std::cout<<"Size "<<size<<" restricted "<<restricted<<" even "<<paths.total[0]
                 <<" odd "<<paths.total[1]<<'\n';
    }
}

using CensusRow = std::array<std::uint64_t,8>;
enum Stage { traced, nine, inverse_masks, reps, direct, prep_mask, prep_chart, word };

struct Check {
    const Prices& prices;
    const Charts& charts;
    const HalfWalks& paths;
    const std::set<Board>& words;
    int cap;

    bool chart(const Board& x, int limit) const {
        return charts.alternative(x,limit,false);
    }
    template<class Test>
    bool one_turn(const Board& x,const Board& inv,Test test) const {
        for (const Board& base:{x,inv}) for (int j=0; j<n; ++j) for (int dir:{1,3}) {
            auto y=move(base,j,dir);
            if (test(y) || test(inverse_board(y))) return true;
        }
        return false;
    }
    void finish(const Board& x,CensusRow& row) const {
        ++row[traced];
        if (certified_interval_mask(prices,x,cap,n,false)) return;
        ++row[nine];
        auto inv=inverse_board(x);
        if (certified_interval_mask(prices,inv,cap)) return;
        ++row[inverse_masks];
        if (inv<x) return;
        ++row[reps];
        if (chart(x,cap) || chart(inv,cap)) { ++row[direct]; return; }
        if (one_turn(x,inv,[&](const Board& y){return certified_interval_mask(prices,y,cap-1);})) {
            ++row[prep_mask]; return;
        }
        if (one_turn(x,inv,[&](const Board& y){return chart(y,cap-1);})) {
            ++row[prep_chart]; return;
        }
        require(words.count(x)==1,"Missing physical word for a reflection-symmetric board");
        ++row[word];
    }
    void visit(int depth,int vertex,Board& x,CensusRow& row) const {
        int h=paths.graph.h;
        if (depth==h) { finish(x,row); return; }
        int origin=h*(h-1+depth)%n, rank=(origin+n-1)%n;
        for (const auto& step:paths.graph.forward[vertex]) {
            if (!paths.suffix[depth+1][step.next][cap&1]) continue;
            int site=(origin+__builtin_ctz(unsigned(step.omitted)))%n;
            odd_half::require(site!=0,"Omitted the reflection center before the fixed edge");
            x[rank]=site;
            x[n-rank]=n-site;
            visit(depth+1,step.next,x,row);
        }
    }
};
}

int main(int argc,char** argv) {
    using namespace reflected;
    if (argc==2 && std::string(argv[1])=="--small") { check_small(); return 0; }
    if (argc!=6) {
        std::cerr<<"Pass the profile text, table directory, budget, worker count, and words (or -).\n";
        return 2;
    }
    int cap=std::stoi(argv[3]), workers=std::stoi(argv[4]);
    require(cap>=37 && cap<=39 && workers>=1 && workers<=64,"Invalid budget or worker count");
    std::set<Board> words;
    if (std::string(argv[5])!="-") {
        words=verified_physical_words(argv[5],cap,[](const Board& x){return std::min(x,inverse_board(x));});
    }
    auto prices=short_intervals::after_four_crossings(cap<39);
    odd_half::Graph graph(n,prices[1][cap&1],cap);
    HalfWalks paths(graph);
    Charts charts(read_profiles(argv[1]),argv[2]);
    Check check{prices,charts,paths,words,cap};
    std::vector<CensusRow> rows(paths.roots.size());
    std::atomic<int> next{0};
    auto run=[&](){
        Board x{};
        for (;;) {
            int i=next.fetch_add(1);
            if (i>=int(paths.roots.size())) break;
            int root=paths.roots[i];
            if (paths.suffix[0][root][cap&1]) check.visit(0,root,x,rows[i]);
        }
    };
    std::vector<std::thread> team;
    for (int i=1; i<workers; ++i) team.emplace_back(run);
    run();
    for (auto& t:team) t.join();
    CensusRow result{};
    for (const auto& row:rows) for (int j=0; j<int(row.size()); ++j) result[j]+=row[j];
    require(result[traced]==paths.total[cap&1] && result[word]==words.size(),"Incomplete reflection census");
    std::cout<<"Budget "<<cap<<" roots "<<paths.roots.size()<<" ends "<<paths.ends
             <<" both signs "<<paths.total[0]+paths.total[1]<<" required sign "<<result[traced]
             <<" after nine "<<result[nine]<<" after inverse masks "<<result[inverse_masks]
             <<" inversion representatives "<<result[reps]<<" direct charts "<<result[direct]
             <<" one turn and mask "<<result[prep_mask]<<" one turn and chart "<<result[prep_chart]
             <<" verified words "<<result[word]<<'\n';
}
