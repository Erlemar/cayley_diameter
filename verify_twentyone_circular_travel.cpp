// Sort every 21-site board in a prescribed circular-travel range and sign.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"
#define WRAPPED4_NEIGHBORING_WALK_LIBRARY
#include "verify_neighboring_half_walks.cpp"

namespace travel {
using neighboring_walks::Lift;
using MaskPrices = std::array<short_intervals::Prices,2>;

int measure(int a,int b,bool deficit) {
    int delta=std::abs(a-b);
    int distance=std::min(delta,n-delta);
    return deficit ? n/2-distance : distance;
}

enum class Method { mask, chart, preliminary, open };

Method cover(const Board& pos,int cap,const MaskPrices& prices,const Charts& charts,bool check_source) {
    auto inv=inverse_board(pos);
    if ((check_source && certified_interval_mask(prices,pos,cap)) || certified_interval_mask(prices,inv,cap))
        return Method::mask;
    if (charts.alternative(pos,cap,false) || charts.alternative(inv,cap,false)) return Method::chart;
    for (const auto& board : {pos,inv}) for (int j=0; j<n; ++j) for (int d : {1,3}) {
        auto next=move(board,j,d);
        if (certified_interval_mask(prices,next,cap-1) || charts.alternative(next,cap-1,false))
            return Method::preliminary;
    }
    return Method::open;
}

struct Link { int to, cost, sign; };
using Edges=std::vector<std::vector<Link>>;

struct Check {
    const MaskPrices& prices;
    const Charts& charts;
    int cap, budget, scale, offset, slack;
    bool deficit;
    Lift graph;
    std::vector<int> order, rank;
    Edges forward, backward;
    std::array<std::vector<short>,n+1> returns;
    std::array<std::vector<int>,n+1> active;
    std::array<int,n> holes{};
    std::uint64_t inverse=0, direct=0, preliminary=0, missed=0;

    Check(const MaskPrices& p,const Charts& c,int cap_,int budget_,int scale_,int offset_,bool deficit_)
        : prices(p), charts(c), cap(cap_), budget(budget_), scale(scale_), offset(offset_),
          slack(scale*budget-n*offset), deficit(deficit_),
          graph(odd_half::Graph(n,p[1][cap%2],cap),p[0][cap%2],cap) {
        require(slack<30000,"Invalid reduced-cost allowance");
        int size=int(graph.forward.size());
        std::vector<int> weight(size), potential(size), queue(size);
        std::iota(queue.begin(),queue.end(),0);
        std::vector<bool> queued(size,true);
        for (int i=0; i<size; ++i)
            weight[i]=scale*measure(graph.omitted_site[i],n-1,deficit)-offset;
        // A feasible potential makes every link nonnegative, preserving the
        // total cost of every cycle. Check that property directly below.
        for (int k=0; !queue.empty(); ++k) {
            require(k<1000,"Travel potential did not stabilize");
            std::vector<int> next;
            for (int i : queue) queued[i]=false;
            for (int i : queue) for (auto edge : graph.forward[i]) {
                int j=edge.to, value=potential[i]+weight[j];
                if (value>=potential[j]) continue;
                potential[j]=value;
                if (!queued[j]) { queued[j]=true; next.push_back(j); }
            }
            queue.swap(next);
        }
        auto toll=[&](int i,int j){ return weight[j]+potential[i]-potential[j]; };
        for (int i=0; i<size; ++i) for (auto edge : graph.forward[i])
            require(toll(i,edge.to)>=0,"Negative reduced cost");
        if (slack<0) return;
        // A cyclic visit at i has an incoming prefix and outgoing suffix
        // of total length n for every split position.
        std::array<std::vector<int>,n+1> prefix, suffix;
        for (int t=0; t<=n; ++t) {
            prefix[t].assign(size,t ? slack+1 : 0);
            suffix[t].assign(size,t ? slack+1 : 0);
        }
        for (int t=1; t<=n; ++t) for (int i=0; i<size; ++i) for (auto edge : graph.forward[i]) {
            int j=edge.to, cost=toll(i,j);
            prefix[t][j]=std::min(prefix[t][j],prefix[t-1][i]+cost);
            suffix[t][i]=std::min(suffix[t][i],suffix[t-1][j]+cost);
        }
        std::vector<bool> inside(size,true);
        for (int i=0; i<size; ++i) for (int t=0; t<=n; ++t)
            if (prefix[t][i]+suffix[n-t][i]>slack) inside[i]=false;
        forward.resize(size);
        backward.resize(size);
        for (int i=0; i<size; ++i) if (inside[i]) for (auto e : graph.forward[i]) {
            int cost=toll(i,e.to);
            if (!inside[e.to] || cost>slack) continue;
            forward[i].push_back({e.to,cost,e.sign});
            backward[e.to].push_back({i,cost,e.sign});
        }
        order.resize(size);
        std::iota(order.begin(),order.end(),0);
        auto degree=[&](int i){ return graph.forward[i].size()*graph.backward[i].size(); };
        std::sort(order.begin(),order.end(),[&](int i,int j) {
            return degree(i)==degree(j) ? i<j : degree(i)>degree(j);
        });
        rank.resize(size);
        for (int i=0; i<size; ++i) rank[order[i]]=i;
        for (auto& row : returns) row.assign(size,short(slack+1));
    }

    void terminal(int score,int sign) {
        if ((sign<0)!=bool(cap%2)) return;
        Board pos{};
        for (int t=0; t<n; ++t) pos[(10*t+n-1)%n]=(10*t+holes[t])%n;
        int sites=0,total=0;
        for (int i=0; i<n; ++i) { sites|=1<<pos[i]; total+=measure(pos[i],i,deficit); }
        require(sites==(1<<n)-1 && total<=budget && scale*total-n*offset==score,"Inconsistent travel");
        require(odd_half::sign_of(std::vector<int>(pos.begin(),pos.end()))==sign,"Inconsistent path sign");
        switch (cover(pos,cap,prices,charts,false)) {
            case Method::mask: ++inverse; break;
            case Method::chart: ++direct; break;
            case Method::preliminary: ++preliminary; break;
            case Method::open: ++missed; break;
        }
    }

    void visit(int root,int i,int t,int score,int sign) {
        if (t==n) {
            require(i==root,"Open path");
            terminal(score,sign);
            return;
        }
        holes[t]=graph.omitted_site[i];
        for (auto e : forward[i]) if (rank[e.to]>=rank[root] &&
                                      score+e.cost+returns[n-1-t][e.to]<=slack)
            visit(root,e.to,t+1,score+e.cost,sign*e.sign);
    }

    void run() {
        constexpr int half=n/2;
        std::array<std::vector<short>,half+1> prefixes;
        std::array<std::vector<int>,half+1> prefix_sites;
        for (auto& row : prefixes) row.assign(order.size(),short(slack+1));
        for (int root : order) {
            if (forward[root].empty() || backward[root].empty()) continue;
            prefixes[0][root]=0;
            prefix_sites[0].push_back(root);
            for (int t=1; t<=half; ++t) for (int i : prefix_sites[t-1]) for (auto e : forward[i]) {
                if (rank[e.to]<rank[root]) continue;
                int cost=prefixes[t-1][i]+e.cost;
                auto& old=prefixes[t][e.to];
                if (cost>=old) continue;
                if (old==slack+1) prefix_sites[t].push_back(e.to);
                old=short(cost);
            }
            active[0].push_back(root);
            returns[0][root]=0;
            if (!prefix_sites[half].empty()) {
                for (int t=1; t<=n; ++t) for (int i : active[t-1]) for (auto e : backward[i]) {
                    if (rank[e.to]<rank[root]) continue;
                    int cost=returns[t-1][i]+e.cost;
                    if (n-t<=half && cost+prefixes[n-t][e.to]>slack) continue;
                    auto& old=returns[t][e.to];
                    if (cost>=old) continue;
                    if (old==slack+1) active[t].push_back(e.to);
                    old=short(cost);
                }
            }
            if (returns[n][root]<=slack) visit(root,root,0,0,1);
            for (int t=0; t<=n; ++t) {
                for (int i : active[t]) returns[t][i]=short(slack+1);
                active[t].clear();
            }
            for (int t=0; t<=half; ++t) {
                for (int i : prefix_sites[t]) prefixes[t][i]=short(slack+1);
                prefix_sites[t].clear();
            }
        }
        std::cout<<"Budget "<<cap<<(deficit ? " deficit " : " travel ")<<budget<<" inverse masks "<<inverse
                 <<" direct charts "<<direct<<" preliminary turns "<<preliminary<<" missed "<<missed<<std::endl;
        require(!missed,"Unsorted travel case");
    }
};

// With fewer than 21 units of antipodal deficit there is a clean seam.
// Without a central common interval, either thirteen consecutive seams
// are dirty or the clean seams form a translated equilateral triple.
struct Blocks {
    const MaskPrices& prices;
    const Charts& charts;
    int limit;
    bool triple;
    int forced;
    Board q{};
    std::array<std::array<std::uint64_t,4>,21> counts{};

    Blocks(const MaskPrices& p,const Charts& c,int budget,bool equilateral)
        : prices(p), charts(c), limit(budget), triple(equilateral), forced(triple ? 18 : 13) {}

    void visit(int i,int used,int spent,int excess,int sign) {
        if (i==n) {
            Board pos{};
            int actual=0;
            for (int j=0; j<n; ++j) {
                pos[j]=(q[j]+10)%n;
                actual+=measure(pos[j],j,true);
            }
            require(actual==spent && actual<=limit,"Incorrect antipodal excess");
            ++counts[spent][int(cover(pos,38-sign,prices,charts,true))];
            return;
        }
        int lo=std::max(0,i-10);
        if ((used&((1<<lo)-1))!=((1<<lo)-1)) return;
        int hi=std::min({n-1,i+11,i+1+limit-forced-excess,i+(limit-spent+1)/2});
        if (hi<lo) return;
        int available=((1<<(hi+1))-(1<<lo)) & ~used;
        for (int f=available; f; f&=f-1) {
            int bit=f&-f, j=__builtin_ctz(unsigned(bit)), next=used|bit;
            bool clean=next==(1<<(i+1))-1;
            if (triple && clean!=((i+1)%7==0)) continue;
            if (!triple && i<forced && clean) continue;
            int u=j-i;
            q[i]=j;
            visit(i+1,next,spent+std::max(0,2*u-1),excess+std::max(0,u-1),
                  sign^(__builtin_popcount(unsigned(used>>(j+1)))%2));
        }
    }

    void run() {
        if (limit>=forced) visit(0,0,0,0,0);
        for (int i=0; i<=limit; ++i) {
            const auto& by=counts[i];
            auto total=std::accumulate(by.begin(),by.end(),std::uint64_t(0));
            if (!total) continue;
            std::cout<<(triple ? "Equilateral" : "Long block")<<" deficit "<<i<<" tested "<<total
                     <<" masks "<<by[0]<<" charts "<<by[1]<<" preliminary "<<by[2]<<" missed "<<by[3]<<std::endl;
            require(by[3]==0,"Unsorted antipodal block");
        }
    }
};

}

#ifndef WRAPPED4_TRAVEL_LIBRARY
int main(int argc,char** argv) {
    if (argc!=5 && (argc!=6 || std::string(argv[5])!="--deficit")) {
        std::cerr<<"Pass the grid profiles, twelve-site table directory, budget, and travel limit.\n"
                 <<"Add --deficit for antipodal deficit, or use --blocks limit for the linear block proof.\n";
        return 2;
    }
    int limit=std::stoi(argv[4]);
    auto prices=short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]),argv[2]);
    if (std::string(argv[3])=="--blocks") {
        require(argc==5 && limit>=0 && limit<n,"Linear block proof requires a deficit below 21");
        for (bool triple : {false,true}) travel::Blocks(prices,charts,limit,triple).run();
        return 0;
    }
    int cap=std::stoi(argv[3]);
    require(cap>=37 && cap<=39 && limit>=0 && limit<=210,"Unexpected budget or travel range");
    const bool deficit=argc==6;
    const std::array<int,3> scales=deficit ? std::array<int,3>{9,6,14} : std::array<int,3>{1,1,5};
    const std::array<int,3> offsets=deficit ? std::array<int,3>{5,5,17} : std::array<int,3>{5,6,33};
    travel::Check check(prices,charts,cap,limit,scales[cap-37],offsets[cap-37],deficit);
    check.run();
}
#endif
