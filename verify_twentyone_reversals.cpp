// Physical sorting certificates for dihedral reversals and rotations of involutions.
#define WRAPPED4_TRAVEL_LIBRARY
#include "verify_twentyone_circular_travel.cpp"
#include <atomic>
#include <mutex>
#include <thread>

namespace reversals {
using odd_half::Graph;
using Count = std::uint64_t;

int mod(int a,int size) { return (a+2*size)%size; }
int bit(int site) { return 1<<site; }

// For P=gQ with Q an involution, the root window I=[0,h) has image M.
// Every paired i,j satisfies [i in I]=[g(j) in M] and [j in I]=[g(i) in M].
// Each edge prescribes one of Q(i)=j and Q(j)=i.
struct Geometry {
    const Graph& graph;
    const Bits& shorter;
    int cap,axis,shift;
    std::vector<int> priority, roots;
    std::array<int,n> origins{}, ranks{};

    Geometry(const Graph& g,const Bits& short_prices,int budget,int reflection,bool quotient,
             int displacement=0)
        : graph(g),shorter(short_prices),cap(budget),axis(reflection),shift(displacement),
          priority(g.masks.size()) {
        int size=g.n;
        for (int t=0;t<size;++t) {
            origins[t]=g.h*t%size;
            ranks[t]=mod(origins[t]-1,size);
        }
        std::vector<int> order(g.masks.size());
        std::iota(order.begin(),order.end(),0);
        auto degree=[&](int u){return g.forward[u].size()*g.backward[u].size();};
        std::sort(order.begin(),order.end(),[&](int a,int b){
            if (degree(a)!=degree(b)) return degree(a)<degree(b);
            return g.masks[a]<g.masks[b];
        });
        for (int k=0;k<int(order.size());++k) priority[order[k]]=quotient?k:0;
        for (int u : order) {
            if (g.forward[u].empty()) continue;
            if (quotient && shift==0) {
                int mirrored=0;
                for (int i=0;i<size;++i) if (g.masks[u]&bit(i))
                    mirrored|=bit(mod(g.h-1-i,size));
                int v=g.index[mirrored];
                if (v<0 || priority[u]>priority[v]) continue;
            }
            roots.push_back(u);
        }
    }
    int physical_site(int i) const { return mod(axis<0 ? i+shift : axis-i,graph.n); }
    int partner(int site) const { return mod(axis<0 ? site-shift : axis-site,graph.n); }
};

template<class Terminal>
struct Walker {
    const Geometry& geometry;
    Terminal& terminal;
    int fixed_limit, root=0, floor=0, fixed=0;
    std::array<int,n> mate{}, category{};
    Count closed=0;

    void visit(int t,int vertex,int used,int sign,int previous) {
        const auto& g=geometry.graph;
        if (t==g.n) {
            if (vertex==root) {
                ++closed;
                terminal(mate,sign);
            }
            return;
        }
        int i=geometry.ranks[t];
        for (auto edge : g.forward[vertex]) {
            int v=mod(geometry.origins[t]+__builtin_ctz(unsigned(edge.omitted)),g.n);
            int j=geometry.partner(v);
            if ((used&bit(v)) || geometry.priority[edge.next]<floor) continue;
            if (category[j]!=((category[i]>>1)|((category[i]&1)<<1))) continue;
            if ((mate[i]>=0 && mate[i]!=j) || (mate[j]>=0 && mate[j]!=i)) continue;
            if (t) {
                int flank=odd_half::rotate(edge.omitted,g.n-g.h,g.n);
                if (!(previous&flank) || geometry.shorter[previous^flank]<=geometry.cap) continue;
            }
            bool fresh=mate[i]<0;
            int new_fixed=(geometry.physical_site(j)==i)+(j!=i && geometry.physical_site(i)==j);
            if (fresh) { mate[i]=j; mate[j]=i; fixed+=new_fixed; }
            if (fixed<fixed_limit) visit(t+1,edge.next,used|bit(v),sign*edge.sign,g.masks[vertex]);
            if (fresh) { mate[i]=mate[j]=-1; fixed-=new_fixed; }
        }
    }
    void run(int u) {
        const auto& g=geometry.graph;
        root=u;
        floor=geometry.axis<0 ? geometry.priority[u] : 0;
        mate.fill(-1);
        for (int i=0;i<g.n;++i)
            category[i]=2*(i<g.h)+bool(g.masks[root]&bit(geometry.physical_site(i)));
        visit(0,u,0,1,0);
    }
};

// Appending a physical turn on either side preserves the metric inequality.
// cover checks both directions before testing one more preliminary turn.
bool extend(const Board& x,int cap,const travel::MaskPrices& p,const Charts& charts,int depth) {
    for (const auto& board : {x,inverse_board(x)}) for (int site=0;site<n;++site) for (int shift : {1,3}) {
        auto next=move(board,site,shift);
        if (depth==2) {
            if (travel::cover(next,cap-1,p,charts,true)!=travel::Method::open) return true;
        } else if (extend(next,cap-1,p,charts,depth-1)) return true;
    }
    return false;
}

void certify(const Geometry& geometry,const travel::MaskPrices& prices,const Charts& charts,int workers,
             const std::set<Board>& words) {
    const int cap=geometry.cap;
    const int fixed_limit=geometry.axis>=0 ? n+1 : (cap==37 ? 7 : cap==38 ? 6 : 4);
    // Closed walks, chosen sign, masks, charts, one turn, two turns, final certificate, open.
    using Tally=std::array<Count,8>;
    std::vector<Tally> counts(workers);
    std::vector<std::set<Board>> used(workers);
    std::mutex output;
    std::atomic<int> next{0};
    auto worker=[&](int id){
        auto& total=counts[id];
        auto terminal=[&](const std::array<int,n>& mate,int sign){
            if ((sign<0)!=(cap%2!=0)) return;
            ++total[1];
            Board x{};
            for (int i=0;i<n;++i) x[i]=geometry.physical_site(mate[i]);
            auto method=travel::cover(x,cap,prices,charts,true);
            if (method!=travel::Method::open) { ++total[2+int(method)]; return; }
            if (extend(x,cap,prices,charts,2)) ++total[5];
            else if (!words.empty() && words.count(x)) { used[id].insert(x); ++total[6]; }
            else if (extend(x,cap,prices,charts,3)) ++total[6];
            else {
                ++total[7];
                std::lock_guard<std::mutex> guard(output);
                std::cout<<"Retained shift "<<geometry.shift;
                for (auto value:x) std::cout<<' '<<int(value);
                std::cout<<std::endl;
            }
        };
        Walker<decltype(terminal)> walk{geometry,terminal,fixed_limit};
        for (;;) {
            int index=next++;
            if (index>=int(geometry.roots.size())) break;
            walk.run(geometry.roots[index]);
        }
        total[0]=walk.closed;
    };
    std::vector<std::thread> pool;
    for (int j=1;j<workers;++j) pool.emplace_back(worker,j);
    worker(0);
    for (auto& thread : pool) thread.join();
    std::set<Board> replayed;
    for (const auto& boards : used) replayed.insert(boards.begin(),boards.end());
    require(replayed==words,"Unused physical word");
    Tally total{};
    for (const auto& row : counts) for (int j=0;j<8;++j) total[j]+=row[j];
    std::cout<<"Cap "<<cap<<" axis "<<geometry.axis;
    if (geometry.shift) std::cout<<" shift "<<geometry.shift;
    std::cout<<" roots "<<geometry.roots.size()<<" counts";
    for (auto v : total) std::cout<<' '<<v;
    std::cout<<std::endl;
    require(total[7]==0 && std::accumulate(total.begin()+2,total.end(),Count(0))==total[1],
            "Uncovered signed board or inconsistent census");
}

Bits paired_field(const Bits& prices,int size,int shift) {
    Bits combined(prices.size());
    for (int m=0;m<int(prices.size());++m)
        combined[m]=std::min(prices[m],prices[odd_half::rotate(m,2*shift%size,size)]);
    return combined;
}

void small(int size,int axis,int shift=0) {
    int h=size/2,all=1<<size;
    Bits longer(all),shorter(all);
    for (int m=0;m<all;++m) {
        longer[m]=(std::uint32_t(m+1)*2654435761u >> 28)!=0;
        shorter[m]=(std::uint32_t(m+59)*2305988711u >> 28)>2;
    }
    auto short_field=paired_field(shorter,size,shift);
    Graph graph(size,paired_field(longer,size,shift),0);
    Geometry geometry(graph,short_field,0,axis,false,shift);
    using Pair=std::array<Count,2>;
    Pair observed{},expected{};
    auto fits=[&](const std::vector<int>& p){
        for (int t=0;t<size;++t) {
            int m=0;
            for (int j=0;j<h-1;++j) m|=bit(mod(p[(t+j)%size]-t,size));
            if (!shorter[m] || !longer[m|bit(mod(p[(t+h-1)%size]-t,size))]) return false;
        }
        return true;
    };
    auto terminal=[&](const std::array<int,n>& mate,int sign){
        std::vector<int> p(size);
        for (int i=0;i<size;++i) {
            require(mate[i]>=0 && mate[mate[i]]==i,"Incorrect involution on a closed walk");
            p[i]=geometry.physical_site(mate[i]);
        }
        require(odd_half::sign_of(p)==sign,"Incorrect closed-walk sign");
        std::vector<int> inv(size);
        for (int i=0;i<size;++i) inv[p[i]]=i;
        if (fits(p) && (!shift || fits(inv))) ++observed[sign<0];
    };
    Walker<decltype(terminal)> walker{geometry,terminal,size+1};
    for (int root : geometry.roots) walker.run(root);
    std::vector<int> p(size);
    std::iota(p.begin(),p.end(),0);
    do {
        bool reversed=true;
        for (int i=0;i<size;++i) {
            int j=geometry.partner(p[i]);
            if (p[j]!=geometry.physical_site(i)) {reversed=false;break;}
        }
        std::vector<int> inv(size);
        for (int i=0;i<size;++i) inv[p[i]]=i;
        if (reversed && fits(p) && (!shift || fits(inv))) ++expected[odd_half::sign_of(p)<0];
    } while (std::next_permutation(p.begin(),p.end()));
    require(observed==expected && (shift || (expected[0]>0 && expected[1]>0)),"Small labeled-board census disagrees");
    std::cout<<"Size "<<size<<" axis "<<axis<<" shift "<<shift<<" independent sign counts "
             <<expected[0]<<' '<<expected[1]<<'\n';
}
}

#ifndef WRAPPED4_REVERSAL_LIBRARY
int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--small") {
        for (int size : {5,7,9}) for (int axis : {-1,size/2-1}) reversals::small(size,axis);
        return 0;
    }
    if (argc==2 && std::string(argv[1])=="--small-shifts") {
        for (int size : {5,7,9}) for (int shift=1;shift<=size/2;++shift) reversals::small(size,-1,shift);
        return 0;
    }
    require(argc==6 || argc==7,"Supply profiles, table directory, budget, identity/reflection/shifts/shift=N, workers, and optional words");
    int cap=std::stoi(argv[3]),workers=std::stoi(argv[5]);
    std::string kind=argv[4];
    bool shifted=kind=="shifts" || kind.rfind("shift=",0)==0;
    require(cap>=37 && cap<=39 && workers>0 && (kind=="identity" || kind=="reflection" || shifted),"Invalid census parameters");
    auto prices=short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]),argv[2]);
    std::set<Board> words;
    if (argc==7) words=verified_physical_words(argv[6],cap,[](const Board& x){return x;});
    int first=0,last=0;
    if (shifted) {
        first=kind=="shifts" ? 1 : std::stoi(kind.substr(6));
        last=kind=="shifts" ? n/2 : first;
        require(first>=1 && last<=n/2 && (first==last || words.empty()),"Invalid shifts or word bank");
    }
    for (int shift=first;shift<=last;++shift) {
        auto short_field=reversals::paired_field(prices[0][cap%2],n,shift);
        odd_half::Graph graph(n,reversals::paired_field(prices[1][cap%2],n,shift),cap);
        reversals::Geometry geometry(graph,short_field,cap,kind=="reflection" ? 9 : -1,true,shift);
        reversals::certify(geometry,prices,charts,workers,words);
    }
}
#endif
