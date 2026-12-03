// Count the permutations passing all translated tests at two neighboring widths.
#define WRAPPED4_HALF_WALK_LIBRARY
#include "verify_odd_half_walks.cpp"
#include <limits>

namespace neighboring_walks {
using odd_half::Graph;
using odd_half::Paths;
using odd_half::require;
using Integer = __int128_t;

struct Counts {
    Integer all = 0, signed_sum = 0;
};
struct Link { int to, sign; };
using Links = std::vector<std::vector<Link>>;
struct Lift {
    int n;
    Links forward, backward;
    std::vector<int> omitted_site;
    std::size_t transitions = 0;

    Lift(const Graph& g, const std::vector<unsigned char>& shorter, int cap) : n(g.n) {
        struct State { int source, target, hole, sign; };
        std::vector<State> states;
        std::vector<std::vector<int>> outgoing(g.masks.size());
        for (int m=0; m<int(g.masks.size()); ++m) {
            for (const auto& edge : g.forward[m]) {
                outgoing[m].push_back(int(states.size()));
                states.push_back({m,edge.next,edge.omitted,edge.sign});
                omitted_site.push_back(__builtin_ctz(unsigned(edge.omitted)));
            }
        }
        forward.resize(states.size());
        backward.resize(states.size());
        for (int i=0; i<int(states.size()); ++i) {
            int m=g.masks[states[i].source];
            for (int j : outgoing[states[i].target]) {
                // The second hole is the last label of the first half interval.
                int last=odd_half::rotate(states[j].hole,n-g.h,n);
                if (!(m & last) || (!shorter.empty() && shorter[m^last]<=cap)) continue;
                forward[i].push_back({j,states[j].sign});
                backward[j].push_back({i,states[j].sign});
                ++transitions;
            }
        }
    }
};

struct Frontier {
    std::vector<Paths> paths;
    std::vector<int> active;
    explicit Frontier(int size) : paths(size) {}
    void clear() {
        for (int i : active) paths[i]={};
        active.clear();
    }
    void seed(int root) {
        clear();
        paths[root]={1,1};
        active.push_back(root);
    }
    void advance(const Links& links, Frontier& dest, const std::vector<int>& rank, int cutoff) const {
        dest.clear();
        for (int i : active) {
            auto p=paths[i];
            for (const auto& edge : links[i]) if (rank[edge.to]>cutoff) {
                auto& q=dest.paths[edge.to];
                if (!q.all) dest.active.push_back(edge.to);
                q.all+=p.all;
                q.signed_sum+=edge.sign*p.signed_sum;
            }
        }
    }
};

Counts join(const Frontier& a, const Frontier& b) {
    if (a.active.size()>b.active.size()) return join(b,a);
    Counts total;
    for (int i : a.active) {
        total.all+=Integer(a.paths[i].all)*b.paths[i].all;
        total.signed_sum+=Integer(a.paths[i].signed_sum)*b.paths[i].signed_sum;
    }
    return total;
}

odd_half::Totals count(const Lift& g, int workers) {
    const int size=int(g.forward.size()), half=g.n/2;
    // At most (h+1) continuations per step, through at most h+1 steps.
    Integer max_half_paths=1;
    for (int j=0; j<=half; ++j) max_half_paths*=half+1;
    require(max_half_paths<=std::numeric_limits<odd_half::Count>::max(),"Half-walk overflow");
    std::vector<int> order(size), rank(size);
    std::iota(order.begin(),order.end(),0);
    auto degree=[&](int i){ return g.forward[i].size()*g.backward[i].size(); };
    std::sort(order.begin(),order.end(),[&](int i,int j) {
        return degree(i)==degree(j) ? i<j : degree(i)>degree(j);
    });
    for (int k=0; k<size; ++k) rank[order[k]]=k;
    std::vector<Counts> totals(workers);
    std::atomic<int> next{0};
    auto worker=[&](int id) {
        std::array<Frontier,3> pool{Frontier(size),Frontier(size),Frontier(size)};
        for (;;) {
            int k=next++;
            if (k>=size) break;
            int root=order[k];
            if (g.forward[root].empty() || g.backward[root].empty()) continue;
            std::vector<Counts> first(g.n+1), rest(g.n);
            for (const auto& edge : g.forward[root]) if (edge.to==root) {
                ++first[1].all;
                first[1].signed_sum+=edge.sign;
            }
            Frontier *left=&pool[0], *right=&pool[1], *spare=&pool[2];
            left->seed(root);
            right->seed(root);
            right->advance(g.backward,*spare,rank,k);
            std::swap(right,spare);
            for (int j=1; j<=half; ++j) {
                left->advance(g.forward,*spare,rank,k);
                std::swap(left,spare);
                if (left->active.empty() || right->active.empty()) break;
                first[2*j]=join(*left,*right);
                right->advance(g.backward,*spare,rank,k);
                std::swap(right,spare);
                first[2*j+1]=join(*left,*right);
            }
            // All internal states of a first return have rank greater than k.
            // The excursion containing time zero of the cycle has j choices
            // for its time origin, even if the cycle has a smaller period.
            rest[0]={1,1};
            for (int t=1; t<g.n; ++t) for (int j=1; j<=t; ++j) {
                rest[t].all+=first[j].all*rest[t-j].all;
                rest[t].signed_sum+=first[j].signed_sum*rest[t-j].signed_sum;
            }
            for (int j=1; j<=g.n; ++j) {
                totals[id].all+=j*first[j].all*rest[g.n-j].all;
                totals[id].signed_sum+=j*first[j].signed_sum*rest[g.n-j].signed_sum;
            }
        }
    };
    std::vector<std::thread> threads;
    for (int i=1; i<workers; ++i) threads.emplace_back(worker,i);
    worker(0);
    for (auto& t : threads) t.join();
    Counts total;
    for (auto v : totals) {
        total.all+=v.all;
        total.signed_sum+=v.signed_sum;
    }
    require(total.all>=total.signed_sum && total.all>=-total.signed_sum &&
            (total.all-total.signed_sum)%2==0,"Invalid signed trace");
    return {odd_half::Wide((total.all+total.signed_sum)/2),odd_half::Wide((total.all-total.signed_sum)/2)};
}

void check_small(int n) {
    int full=(1<<n)-1, h=n/2;
    std::vector<unsigned char> shorter(full+1), longer(full+1);
    for (int m=0; m<=full; ++m) {
        longer[m]=(std::uint32_t(m+1)*2654435761u >> 28)!=0;
        shorter[m]=(std::uint32_t(m+59)*2305988711u >> 28)>2;
    }
    auto trace=count(Lift(Graph(n,longer,0),shorter,0),1);
    std::vector<int> sites(n);
    std::iota(sites.begin(),sites.end(),0);
    odd_half::Totals brute;
    do {
        bool pass=true;
        for (int i=0; i<n && pass; ++i) {
            int m=0;
            for (int j=0; j<h-1; ++j) m|=1<<sites[(i+j)%n];
            pass=shorter[odd_half::rotate(m,i,n)];
            m|=1<<sites[(i+h-1)%n];
            pass=pass && longer[odd_half::rotate(m,i,n)];
        }
        if (pass) {
            if (odd_half::sign_of(sites)>0) ++brute.even; else ++brute.odd;
        }
    } while (std::next_permutation(sites.begin(),sites.end()));
    require(trace.even==brute.even && trace.odd==brute.odd,"Labeled check failed");
    auto full_trace=count(Lift(Graph(n,{},0),{},0),1);
    odd_half::Wide factorial=1;
    for (int i=2; i<=n; ++i) factorial*=i;
    require(full_trace.even==factorial/2 && full_trace.odd==factorial/2,"Unfiltered trace failed");
    std::cout<<"n "<<n<<" asymmetric tests, even "<<odd_half::decimal(trace.even)
             <<" odd "<<odd_half::decimal(trace.odd)<<"; full trace "<<odd_half::decimal(factorial)<<"\n";
}
}

#ifndef WRAPPED4_NEIGHBORING_WALK_LIBRARY
int main(int argc,char** argv) {
    using namespace neighboring_walks;
    if (argc==2 && std::string(argv[1])=="--small") {
        for (int n : {3,5,7,9}) check_small(n);
        return 0;
    }
    if (argc!=3 || std::string(argv[1])!="--21") {
        std::cerr<<"Use --small or --21 workers\n";
        return 2;
    }
    int workers=std::stoi(argv[2]);
    require(workers>=1 && workers<=64,"Worker count out of range");
    auto prices=short_intervals::after_four_crossings(true);
    Graph graph(21,prices[1][1],39);
    Lift lift(graph,prices[0][1],39);
    auto total=count(lift,workers);
    std::cout<<"Masks "<<graph.masks.size()<<" edge states "<<lift.forward.size()
             <<" transitions "<<lift.transitions<<"\nEven "<<odd_half::decimal(total.even)
             <<" odd "<<odd_half::decimal(total.odd)<<std::endl;
    require(graph.masks.size()==22757 && lift.forward.size()==142290 && lift.transitions==835752 &&
            total.even==150385730735108ULL && total.odd==150385730734274ULL,"Unexpected 21-site trace");
}
#endif
