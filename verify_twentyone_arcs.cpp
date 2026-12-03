// C++17. Pass shortened_grid_profiles.txt, certified by verify_shortened_grid_profiles.cpp.
#include "uniform_bridge_prices.hpp"
#include "two_cut_census.hpp"
#include <fstream>
#include <functional>
#include <map>
#include <atomic>
#include <thread>
#include <unordered_map>
#include <unordered_set>

namespace {
constexpr int n = 21, count = 1 << n, full = count-1;
using Row = std::vector<int>;
using Bits = std::vector<unsigned char>;
using Prices = std::array<std::vector<Row>,13>;
using Terminals = std::array<std::array<int,n>,2>;
using Bounds = std::array<std::array<Bits,2>,2>;

int rotate_right(int mask, int shift) {
    return (mask >> shift) | ((mask & ((1 << shift)-1)) << (n-shift));
}

Prices read_profiles(const char* file) {
    std::ifstream in(file);
    Prices prices;
    int w;
    while (in >> w) {
        if (w < 1 || w > 12) throw std::runtime_error("Invalid width");
        Row row(w+1);
        for (int& cost : row) if (!(in >> cost) || cost < 0)
            throw std::runtime_error("Incomplete profile");
        prices[w].push_back(row);
    }
    if (prices[9].size()!=8 || prices[10].size()!=3 || prices[11].size()!=6 || prices[12].size()!=27)
        throw std::runtime_error("Missing certified local profiles");
    return prices;
}

int rectangle(int a, int b) { return (a*b + uniform_bridge::toll(a,b))/3; }

Terminals terminal_prices(const Prices& prices, int a) {
    int b = n-a;
    Terminals result{};
    for (const Row& left : prices[a]) for (const Row& right : prices[b]) {
        int parity = (left[0]+right[0])%2;
        for (int e=0; e<n; ++e) {
            int value = 100;
            for (int i=std::max(0,e-b); i<=std::min(a,e); ++i) {
                int j = e-i;
                value = std::min(value,left[i]+right[j]+rectangle(a-i,j)+rectangle(i,b-j));
            }
            if (value%2 != parity) throw std::logic_error("Wrong terminal parity");
            result[parity][e] = std::max(result[parity][e],value);
        }
    }
    return result;
}

Bits mask_bounds(const Prices& prices, int a, int parity) {
    Terminals terminal = terminal_prices(prices,a);
    int goal = (1<<a)-1;
    Bits distance(count,255), bounds(count,255);
    Row queue{goal};
    distance[goal]=0;
    for (std::size_t head=0; head<queue.size(); ++head) {
        int mask=queue[head];
        for (int i=0; i<n; ++i) {
            int local=rotate_right(mask,i), w=local&15;
            for (int rotated : {(w>>1)|((w&1)<<3), ((w<<1)&15)|(w>>3)}) {
                int next=rotate_right(local^w^rotated,(n-i)%n);
                if (distance[next]==255) {
                    distance[next]=distance[mask]+1;
                    queue.push_back(next);
                }
            }
        }
    }
    if (queue.size() != (a==9 ? 293930u : 352716u)) throw std::logic_error("Incomplete binary search");
    for (int mask : queue) for (int t=0; t<n; ++t) {
        int r=distance[rotate_right(mask,t)];
        int value=r+terminal[(r+parity)%2][(n-t)%n];
        bounds[mask]=std::min<int>(bounds[mask],value);
    }
    return bounds;
}

struct Edge { int to, removed, added; };

#include "twentyone_marked_arcs.hpp"
using Marked = std::array<MarkedArcs,2>;

struct TargetCheck {
    int start, width, moves, first, last;
    Row changed;
};

using Checks = std::array<std::vector<TargetCheck>,n>;
using WindowHistory = std::array<std::array<int,2>,n>;
using WindowGraph = std::vector<std::vector<Edge>>;
struct AdditionalWindows {
    std::function<void(WindowGraph&,Bits&)> trim;
    std::function<bool(const WindowHistory&,const std::array<int,n>&,int)> possible;
    std::function<bool(int,int)> canonical{};
    std::function<bool(int,int,const std::array<int,n>&,int,const std::array<int,n>&)> inverse{};
    int workers=1;
};

Checks prepared_targets(int depth_limit,bool endpoints=false) {
    Checks checks;
    for (int width : {9,10}) {
        int goal=(1<<width)-1;
        Bits cost(count,255);
        std::vector<std::array<unsigned char,2>> marked(count);
        marked[goal]={0,static_cast<unsigned char>(width-1)};
        Row queue{goal};
        cost[goal]=0;
        for (std::size_t at=0; at<queue.size(); ++at) {
            int m=queue[at];
            if (cost[m]>=depth_limit) continue;
            for (int i=0; i<n; ++i) {
                int local=rotate_right(m,i), w=local&15;
                for (int dir : {1,3}) {
                    int rotated=dir==1 ? (w>>1)|((w&1)<<3) : ((w<<1)&15)|(w>>3);
                    int next=rotate_right(local^w^rotated,(n-i)%n);
                    if (cost[next]!=255) continue;
                    cost[next]=cost[m]+1;
                    queue.push_back(next);
                    marked[next]=marked[m];
                    for (auto& v : marked[next]) {
                        int at=(v+n-i)%n;
                        if (at<4) v=(i+(at+4-dir)%4)%n;
                    }
                }
            }
        }
        for (int m : queue) if (m!=goal) for (int j=0; j<n; ++j) {
            int when=j;
            TargetCheck test{j,width,cost[m],(j+marked[m][0])%n,(j+marked[m][1])%n,{}};
            for (int bit=0; bit<n; ++bit) if ((goal^m)&(1<<bit)) {
                int label=(bit+j)%n;
                test.changed.push_back(label);
                when=std::max(when,std::min(label,(label+n-9)%n));
            }
            if (endpoints) for (int rank : {test.first,test.last})
                when=std::max(when,std::min(rank,(rank+n-9)%n));
            checks[when].push_back(std::move(test));
        }
    }
    for (auto& v : checks) std::stable_sort(v.begin(),v.end(),
        [](const TargetCheck& a,const TargetCheck& b){ return a.moves<b.moves; });
    return checks;
}

WindowGraph build_window_graph(const Bounds& bounds, int parity, int cap, const Marked* marked,
                               Bits& active, int& starts) {
    const Bits& nine=bounds[0][parity];
    const Bits& ten=bounds[1][parity];
    WindowGraph graph(count);
    active.assign(count,0);
    starts=0;
    for (int m=0; m<count; ++m) if (nine[m] != 255 && nine[m]>cap) {
        active[m]=1;
        ++starts;
        for (int add=0; add<n; ++add) if (!(m&(1<<add))) {
            int extended=m|(1<<add);
            if (ten[extended]<=cap) continue;
            for (int drop=0; drop<n; ++drop) if (m&(1<<drop)) {
                int next=rotate_right(extended^(1<<drop),1);
                if (nine[next]<=cap) continue;
                if (marked && (!(*marked)[0].some_last(m,drop,parity,cap)
                    || (*marked)[1].bound(extended,drop,add,parity)<=cap)) continue;
                graph[m].push_back({next,drop,add});
            }
        }
    }
    for (;;) {
        Bits marks(count,0);
        for (int m=0; m<count; ++m) if (active[m]) for (const auto& e : graph[m]) {
            if (active[e.to]) { marks[m]|=1; marks[e.to]|=2; }
        }
        bool changed=false;
        for (int m=0; m<count; ++m) if (active[m] && marks[m]!=3) { active[m]=0; changed=true; }
        if (!changed) break;
    }
    return graph;
}

void exclude(const Bounds& bounds, int parity, int cap, int target_depth,
             const Marked* marked=nullptr, bool checked_endpoints=false,
             const AdditionalWindows* extra=nullptr) {
    const Checks checks=prepared_targets(target_depth);
    const Checks end_checks=checked_endpoints ? prepared_targets(target_depth,true) : Checks{};
    Bits active;
    int starts;
    WindowGraph graph=build_window_graph(bounds,parity,cap,marked,active,starts);
    if (extra) extra->trim(graph,active);
    int live=0, edges=0;
    Row roots;
    for (int m=0; m<count; ++m) if (active[m]) {
        ++live;
        for (const auto& e : graph[m]) edges += active[e.to];
        if (!extra || !extra->canonical || extra->canonical(m,m)) roots.push_back(m);
    }
    std::atomic<std::size_t> next_root{0};
    std::atomic<uint64_t> total_visits{0},total_closed{0};
    bool inverses=extra && extra->inverse;
    auto enumerate=[&]() {
        std::array<int,n> position, label;
        std::array<int,n> inverse_parts{};
        int used=0;
        auto set_rank=[&](int rank,int site) {
            used^=1<<site;
            for (int k=0; k<9; ++k) inverse_parts[(site-k+n)%n]^=1<<rank;
        };
        WindowHistory history{};
        position.fill(-1);
        label.fill(-1);
        uint64_t visits=0, closed=0;
        std::function<void(int,int,int)> extend=[&](int first,int m,int depth) {
            ++visits;
            if (depth==n) { closed += m==first; return; }
            for (const auto& e : graph[m]) {
                if (!active[e.to] || e.to<first) continue;
                if (extra && extra->canonical && !extra->canonical(first,e.to)) continue;
                if (marked && depth && (*marked)[0].bound(m,e.removed,(position[(depth+8)%n]+n-depth)%n,parity)<=cap)
                    continue;
                int i=depth, j=(depth+9)%n;
                int a=(depth+e.removed)%n, b=(depth+e.added)%n;
                bool new_a=position[i]<0, new_b=position[j]<0;
                if (new_a ? label[a]>=0 : position[i]!=a) continue;
                if (new_b ? label[b]>=0 : position[j]!=b) continue;
                position[i]=a; label[a]=i;
                position[j]=b; label[b]=j;
                history[depth]={m,m|(1<<e.added)};
                bool survives=true;
                if (inverses) {
                    if (new_a) set_rank(i,a);
                    if (new_b) set_rank(j,b);
                    survives=extra->inverse(first,depth,label,used,inverse_parts);
                }
                if (survives && extra) survives=extra->possible(history,position,depth);
                auto test_mask=[&](const TargetCheck& test) {
                    int w=test.width-9, mask=history[test.start][w];
                    for (int rank : test.changed) {
                        if (position[rank]<0) throw std::logic_error("Unassigned target in pruning test");
                        mask ^= 1<<((position[rank]+n-test.start)%n);
                    }
                    return mask;
                };
                if (survives) for (const auto& test : checks[depth]) {
                    if (test.moves+bounds[test.width-9][(parity+test.moves)%2][test_mask(test)]<=cap) { survives=false; break; }
                }
                if (survives) for (const auto& test : end_checks[depth]) {
                    int mask=test_mask(test);
                    int left=(position[test.first]+n-test.start)%n, right=(position[test.last]+n-test.start)%n;
                    if (test.moves+(*marked)[test.width-9].bound(mask,left,right,(parity+test.moves)%2)<=cap) {
                        survives=false; break;
                    }
                }
                if (marked && depth==8 && (*marked)[0].bound(history[0][0],position[0],position[8],parity)<=cap)
                    survives=false;
                if (survives) extend(first,e.to,depth+1);
                if (inverses) {
                    if (new_a) set_rank(i,a);
                    if (new_b) set_rank(j,b);
                }
                if (new_a) { position[i]=-1; label[a]=-1; }
                if (new_b) { position[j]=-1; label[b]=-1; }
            }
        };
        for (;;) {
            std::size_t i=next_root++;
            if (i>=roots.size()) break;
            extend(roots[i],roots[i],0);
        }
        total_visits+=visits;
        total_closed+=closed;
    };
    std::vector<std::thread> jobs;
    for (int i=1; extra && i<extra->workers; ++i) jobs.emplace_back(enumerate);
    enumerate();
    for (auto& job : jobs) job.join();
    auto visits=total_visits.load(), closed=total_closed.load();
    std::cout<<starts<<" initial nine-site masks, "<<live<<" recurrent-window candidates, "
             <<edges<<" retained edges, "<<visits<<" search nodes, "<<closed<<" closed paths\n";
    std::array<uint64_t,4> expected{};
    if (cap==46) expected={2672,1285,4075,17612};
    if (cap==45) expected={40189,40140,867177,43042917};
    if (cap==44) expected={107888,26647,165097,2719194};
    if (cap==43) expected={176398,55694,782397,29930106};
    if (cap==42) expected={229657,82728,1808551,19066912};
    if (closed || (expected[0] && (starts!=expected[0] || live!=expected[1] || edges!=expected[2] || visits!=expected[3])))
        throw std::logic_error("Incomplete twenty-one-site cover");
}
}

#ifndef WRAPPED4_ARC_LIBRARY
int main(int argc,char** argv) {
    if (argc!=2 && argc!=3) return 2;
    Prices prices=read_profiles(argv[1]);
    Bounds bounds;
    for (int a : {9,10}) for (int p : {0,1}) bounds[a-9][p]=mask_bounds(prices,a,p);
    if (argc==3 && std::string(argv[2])=="simple") {
        exclude(bounds,0,46,0);
        exclude(bounds,1,45,3);
        std::cout<<"Every odd permutation on 21 sites sorts within 45 moves. The diameter is at most 46.\n";
        return 0;
    }
    if (argc!=2) return 2;
    Marked marked{MarkedArcs(9,prices[12],bounds[0]),MarkedArcs(10,prices[11],bounds[1])};
    exclude(bounds,0,44,3,&marked);
    for (auto& arcs : marked) arcs.extend(40,43);
    exclude(bounds,1,43,3,&marked,true);
    std::cout<<"Every odd permutation on 21 sites sorts within 43 moves. The diameter is at most 44.\n";
    return 0;
}
#endif
