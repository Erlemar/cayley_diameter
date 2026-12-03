// Subdivide a canonical 21-site root using necessary conditions on a bijection.
#define WRAPPED4_JOINT_INTERVAL_LIBRARY
#include "verify_twentyone_joint_intersections.cpp"
#include <numeric>

#ifdef WRAPPED4_SUBDIVISION_CHARTS
void initialize_leaf_charts(const char*,const char*);
bool physical_leaf_covered(const std::array<int,21>&);
#endif

namespace {
struct State {
    Side forward, inverse;
    Row domain;
};

// Find a perfect matching. A nonmatching edge extends to a perfect matching
// exactly when its endpoints are joined by an alternating cycle.
bool augment(int r,const Row& domain,Row& owner,int& visited) {
    for(int bits=domain[r] & ~visited;bits;bits&=bits-1) {
        int c=first(bits);
        if(visited & bit(c)) continue;
        visited |= bit(c);
        if(owner[c]<0 || augment(owner[c],domain,owner,visited)) {
            owner[c]=r;
            return true;
        }
    }
    return false;
}

struct Cell { int ranks=0,sites=0; };
bool matching(Row& domain,std::vector<Cell>& cells,bool& changed) {
    Row owner;
    owner.fill(-1);
    for(int r=0;r<n;++r) {
        int visited=0;
        if(!augment(r,domain,owner,visited)) return false;
    }
    Row reach{};
    for(int r=0;r<n;++r) for(int bits=domain[r];bits;bits&=bits-1)
        reach[r] |= bit(owner[first(bits)]);
    for(int k=0;k<n;++k) for(int r=0;r<n;++r)
        if(reach[r]&bit(k)) reach[r] |= reach[k];
    int pending=full;
    while(pending) {
        int r=first(pending);
        Cell cell;
        for(int s=0;s<n;++s) if((reach[r]&bit(s)) && (reach[s]&bit(r)))
            cell.ranks |= bit(s);
        for(int c=0;c<n;++c) if(cell.ranks & bit(owner[c])) cell.sites |= bit(c);
        for(int bits=cell.ranks;bits;bits&=bits-1) {
            auto& row=domain[first(bits)];
            changed |= (row & ~cell.sites)!=0;
            row &= cell.sites;
        }
        cells.push_back(cell);
        pending &= ~cell.ranks;
    }
    return true;
}

bool window_domains(const Graph& g,Side& side,Row& domain,const std::vector<Cell>& cells,bool& change) {
    for(int t=0;t<n;++t) {
        const int j=origin(t), arc=left(half,j), last=mod(j+h-1);
        Row local{}, need{};
        for(unsigned k=0;k<cells.size();++k) {
            local[k]=right(cells[k].sites,j);
            need[k]=pop(cells[k].ranks & arc);
        }
        int starts=right(domain[j],j), ends=right(domain[last],j);
        int any=0, every=full, left_ends=0, right_ends=0;
        auto& layer=side[t];
        change |= layer.retain([&](int id) {
            const auto& x=g.nodes[id];
            // The last cell's equation follows from the other counts.
            for(unsigned k=0;k+1<cells.size();++k)
                if(pop(x.mask & local[k])!=need[k]) return false;
            int firsts=0,lasts=0;
            for(int bits=x.mask & starts;bits;bits&=bits-1) {
                int b=bits&-bits;
                int options=x.ends[pop(x.mask & (b-1))] & ends;
                if(options) { firsts |= b; lasts |= options; }
            }
            if(!firsts) return false;
            left_ends |= firsts; right_ends |= lasts;
            any |= x.mask; every &= x.mask;
            return true;
        });
        if(layer.ids.empty()) return false;
        int inside=left(any,j), outside=full ^ left(every,j);
        for(int r=0;r<n;++r) {
            int allowed=(arc & bit(r)) ? inside : outside;
            if(r==j) allowed &= left(left_ends,j);
            if(r==last) allowed &= left(right_ends,j);
            int old=domain[r];
            domain[r] &= allowed;
            if(!domain[r]) return false;
            change |= old!=domain[r];
        }
    }
    return true;
}

bool same_side(const Graph& g,Side& side,bool& changed) {
    // An image preserves the cardinality of every intersection of two arcs.
    // Checking the smallest layers first also makes this implication inexpensive.
    for(int t=0;t<n;++t) {
        if(side[t].ids.size()>8) continue;
        for(int u=0;u<n;++u) if(u!=t) {
            int shift=mod(origin(t)-origin(u));
            int required=pop(left(half,shift) & half);
            std::array<int,8> options{};
            int count=0;
            for(int id:side[t].ids) options[count++]=left(g.nodes[id].mask,shift);
            auto& layer=side[u];
            changed |= layer.retain([&](int id) {
                int m=g.nodes[id].mask;
                for(int k=0;k<count;++k) if(pop(m & options[k])==required) return true;
                return false;
            });
            if(layer.ids.empty()) return false;
        }
    }
    return true;
}

bool propagate(const Graph& g,State& s) {
    bool changed;
    do {
        changed=false;
        std::vector<Cell> cells;
        if(!matching(s.domain,cells,changed) || !window_domains(g,s.forward,s.domain,cells,changed)
                || !same_side(g,s.forward,changed)) return false;
        if(!update(g,s.forward,s.domain,signatures(g,s.inverse),changed)) return false;
        for(auto& c:cells) std::swap(c.ranks,c.sites);
        Row backwards=transpose(s.domain);
        if(!window_domains(g,s.inverse,backwards,cells,changed) || !same_side(g,s.inverse,changed))
            return false;
        if(!update(g,s.inverse,backwards,signatures(g,s.forward),changed)) return false;
        s.domain=transpose(backwards);
    } while(changed);
    return true;
}

struct Decision {
    bool inverse=false, window=false;
    int index=-1;
    std::vector<int> options;
};
Decision choose(const Graph& g,const State& s) {
    Decision best;
    int bound=n+1;
    for(bool reverse:{false,true}) {
        const auto& side=reverse ? s.inverse : s.forward;
        for(int t=0;t<n;++t) {
            int count=int(side[t].ids.size());
            if(count<=1 || count>=bound) continue;
            bound=count;
            best={reverse,true,t,{}};
            for(int id:side[t].ids) best.options.push_back(left(g.nodes[id].mask,origin(t)));
        }
    }
    for(bool reverse:{false,true}) {
        Row domain=reverse ? transpose(s.domain) : s.domain;
        for(int r=0;r<n;++r) {
            int count=pop(domain[r]);
            if(count<=1 || count>=bound) continue;
            bound=count;
            best={reverse,false,r,{}};
            for(int bits=domain[r];bits;bits&=bits-1) best.options.push_back(bits & -bits);
        }
    }
    return best;
}

#ifdef WRAPPED4_BALANCED_SPLITS
Decision balanced_choice(const Graph& graph,State& state) {
    auto best=choose(graph,state);
    if(best.index<0) return best;
    std::vector<Cell> cells;
    bool changed=false;
    require(matching(state.domain,cells,changed) && !changed,"Unstable split domain");
    auto binomial=[](int size,int chosen) {
        int value=1;
        for(int i=1;i<=chosen;++i) value=value*(size-i+1)/i;
        return value;
    };
    auto reduction=[&](bool inverse,bool window,int index) {
        int arc=window ? left(half,origin(index)) : bit(index);
        int value=1;
        for(auto cell:cells) {
            int m=inverse ? cell.sites : cell.ranks;
            value *= binomial(pop(m),pop(m&arc));
        }
        return value;
    };
    int saving=reduction(best.inverse,best.window,best.index);
    for(bool inverse:{false,true}) {
        const auto& side=inverse ? state.inverse : state.forward;
        for(int t=0;t<n;++t) {
            auto count=side[t].ids.size();
            if(count<2 || count>64) continue;
            const int gain=reduction(inverse,true,t);
            // Each child has at most 1/gain of the parent componentwise
            // factorial bound. The extra factor favors smaller search trees.
            auto old=best.options.size();
            if(gain*old*old<=saving*count*count) continue;
            best={inverse,true,t,{}};
            for(int id:side[t].ids) best.options.push_back(left(graph.nodes[id].mask,origin(t)));
            saving=gain;
        }
    }
    return best;
}
#endif

void restrict_to(Row& domain,const Decision& d,int option) {
    if(d.inverse) domain=transpose(domain);
    if(d.window) {
        int arc=left(half,origin(d.index));
        for(int r=0;r<n;++r) domain[r] &= (arc & bit(r)) ? option : (full ^ option);
    } else {
        domain[d.index] &= option;
    }
    if(d.inverse) domain=transpose(domain);
}

bool odd_assignment(const Row& domain) {
    int occupied=0,sign=0;
    for(int bits:domain) {
        require(pop(bits)==1 && !(occupied & bits),"Invalid complete matching");
        sign ^= pop(occupied >> first(bits))%2;
        occupied |= bits;
    }
    return sign!=0;
}

struct Search {
    const Graph& graph;
    int limit,threshold,leaf_limit,visits=0;
    unsigned long long assignments=0,charts=0;

    bool fits_walk(const Row& positions) const {
        int m=0;
        for(int r=0;r<h;++r) m |= bit(positions[r]);
        for(int j=0;j<n;++j) {
            int relative=right(m,j), id=graph.index[relative];
            if(id<threshold) return false;
            const auto& x=graph.nodes[id];
            int a=mod(positions[j]-j), b=mod(positions[mod(j+h-1)]-j);
            int omitted=mod(positions[mod(j-1)]-j);
            if(x.mirror<threshold || !(x.outgoing & bit(omitted))
                    || !(x.ends[pop(relative & (bit(a)-1))] & bit(b))) return false;
            m ^= bit(positions[j]) | bit(positions[mod(j+h)]);
        }
        return true;
    }

    bool enumerate(const Row& domain,const Row& order,int depth,int used,Row& pos) {
        if(depth<n) {
            int r=order[depth];
            for(int bits=domain[r]&~used;bits;bits&=bits-1) {
                pos[r]=first(bits);
                if(!enumerate(domain,order,depth+1,used|bit(pos[r]),pos)) return false;
            }
            return true;
        }
        ++assignments;
        int seen=0,parity=0;
        Row inverse{};
        for(int r=0;r<n;++r) {
            inverse[pos[r]]=r;
            parity ^= pop(seen >> pos[r])%2;
            seen |= bit(pos[r]);
        }
        if(!parity || !fits_walk(pos) || !fits_walk(inverse)) return true;
#ifdef WRAPPED4_SUBDIVISION_CHARTS
        ++charts;
        return physical_leaf_covered(pos);
#else
        return false;
#endif
    }

    bool small_enough(Row& domain,Row& order) const {
        if(!leaf_limit) return false;
        std::vector<Cell> cells;
        bool changed=false;
        require(matching(domain,cells,changed) && !changed,"Expected matching stability");
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int x,int y){return pop(domain[x])<pop(domain[y]);});
        long long bound=1;
        for(const auto& c:cells) {
            int remaining=pop(c.ranks);
            for(int r:order) if(c.ranks & bit(r)) {
                bound *= std::min(remaining--,pop(domain[r]));
                if(bound>leaf_limit) return false;
            }
        }
        return true;
    }

    bool excluded(State& state) {
        if(visits==limit) return false;
        ++visits;
        if(!propagate(graph,state)) return true;
        Row order{},pos{};
        if(small_enough(state.domain,order)) return enumerate(state.domain,order,0,0,pos);
#ifdef WRAPPED4_BALANCED_SPLITS
        auto decision=balanced_choice(graph,state);
#else
        auto decision=choose(graph,state);
#endif
        if(decision.index<0) return !odd_assignment(state.domain);
        for(int option:decision.options) {
            if(visits==limit) return false;
            State child=state;
            restrict_to(child.domain,decision,option);
            if(!excluded(child)) return false;
        }
        return true;
    }
};

void check_matchings() {
    int tested=0;
    for(int width=1;width<=4;++width) {
        int block=bit(width)-1;
        for(int packed=0;packed<bit(width*width);++packed) {
            Row domains{},expected{};
            for(int r=0;r<n;++r) {
                domains[r]=r<width ? ((packed>>(width*r)) & block) : bit(r);
                if(r>=width) expected[r]=bit(r);
            }
            std::array<int,4> permutation{0,1,2,3};
            bool exists=false;
            do {
                bool works=true;
                for(int r=0;r<width;++r) works &= bool(domains[r]&bit(permutation[r]));
                if(works) {
                    exists=true;
                    for(int r=0;r<width;++r) expected[r] |= bit(permutation[r]);
                }
            } while(std::next_permutation(permutation.begin(),permutation.begin()+width));
            std::vector<Cell> cells;
            bool changed=false;
            require(matching(domains,cells,changed)==exists,"Wrong matching existence");
            if(exists) require(domains==expected,"Wrong set of supported matching edges");
            ++tested;
        }
    }
    std::cout<<tested<<" labeled bipartite graphs checked\n";
}
}

#ifndef WRAPPED4_ROOT_SUBDIVISION_LIBRARY
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--small") { check_matchings(); return 0; }
    if(argc==3 && std::string(argv[2])=="--controls") {
        std::ifstream input(argv[1]);
        require(bool(input),"Could not open graph");
        Graph graph(input);
        int root,total=0;
        while(std::cin>>root) {
            State s;
            initialize(graph,root,s.forward,s.inverse,s.domain);
            Row observed{};
            for(int site=0;site<n;++site) {
                int r;
                require(bool(std::cin>>r) && r>=0 && r<n && !observed[r],"Invalid positive control");
                observed[r]=bit(site);
                s.domain[r] &= observed[r];
            }
            require(propagate(graph,s) && s.domain==observed && odd_assignment(observed),
                    "An observed odd walk was discarded");
            ++total;
        }
        require(std::cin.eof() && total>0,"Expected actual odd walks");
        std::cout<<total<<" reconstructed odd walks survived every constraint\n";
        return 0;
    }
    require(argc==3 || argc==4 || argc==6,"Pass graph, node limit, optional matching limit and chart paths");
    const int limit=std::stoi(argv[2]);
    require(limit>0,"The node limit must be positive");
    int leaf_limit=argc>=4 ? std::stoi(argv[3]) : 0;
    require(leaf_limit>=0,"The matching limit must be nonnegative");
#ifdef WRAPPED4_SUBDIVISION_CHARTS
    require(argc==6 && leaf_limit>0,"Supply the local profile file and table directory for physical checks");
    initialize_leaf_charts(argv[4],argv[5]);
#else
    require(argc<6,"Build with WRAPPED4_SUBDIVISION_CHARTS for physical checks");
#endif
    std::ifstream input(argv[1]);
    require(bool(input),"Could not open graph");
    Graph graph(input);
    std::set<int> tested;
    int root,excluded=0;
    while(std::cin>>root) {
        require(tested.insert(root).second,"Duplicate root");
        State s;
        initialize(graph,root,s.forward,s.inverse,s.domain);
        Search search{graph,limit,graph.index[root],leaf_limit};
        bool closed=search.excluded(s);
        std::cout<<root<<' '<<(closed ? "excluded" : "unresolved")<<' '<<search.visits;
        if(leaf_limit) std::cout<<' '<<search.assignments<<' '<<search.charts;
        std::cout<<std::endl;
        excluded+=closed;
    }
    require(std::cin.eof() && !tested.empty(),"Expected a root list");
    std::cerr<<excluded<<" excluded of "<<tested.size()<<" tested\n";
}
#endif
