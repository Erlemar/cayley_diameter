// Exclude 21-site roots by comparing consecutive half intervals on a board and its inverse.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int n = 21, h = 10, half = (1 << h)-1, full = (1 << n)-1;
using Row = std::array<int,n>;
using Signatures = std::array<std::array<std::uint64_t,n>,n>;

int mod(int x) { return (x+n)%n; }
int bit(int i) { return 1 << i; }
int pop(int m) { return __builtin_popcount(unsigned(m)); }
int first(int m) { return __builtin_ctz(unsigned(m)); }
int origin(int t) { return h*t%n; }
int right(int m,int k) { return (m >> k) | ((m & (bit(k)-1)) << (n-k)); }
int left(int m,int k) { return right(m,n-k); }
void require(bool value,const char* message) { if (!value) throw std::runtime_error(message); }

struct Edge {
    int to, omitted;
    std::array<unsigned char,n> table{}, transposed{};
};

struct Node {
    int mask, mirror, outgoing;
    std::array<int,h> ends{};
    std::array<unsigned char,n> overlap{};
    std::vector<Edge> edges;
};

struct Graph {
    std::vector<int> index;
    std::vector<Node> nodes;
    explicit Graph(std::istream& input,int budget=39): index(full+1,-1) {
        require(budget>=37 && budget<=39,"Unknown signed window budget");
        const std::size_t mask_counts[]={156916,70496,22763};
        const std::size_t transition_counts[]={1400837,544155,142314};
        Node node{};
        while (input >> node.mask >> node.mirror >> node.outgoing) {
            require(node.mask >= 0 && node.mask <= full && pop(node.mask)==h,"Invalid half mask");
            require(index[node.mask]<0,"Duplicate mask");
            for (int& ends:node.ends) require(bool(input >> ends),"Incomplete endpoint table");
            index[node.mask] = int(nodes.size());
            nodes.push_back(node);
        }
        require(input.eof() && nodes.size()==mask_counts[budget-37],"Wrong signed mask count");
        std::size_t transitions = 0;
        for (auto& x:nodes) {
            require(x.mirror>=0 && x.mirror<int(nodes.size()),"Invalid mirror rank");
            for (int d=0;d<n;++d) x.overlap[d]=pop(x.mask & left(half,origin(d)));
            for (int bits=x.outgoing;bits;bits&=bits-1) {
                int k=first(bits), to=index[right(full ^ x.mask ^ bit(k),h)];
                require(to>=0 && !(x.mask & bit(k)),"Invalid omitted site");
                Edge edge{to,k};
                for (int d=0;d<n;++d) {
                    int j=origin(d), single=mod(j-1);
                    // The singleton row and column meet, or each meets one of the two halves.
                    int col=mod(k-j)<h ? 0 : 1;
                    int row=(x.mask & bit(single)) ? 0 : 1;
                    int base=5*x.overlap[d];
                    edge.table[d]=base+(k==single ? 4 : 2*col+row);
                    edge.transposed[d]=base+(k==single ? 4 : 2*row+col);
                }
                x.edges.push_back(edge);
                ++transitions;
            }
        }
        require(transitions==transition_counts[budget-37],"Wrong signed transition count");
    }
};

struct Layer {
    std::vector<int> ids, steps;
    std::vector<unsigned char> active;
    void prepare(std::size_t size) { active.assign(size,0); steps.assign(size,0); }
    void add(int id,int outgoing) {
        ids.push_back(id); active[id]=1; steps[id]=outgoing;
    }
    template<class Keep> bool retain(Keep keep) {
        auto end=std::remove_if(ids.begin(),ids.end(),[&](int id) {
            if (keep(id)) return false;
            active[id]=0;
            return true;
        });
        bool changed=end!=ids.end();
        ids.erase(end,ids.end());
        return changed;
    }
};
using Side=std::array<Layer,n>;

Row transpose(const Row& domain) {
    Row inverse{};
    for(int r=0;r<n;++r) for(int bits=domain[r];bits;bits&=bits-1)
        inverse[first(bits)] |= bit(r);
    return inverse;
}

// Result [t][u] contains the transposes of the tables on side u, viewed from t.
Signatures signatures(const Graph& graph,const Side& side) {
    Signatures result{};
    for(int u=0;u<n;++u) {
        std::array<std::uint64_t,n> seen{};
        for(int id:side[u].ids) for(const auto& edge:graph.nodes[id].edges)
            if(side[u].steps[id]&bit(edge.omitted))
                for(int d=0;d<n;++d) seen[d] |= std::uint64_t(1) << edge.transposed[d];
        for(int t=0;t<n;++t) result[t][u]=seen[mod(t-u)];
    }
    return result;
}

bool update(const Graph& graph,Side& side,Row& domain,const Signatures& other,bool& changed) {
    for(int t=0;t<n;++t) {
        auto& layer=side[t];
        int j=origin(t), inside=0, outside=0;
        for(int r=0;r<n;++r) (mod(r-j)<h ? inside : outside) |= domain[r];
        int possible=right(inside,j), mandatory=full ^ right(outside,j);
        int starts=right(domain[j],j), ends=right(domain[mod(j+h-1)],j);
        changed |= layer.retain([&](int id) {
            const auto& x=graph.nodes[id];
            if ((x.mask & ~possible) || (mandatory & ~x.mask)) return false;
            for (int bits=x.mask & starts;bits;bits&=bits-1) {
                int rank=pop(x.mask & (bit(first(bits))-1));
                if (x.ends[rank] & ends) return true;
            }
            return false;
        });
        if(layer.ids.empty()) return false;
    }
    for(int t=0;t<n;++t) {
        auto& layer=side[t];
        int j=origin(t), allowed=right(domain[mod(j-1)],j);
        std::array<std::uint64_t,n> tables;
        for(int d=0;d<n;++d) tables[d]=other[t][(t+d)%n];
        for(int id:layer.ids) {
            int old=layer.steps[id], surviving=0;
            for(const auto& edge:graph.nodes[id].edges) {
                int omitted=bit(edge.omitted);
                if(!(old & allowed & omitted) || !side[(t+1)%n].active[edge.to]) continue;
                int d=0;
                while(d<n && ((tables[d] >> edge.table[d]) & 1)) ++d;
                if(d==n) surviving |= omitted;
            }
            changed |= old!=surviving;
            layer.steps[id]=surviving;
        }
    }
    // Any actual closed walk passes through the smallest layer and returns to it.
    int start=0;
    for(int t=1;t<n;++t) if(side[t].ids.size()<side[start].ids.size()) start=t;
    std::array<std::vector<int>,n+1> reachable;
    reachable[0]=side[start].ids;
    std::vector<unsigned char> seen(graph.nodes.size()),good(graph.nodes.size()),before(graph.nodes.size());
    for(int k=0;k<n;++k) {
        int t=(start+k)%n;
        std::fill(seen.begin(),seen.end(),0);
        for(int id:reachable[k]) for(const auto& edge:graph.nodes[id].edges)
            if((side[t].steps[id] & bit(edge.omitted)) && !seen[edge.to]) {
                seen[edge.to]=1;
                reachable[k+1].push_back(edge.to);
            }
        if(reachable[k+1].empty()) return false;
    }
    for(int id:reachable[n]) good[id]=1;
    for(int k=n-1;k>=0;--k) {
        int t=(start+k)%n, j=origin(t), omissions=0;
        auto& layer=side[t];
        std::fill(before.begin(),before.end(),0);
        for(int id:reachable[k]) {
            int old=layer.steps[id], surviving=0;
            for(const auto& edge:graph.nodes[id].edges)
                if(good[edge.to]) surviving |= old & bit(edge.omitted);
            changed |= old!=surviving;
            layer.steps[id]=surviving;
            before[id]=(surviving!=0);
            omissions |= surviving;
        }
        if(!omissions) return false;
        int sites=left(omissions,j), r=mod(j-1);
        changed |= domain[r]!=sites;
        domain[r]=sites;
        changed |= layer.retain([&](int id){return before[id];});
        good.swap(before);
    }
    return true;
}

void initialize(const Graph& graph,int root,Side& forward,Side& inverse,Row& domain) {
    require(root>=0 && root<=full && graph.index[root]>=0,"Unknown root mask");
    int threshold=graph.index[root];
    const auto& initial=graph.nodes[threshold];
    require(initial.outgoing && threshold<=initial.mirror,"Mask is not a canonical root");
    for(int i=0;i<n;++i) domain[i]=(i<h ? root : full ^ root);
    for(int t=0;t<n;++t) {
        int j=origin(t), arc=left(half,j);
        forward[t].prepare(graph.nodes.size());
        inverse[t].prepare(graph.nodes.size());
        for(int id=threshold;id<int(graph.nodes.size());++id) {
            const auto& x=graph.nodes[id];
            if(!x.outgoing || x.mirror<threshold) continue;
            int absolute=left(x.mask,j);
            if((t || x.mask==root) && pop(absolute & root)==pop(arc & half))
                forward[t].add(id,x.outgoing);
            if(pop(absolute & half)==pop(arc & root)) inverse[t].add(id,x.outgoing);
        }
    }
}

bool possible(const Graph& graph,int root) {
    Side forward,inverse;
    Row domain;
    initialize(graph,root,forward,inverse,domain);
    bool changed;
    do {
        changed=false;
        if(!update(graph,forward,domain,signatures(graph,inverse),changed)) return false;
        Row backwards=transpose(domain);
        if(!update(graph,inverse,backwards,signatures(graph,forward),changed)) return false;
        domain=transpose(backwards);
    } while(changed);
    return true;
}
}

#ifndef WRAPPED4_JOINT_INTERVAL_LIBRARY
int main(int argc,char** argv) {
    require(argc==2 || (argc==3 && std::string(argv[2])=="--require-excluded"),
            "Supply the exported graph, optional --require-excluded, and one root per input line");
    std::ifstream input(argv[1]);
    require(bool(input),"Could not open graph");
    Graph graph(input);
    std::set<int> tested;
    int root,excluded=0;
    while(std::cin >> root) {
        require(tested.insert(root).second,"Duplicate root in input");
        bool open=possible(graph,root);
        std::cout << root << (open ? " unresolved" : " excluded") << '\n';
        excluded += !open;
    }
    require(std::cin.eof() && !tested.empty(),"Expected at least one canonical root");
    std::cerr << excluded << " excluded of " << tested.size() << " tested\n";
    return argc==3 && excluded!=int(tested.size()) ? 1 : 0;
}
#endif
