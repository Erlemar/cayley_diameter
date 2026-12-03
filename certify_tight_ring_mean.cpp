// Build an integer potential for the bad-window overlap graph, or print a positive cycle.
// mean LENGTH NUMERATOR DENOMINATOR WINDOWS POTENTIAL [EDGE_COUNT VERTEX_COUNT] [--outside PERIOD]
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Id = std::uint32_t;
constexpr Id none = std::numeric_limits<Id>::max();
struct Vertex {
    std::uint64_t key;
    std::array<Id,6> to{none,none,none,none,none,none};
    int period_digit = -1;
};

std::string digits(std::uint64_t key, int length) {
    std::string word(length, '0');
    for (int j=length-1; j>=0; --j) {
        word[j] += key & 7;
        key >>= 3;
    }
    return word;
}

// A predecessor edge is an edge on which a strict relaxation really occurred.
// Check each claimed cycle again, including its last-to-first overlap and exact weight.
bool positive_cycle(const std::vector<Vertex>& graph, const std::vector<Id>& pred,
                    const std::array<int,6>& cost, int discount, int length, const std::string& output) {
    std::vector<unsigned char> state(graph.size());
    for (Id start=0; start<graph.size(); ++start) {
        if (state[start]) continue;
        Id u=start;
        while (u!=none && !state[u]) { state[u]=1; u=pred[u]; }
        if (u!=none && state[u]==1) {
            std::vector<Id> cycle;
            Id v=u;
            do { cycle.push_back(v); v=pred[v]; } while (v!=u);
            std::reverse(cycle.begin(),cycle.end());
            std::int64_t total=0;
            for (std::size_t i=0;i<cycle.size();++i) {
                Id a=cycle[i], b=cycle[(i+1)%cycle.size()];
                int digit=graph[b].key & 7;
                if (graph[a].to[digit]!=b) throw std::runtime_error("Invalid predecessor edge");
                total+=cost[digit]-(graph[a].period_digit==digit ? discount : 0);
            }
            if (total>0) {
                std::ofstream out(output+".cycle");
                for (std::size_t i=0;i<cycle.size();++i)
                    out << digits(graph[cycle[i]].key,length-1)
                        << (graph[cycle[(i+1)%cycle.size()]].key & 7) << '\n';
                out.close();
                if (!out) throw std::runtime_error("Cannot write positive cycle");
                std::cout << "Positive cycle, " << cycle.size() << " edges, excess " << total
                          << ", saved to " << output << ".cycle\n";
                return true;
            }
        }
        u=start;
        while (u!=none && state[u]==1) { state[u]=2; u=pred[u]; }
    }
    return false;
}

int run(int argc,char** argv) {
    std::array<int,6> supplied_cost{};
    const bool weighted=argc>=8 && std::string(argv[argc-7])=="--weights";
    if(weighted) {
        for(int d=0;d<6;++d) {
            supplied_cost[d]=std::stoi(argv[argc-6+d]);
            if(supplied_cost[d]<-2000000 || supplied_cost[d]>2000000)
                throw std::runtime_error("Weight exceeds the supported range");
        }
        argc-=7;
    }
    std::string period;
    if (argc>=3 && std::string(argv[argc-2])=="--outside") {
        period=argv[argc-1];
        if (period.empty() || period.find_first_not_of("012345")!=std::string::npos)
            throw std::runtime_error("Invalid marked period");
        argc-=2;
    }
    if (argc!=6 && argc!=8) throw std::runtime_error(
        "Usage: mean LENGTH NUMERATOR DENOMINATOR WINDOWS POTENTIAL [EDGE_COUNT VERTEX_COUNT] [--outside PERIOD]");
    int length=std::stoi(argv[1]), p=std::stoi(argv[2]), q=std::stoi(argv[3]);
    if (length<2 || length>21 || q<=0 || p<0 || (period.empty() && p>2LL*q) || p>2000000 || q>1000000)
        throw std::runtime_error("Invalid window length or weight scale");
    std::uint64_t edges=0, want_edges=argc==8?std::stoull(argv[6]):0;
    std::uint64_t want_vertices=argc==8?std::stoull(argv[7]):0;
    if (want_vertices>=none) throw std::runtime_error("Too many vertices for 32-bit indices");
    std::vector<Vertex> graph;
    {
        std::ifstream source(argv[4]);
        if (!source) throw std::runtime_error("Cannot open windows");
        std::unordered_map<std::uint64_t,Id> index;
        if (want_vertices) {graph.reserve(want_vertices);index.reserve(want_vertices);}
        auto vertex=[&](std::uint64_t key) {
            auto found=index.find(key);
            if (found!=index.end()) return found->second;
            if (graph.size()>=none-1ULL) throw std::runtime_error("Too many vertices");
            Id i=static_cast<Id>(graph.size());
            index.emplace(key,i); graph.push_back(Vertex{key});
            return i;
        };
        auto mask=(std::uint64_t{1}<<(3*(length-1)))-1;
        std::string word;
        while (std::getline(source,word)) {
            if (!word.empty() && word.back()=='\r') word.pop_back();
            if (word.empty()) continue;
            if (int(word.size())!=length) throw std::runtime_error("Wrong window length");
            std::uint64_t code=0;
            for (char c:word) {
                if (c<'0' || c>'5') throw std::runtime_error("Invalid digit");
                code=(code<<3)+(c-'0');
            }
            Id u=vertex(code>>3),v=vertex(code&mask);
            auto& edge=graph[u].to[code&7];
            if (edge!=none) throw std::runtime_error("Duplicate directed window");
            edge=v; ++edges;
        }
        if (!source.eof()) throw std::runtime_error("Window read failed");
        for (std::size_t i=0;i<period.size();++i) {
            std::uint64_t key=0;
            for (int j=0;j<length;++j) key=(key<<3)+period[(i+j)%period.size()]-'0';
            Vertex& from=graph.at(index.at(key>>3));
            if (from.period_digit!=-1 || from.to[key&7]==none)
                throw std::runtime_error("Marked period must form a simple cycle");
            from.period_digit=key&7;
        }
    }
    if (argc==8 && (edges!=want_edges || graph.size()!=want_vertices))
        throw std::runtime_error("Window graph totals differ from the census");
    std::cerr << "Read " << edges << " unique edges and " << graph.size() << " vertices\n";
    std::array<int,6> cost{};
    const int discount=period.empty()?0:q;
    for (int d=0;d<6;++d) cost[d]=period.empty()?q*(d%3)-p:p*(d%3-1)+q;
    if(weighted) {
        if(!period.empty()) throw std::runtime_error("Choose either explicit weights or an outside period");
        cost=supplied_cost;
    }
    std::vector<std::int64_t> h(graph.size());
    std::vector<Id> pred(graph.size(),none), active(graph.size()), next;
    std::vector<unsigned char> pending(graph.size());
    std::iota(active.begin(),active.end(),Id{0});
    for (std::uint64_t round=1; !active.empty(); ++round) {
        next.clear();
        for (Id u:active) pending[u]=0;
        for (Id u:active) for (int d=0;d<6;++d) {
            Id v=graph[u].to[d];
            auto candidate=h[u]+cost[d]-(graph[u].period_digit==d ? discount : 0);
            if (v==none || h[v]>=candidate) continue;
            h[v]=candidate; pred[v]=u;
            if (!pending[v]) { next.push_back(v); pending[v]=1; }
        }
        std::cerr << "Pass " << round << ", next frontier " << next.size() << '\n';
        if (!next.empty() && ((round&(round-1))==0 || round>=graph.size()))
            if (positive_cycle(graph,pred,cost,discount,length,argv[5])) return 3;
        active.swap(next);
    }
    // This last pass is sufficient to prove the bound regardless of how h was obtained.
    for (Id u=0;u<graph.size();++u) for (int d=0;d<6;++d) {
        Id v=graph[u].to[d];
        int weight=cost[d]-(graph[u].period_digit==d ? discount : 0);
        if (v!=none && h[v]-h[u]<weight) throw std::runtime_error("Potential failed on an edge");
    }
    std::ofstream out(argv[5]);
    for (Id u=0;u<graph.size();++u) if (h[u])
        out << digits(graph[u].key,length-1) << ' ' << h[u] << '\n';
    out.close();
    if (!out) throw std::runtime_error("Cannot write potential");
    std::cout << "Verified " << edges << " edge inequalities";
    if(weighted) {
        std::cout<<" with digit weights";
        for(int t:cost)std::cout<<' '<<t;
    } else std::cout<<" at "<<p<<'/'<<q;
    std::cout<<'\n';
    return 0;
}
int main(int argc,char** argv) {
    try { return run(argc,argv); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
