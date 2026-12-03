// Enumerate all corrected c12 cycles of deficit at most three, up to insertion
// of the five-edge critical cycle. The two authenticated potentials bound every search.
#define WRAPPED4_TIGHT_DEFICIT_LIBRARY
#include "verify_tight_ring_deficit.cpp"
#include <set>
#include "tight_ring_window_sets.hpp"

constexpr unsigned width = 12;
constexpr int cutoff = 3;

std::string digits(Key value, unsigned length) {
    std::string word(length,'0');
    for (unsigned i=length; i-- > 0;) {
        word[i] += value&7;
        value >>= 3;
    }
    return word;
}

bool minimum_prefix(const std::string& word) {
    for (std::size_t i=1; i<word.size(); ++i)
        if (word.compare(0,word.size()-i,word,i,word.size()-i)>0) return false;
    return true;
}

bool necklace(const std::string& word) {
    for (std::size_t i=1; i<word.size(); ++i)
        if (word.substr(i)+word.substr(0,i)<word) return false;
    return true;
}

void first_returns(const Graph& g,int limit,const TightRingWindowSet& input) {
    // Closing with pure edges at the root preserves the deficit. Every step
    // of a first return is nonpure, so stability bounds its entire length.
    const auto length_limit=std::uint64_t(input.deficit_scale)*limit/input.off_scale;
    std::vector<std::array<Id,6>> incoming(g.vertices.size());
    std::vector<unsigned char> count(g.vertices.size());
    for (Id u=0; u<g.vertices.size(); ++u) for (Id v:g.vertices[u].next) {
        if (v==none) continue;
        require(count[v]<6,"Invalid indegree");
        incoming[v][count[v]++]=u;
    }
    std::vector<int> distance(g.vertices.size(),limit+1);
    using Item=std::pair<int,Id>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
    for (Id u:g.cycle) { distance[u]=0; queue.emplace(0,u); }
    while (!queue.empty()) {
        auto [cost,v]=queue.top(); queue.pop();
        if (cost!=distance[v]) continue;
        for (int j=0; j<count[v]; ++j) {
            Id u=incoming[v][j];
            int next=cost+g.slack(u,g.vertices[v].digit);
            if (next<distance[u]) { distance[u]=next; queue.emplace(next,u); }
        }
    }
    for (int phase=0; phase<static_cast<int>(g.cycle.size()); ++phase) {
        std::string word;
        std::function<void(Id,int)> dfs=[&](Id u,int cost) {
            for (int d=0; d<6; ++d) {
                Id v=g.vertices[u].next[d];
                if (v==none || (word.empty() && d==g.cycle_digit[phase])) continue;
                int t=cost+g.slack(u,d);
                if (t+distance[v]>limit) continue;
                word.push_back(char('0'+d));
                if (g.phase[v]>=0)
                    std::cout<<"Return "<<phase<<' '<<g.phase[v]<<' '<<t<<' '<<word<<'\n';
                else if (word.size()<length_limit) dfs(v,t);
                word.pop_back();
            }
        };
        dfs(g.cycle[phase],0);
    }
}

struct SmallCycles {
    const Graph& g;
    TightRingWindowSet input;
    std::vector<int> stability;
    struct Seed { Id u,v; std::string word; };
    std::vector<Seed> seeds;

    SmallCycles(const Graph& graph,const char* file,TightRingWindowSet dataset=window_set(false))
        :g(graph),input(dataset),stability(g.vertices.size()) {
        std::unordered_map<Key,int> values;
        std::ifstream source(file);
        std::string w;
        int k;
        while (source>>w>>k) require(values.emplace(code(w,width-1),k).second,"Duplicate potential entry");
        require(source.eof() && values.size()==input.stability_rows,"Incomplete stability potential");
        for (Id u=0; u<g.vertices.size(); ++u) {
            auto found=values.find(g.vertices[u].word);
            if (found!=values.end()) {
                stability[u]=found->second;
                values.erase(found);
            }
        }
        require(values.empty(),"Potential vertex missing from the graph");
        for (Id u=0; u<g.vertices.size(); ++u) for (int d=0; d<6; ++d) {
            Id v=g.vertices[u].next[d];
            if (v==none) continue;
            bool cycle=g.phase[u]>=0 && g.cycle_digit[g.phase[u]]==d;
            require(loss(u,v,d)+input.off_scale*int(cycle)>=0,"Invalid stability inequality");
            if (g.phase[u]>=0 || g.phase[v]>=0) continue;
            std::string s=digits((g.vertices[u].word<<3)|d,width);
            if (minimum_prefix(s)) seeds.push_back({u,v,std::move(s)});
        }
    }
    int loss(Id u,Id v,int d) const { return stability[v]-stability[u]+input.deficit_scale*(1-d%3)-input.off_scale; }

    void run(int a,int delta) const {
        std::set<std::string> closed;
        const int available=input.deficit_scale*delta-input.off_scale*a;
        for (const Seed& seed:seeds) {
            std::string word=seed.word;
            if (a<static_cast<int>(width)) {
                for (int j=a; j<int(width) && !word.empty(); ++j)
                    if (word[j]!=word[j%a]) word.clear();
                if (word.empty()) continue;
                word.resize(a);
            }
            int b=0;
            for (char c:word) b+=(c-'0')%3;
            std::function<void(Id,int,int,int)> dfs=[&](Id u,int gap,int s,int t) {
                int remaining=a-int(word.size());
                if (s>delta || t>available || gap>a-delta || gap+2*remaining<a-delta) return;
                if (!remaining) {
                    if (!necklace(word)) return;
                    // The initial twelve digits contributed the first edge. Append
                    // exactly the remaining a-1 edges, including the wraparound.
                    int unforced=std::max(0,a-int(width));
                    for (int j=1+unforced; j<a; ++j) {
                        int d=word[(j+width-1)%a]-'0';
                        u=g.vertices[u].next[d];
                        if (u==none || g.phase[u]>=0) return;
                    }
                    require(u==seed.u,"Cyclic windows failed to return to their initial prefix");
                    closed.insert(word);
                    return;
                }
                for (int d=word.front()-'0'; d<6; ++d) {
                    Id v=g.vertices[u].next[d];
                    if (v==none || g.phase[v]>=0) continue;
                    word.push_back(char('0'+d));
                    if (minimum_prefix(word)) dfs(v,gap+d%3,s+g.slack(u,d),t+loss(u,v,d));
                    word.pop_back();
                }
            };
            int d=seed.word.back()-'0';
            dfs(seed.v,b,g.slack(seed.u,d),loss(seed.u,seed.v,d));
        }
        for (const auto& w:closed) std::cout<<"Outside "<<a<<' '<<delta<<' '<<w<<'\n';
        std::cerr<<"Outside length "<<a<<" deficit "<<delta<<" necklaces "<<closed.size()<<std::endl;
    }
};

#ifndef WRAPPED4_SMALL_CYCLES_LIBRARY
int main(int argc,char**argv) {
    try {
        const auto input=window_set(remove_round_one_flag(argc,argv));
        bool returns=argc==6 && std::string(argv[4])=="--returns";
        require(argc==4 || returns,"Supply uncompressed c12, H12, stability potential and optional --returns LIMIT");
        int limit=returns?std::stoi(argv[5]):cutoff;
        require(limit>=1 && limit<std::numeric_limits<int>::max(),"Invalid deficit limit");
        Graph g(width,"12413",argv[1],argv[2],input.edges,input.vertices);
        SmallCycles check(g,argv[3],input);
        first_returns(g,limit,input);
        if(returns)return 0;
        for (int d=1; d<=cutoff; ++d)
            for (int a=d+1; a<=input.outside_length_limit(d); ++a) check.run(a,d);
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
#endif
