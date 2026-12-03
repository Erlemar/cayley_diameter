// Compute the best certified terminal cost over every route in the marked-mask graph.
// Included inside the twenty-one-site verifier, after MarkedArcs.
struct MarkedTransport {
    using Field=MarkedArcs::FailureRow;
    struct Neighbor { int target; unsigned short action; };
    struct Seed { int target,first,last; };
    int width;
    Row index, masks;
    std::vector<std::vector<Neighbor>> edges;
    std::vector<std::array<int,10>> permutations;
    std::vector<std::vector<unsigned short>> images;
    std::array<std::vector<Seed>,80> seeds;

    MarkedTransport(const MarkedArcs& marked,const std::vector<Terminals>& terminal)
        : width(marked.width),index(marked.index) {
        int w=width;
        masks.resize(marked.costs.size()/(w*w));
        for (int m=0; m<count; ++m) if (index[m]>=0) masks[index[m]]=m;
        std::map<std::array<int,10>,unsigned short> actions;
        edges.resize(masks.size());
        for (std::size_t k=0; k<masks.size(); ++k) {
            int m=masks[k], size=0;
            std::array<int,10> sites{};
            for (int a=0; a<n; ++a) if (m&(1<<a)) sites[size++]=a;
            auto& neighbors=edges[k];
            for (int start=0; start<n; ++start) {
                int line=rotate_right(m,start), v=line&15;
                for (int dir : {1,3}) {
                    int shifted=dir==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
                    int next=rotate_right(line^v^shifted,(n-start)%n);
                    std::array<int,10> perm{};
                    for (int i=0; i<w; ++i) {
                        int relative=(sites[i]+n-start)%n;
                        int to=relative<4 ? (start+(relative+4-dir)%4)%n : sites[i];
                        perm[i]=__builtin_popcount(unsigned(next&((1<<to)-1)));
                    }
                    auto entry=actions.try_emplace(perm,static_cast<unsigned short>(actions.size()));
                    if (entry.second) {
                        permutations.push_back(perm);
                        images.emplace_back(1<<w);
                        auto& table=images.back();
                        for (int set=1; set<(1<<w); ++set)
                            table[set]=table[set&(set-1)]|(1<<perm[__builtin_ctz(unsigned(set))]);
                    }
                    neighbors.push_back({index[next],entry.first->second});
                }
            }
            auto less=[](Neighbor a,Neighbor b){return std::tie(a.target,a.action)<std::tie(b.target,b.action);};
            auto same=[](Neighbor a,Neighbor b){return a.target==b.target && a.action==b.action;};
            std::sort(neighbors.begin(),neighbors.end(),less);
            neighbors.erase(std::unique(neighbors.begin(),neighbors.end(),same),neighbors.end());
        }
        int goal=(1<<w)-1;
        for (int t=0; t<n; ++t) {
            int e=(n-t)%n, mask=rotate_right(goal,e);
            for (int i=0; i<w; ++i) for (int j=0; j<w; ++j) if (i!=j) {
                int first=(t+i)%n, last=(t+j)%n;
                int l=__builtin_popcount(unsigned(mask&((1<<first)-1)));
                int r=__builtin_popcount(unsigned(mask&((1<<last)-1)));
                for (int p=0; p<2; ++p) {
                    int cost=terminal[i*w+j][p][e];
                    if (cost<=0 || cost>=int(seeds.size()) || cost%2!=p)
                        throw std::logic_error("Invalid marked terminal");
                    seeds[cost].push_back({index[mask],l,r});
                }
            }
        }
    }

    template<class Report>
    void solve(MarkedArcs& marked,int max_budget,Report report) const {
        const auto size=masks.size();
        int w=width;
        std::array<std::vector<Field>,2> seen{std::vector<Field>(size),std::vector<Field>(size)};
        std::vector<Field> frontier(size),next(size);
        for (int cap=0; cap<=max_budget; ++cap) {
            for (const auto& seed : seeds[cap]) frontier[seed.target][seed.first]|=1<<seed.last;
            auto& old=seen[cap%2];
            for (std::size_t h=0; h<size; ++h) {
                auto& row=frontier[h];
                int any=0;
                for (int i=0; i<w; ++i) {
                    row[i]&=~old[h][i];
                    old[h][i]|=row[i];
                    any|=row[i];
                }
                if (!any) continue;
                auto* prices=marked.costs.data()+h*w*w;
                for (int i=0; i<w; ++i) {
                    int bits=row[i];
                    while (bits) {
                        int j=__builtin_ctz(unsigned(bits));
                        bits&=bits-1;
                        auto& v=prices[i*w+j][cap%2];
                        v=std::min<int>(v,cap);
                    }
                }
                for (const auto& edge : edges[h]) {
                    const auto& perm=permutations[edge.action];
                    const auto& bits=images[edge.action];
                    auto& target=next[edge.target];
                    for (int i=0; i<w; ++i) target[perm[i]]|=bits[row[i]];
                }
            }
            report(cap,old);
            frontier.swap(next);
            std::fill(next.begin(),next.end(),Field{});
        }
    }
};
