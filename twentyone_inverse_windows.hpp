// In a minimum representative, all nine-rank windows of the inverse and
// their reflections must survive and have mask at least the root mask.
struct InverseWindows {
    static constexpr int early=5, red=(1<<9)-1;
    struct Table {
        int bits, types, patterns;
        Row maxima;
        int group(int start,int quota,int pattern) const { return (10*start+quota)*patterns+pattern; }
        int type(int rank) const {
            if (rank<bits) return rank;
            if (rank>=9 && rank<9+bits) return bits+rank-9;
            return 2*bits+(rank>=9);
        }
        int pattern(int m) const {
            int mask=(1<<bits)-1;
            return (m&mask)|(((m>>9)&mask)<<bits);
        }
    };
    std::array<Table,early> tables;
    Row index, reflected;
    std::vector<std::array<int,9>> edges;
    std::array<int,n> arc;
    std::array<std::array<int,2>,n> unassigned;
    std::array<std::array<std::array<Row,13>,2>,n> choices;

    static int rank_at(int m,int site) { return __builtin_popcount(unsigned(m&((1<<site)-1))); }

    explicit InverseWindows(const WindowGraph& graph):index(count,-1),reflected(count) {
        for (int m=1; m<count; ++m) {
            int i=__builtin_ctz(unsigned(m));
            reflected[m]=reflected[m&(m-1)]|(1<<((8-i+n)%n));
        }
        for (int m=0; m<count; ++m) if (!graph[m].empty()) {
            index[m]=int(edges.size());
            auto& row=edges.emplace_back();
            for (const auto& e : graph[m]) row[rank_at(m,e.removed)]|=1<<e.added;
        }
        int known=0;
        for (int d=0; d<n; ++d) {
            arc[d]=rotate_right(red,(n-d)%n);
            known|=(1<<d)|(1<<((d+9)%n));
            for (int c=0; c<2; ++c) {
                int missing=(c==0 ? red : full^red)&~known;
                unassigned[d][c]=missing;
                for (int set=missing;; set=(set-1)&missing) {
                    choices[d][c][__builtin_popcount(unsigned(set))].push_back(set);
                    if (!set) break;
                }
            }
        }
        for (int d=0; d<early; ++d) {
            auto& t=tables[d];
            t.bits=d+1; t.types=2*t.bits+2; t.patterns=1<<(2*t.bits);
            t.maxima.resize(n*10*t.patterns*t.types*t.types,-1);
        }
        for (int j=0; j<n; ++j) for (int m=0; m<count; ++m) {
            if (index[m]<0 || index[reflected[m]]<0) continue;
            int mask=rotate_right(m,(n-j)%n), quota=__builtin_popcount(unsigned(mask&red));
            std::array<int*,early> rows;
            int types[early][n];
            for (int d=0; d<early; ++d) {
                const auto& t=tables[d];
                int g=t.group(j,quota,t.pattern(mask));
                rows[d]=tables[d].maxima.data()+g*t.types*t.types;
                for (int i=0; i<n; ++i) types[d][i]=t.type((j+i)%n);
            }
            for (const Edge& e : graph[m]) if (index[reflected[e.to]]>=0) {
                int bound=std::min({m,reflected[m],e.to,reflected[e.to]});
                for (int d=0; d<early; ++d) {
                    int l=types[d][e.removed], r=types[d][e.added];
                    int& maximum=rows[d][l*tables[d].types+r];
                    maximum=std::max(maximum,bound);
                }
            }
        }
    }

    bool canonical(int root,int m) const { return reflected[m]>=root && index[reflected[m]]>=0; }

    bool possible(int root,int d,const std::array<int,n>& labels,int used,
                  const std::array<int,n>& known) const {
        if (d<early) {
            const auto& t=tables[d];
            for (int j=0; j<n; ++j) {
                auto type=[&](int site){return labels[site]>=0 ? t.type(labels[site]) : 2*t.bits+!(root&(1<<site));};
                int quota=__builtin_popcount(unsigned(root&arc[j]));
                int group=t.group(j,quota,t.pattern(known[j]));
                if (t.maxima[(group*t.types+type(j))*t.types+type((j+9)%n)]<root) return false;
            }
            return true;
        }
        for (int j=0; j<n; ++j) {
            int remaining=arc[j]&~used;
            const auto& r=choices[d][0][__builtin_popcount(unsigned(remaining&root))];
            const auto& b=choices[d][1][__builtin_popcount(unsigned(remaining&~root))];
            int next=(j+9)%n;
            if (r.size()*b.size()>std::size_t(labels[j]>=0 && labels[next]>=0 ? 90 : 24)) continue;
            auto options=[&](int site) {
                int ranks=labels[site]>=0 ? 1<<labels[site] : unassigned[d][!(root&(1<<site))];
                return rotate_right(ranks,j);
            };
            int left=options(j), right=options(next);
            bool any=false;
            for (int x : r) {
                for (int y : b) {
                    int m=rotate_right(known[j]|x|y,j);
                    if (m<root || index[m]<0 || !canonical(root,m)) continue;
                    int available=left&m;
                    while (available) {
                        int i=__builtin_ctz(unsigned(available));
                        available&=available-1;
                        if (edges[index[m]][rank_at(m,i)]&right) { any=true; break; }
                    }
                    if (any) break;
                }
                if (any) break;
            }
            if (!any) return false;
        }
        return true;
    }
};
