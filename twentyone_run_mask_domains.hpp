// Forward and inverse ten-label windows on a partially assigned permutation.
struct RunMaskDomains {
    struct Entry {int sites,relative;};
    struct Scope {int arc,origin;bool inverse;std::vector<Entry> initial;};
    struct Active {std::vector<Entry> values;int any_in=0,any_out=0;};
    std::array<Scope,2*n> scopes;
    std::array<std::array<Active,2*n>,n+1> layers;
    std::array<int,2*n> priority{};
    std::array<int,n> allowed{},incoming{};
    void build(const AgreeingRun& test,int assigned,int used) {
        for(int i=0;i<2*n;++i){
            bool inverse=i>=n;
            int o=i%n,fixed=inverse?used:assigned,free=full^(inverse?assigned:used);
            const auto& p=inverse?test.labels:test.pos;
            auto& row=scopes[i];
            row.arc=left(1023,o);row.origin=o;row.inverse=inverse;row.initial.clear();
            int force=0;
            for(int bits=fixed&row.arc;bits;)force|=bit(p[next(bits)]);
            for(int sub=free;;sub=(sub-1)&free){
                int m=force|sub;
                if(pc(m)==10){
                    int relative=right(m,o),idx=test.index[relative];
                    if(idx>=0 && test.graph[idx].next && test.possible(relative,o,p))
                        row.initial.push_back({m,relative});
                }
                if(!sub)break;
            }
            priority[i]=i;
        }
        std::stable_sort(priority.begin(),priority.end(),[&](int a,int b){
            return scopes[a].initial.size()<scopes[b].initial.size();
        });
    }
    static void clear(Active& dst){dst.values.clear();dst.any_in=dst.any_out=0;}
    static void add(Active& dst,const Entry& e) {
        dst.values.push_back(e);dst.any_in|=e.sites;dst.any_out|=full^e.sites;
    }
    bool start(int main,int root) {
        int rank_arc=left(1023,main);
        for(int j:priority){
            const auto& s=scopes[j];auto& dst=layers[0][j];clear(dst);
            int cut=s.inverse?rank_arc:root,need=pc(s.arc&(s.inverse?root:rank_arc));
            for(const Entry& e:s.initial)if(pc(e.sites&cut)==need)add(dst,e);
            if(dst.values.empty())return false;
        }
        return true;
    }
    // Keep every possible mask at the chosen cut and search the partial
    // permutation once. Forward and inverse windows must agree on how many
    // arrows link their arcs. Two neighboring windows share nine images.
    bool start_unfixed() {
        auto& rows=layers[0];
        for(int i=0;i<2*n;++i) {
            clear(rows[i]);
            for(const Entry& e:scopes[i].initial)add(rows[i],e);
            if(rows[i].values.empty())return false;
        }
        for(int round=0;round<4;++round) {
            std::array<std::array<unsigned,n>,2*n> counts{};
            for(int i=0;i<2*n;++i)
                for(const Entry& e:rows[i].values)
                    for(int j=0;j<n;++j)
                        counts[i][j]|=1u<<pc(e.sites&scopes[j].arc);
            bool changed=false;
            auto retain=[&](int i,auto compatible) {
                auto& row=rows[i];
                auto end=std::remove_if(row.values.begin(),row.values.end(),
                                        [&](const Entry& e){return !compatible(e);});
                if(end!=row.values.end()) {
                    changed=true;
                    row.values.erase(end,row.values.end());
                    row.any_in=row.any_out=0;
                    for(const Entry& e:row.values) {
                        row.any_in|=e.sites;
                        row.any_out|=full^e.sites;
                    }
                }
                return !row.values.empty();
            };
            for(int i=0;i<2*n;++i) {
                int opposite=i<n?n:0, o=i%n;
                if(!retain(i,[&](const Entry& e){
                    for(int j=0;j<n;++j)
                        if(!(counts[opposite+j][o]&(1u<<pc(e.sites&scopes[j].arc))))return false;
                    return true;
                }))return false;
            }
            for(int i:priority)for(int delta:{-1,1}) {
                int j=i-i%n+norm(i%n+delta);
                if(!retain(i,[&](const Entry& e){
                    for(const Entry& other:rows[j].values)
                        if(pc(e.sites&other.sites)==9)return true;
                    return false;
                }))return false;
            }
            if(!changed)break;
        }
        return true;
    }
    bool step(const AgreeingRun& test,int depth,int rank,int site) {
        for(int j:priority){
            const auto& s=scopes[j];
            int r=s.inverse?site:rank,x=s.inverse?rank:site,o=s.origin,relative=norm(r-o);
            const auto& p=s.inverse?test.labels:test.pos;
            bool inside=bool(s.arc&bit(r));
            bool marked=relative==0 || relative==9 || relative==10 || relative==20;
            auto get=[&](int z){int v=p[norm(o+z)];return v<0?-1:norm(v-o);};
            int a=-1,b=-1,c=-1,z=-1;
            if(marked){a=get(0);b=get(9);c=get(10);z=get(-1);}
            auto& dst=layers[depth+1][j];clear(dst);
            for(const Entry& e:layers[depth][j].values){
                if(bool(e.sites&bit(x))!=inside)continue;
                if(marked && !test.partial_marks->permits(e.relative,a,b,c,z))continue;
                add(dst,e);
            }
            if(dst.values.empty())return false;
        }
        return true;
    }
    // Distinct remaining ranks must have distinct sites in the surviving domains.
    static bool augment(int r,const std::array<int,n>& domains,std::array<int,n>& owner,int& seen) {
        for(int sites=domains[r]&~seen;sites;sites&=~seen){
            int x=next(sites);seen|=bit(x);
            if(owner[x]<0 || augment(owner[x],domains,owner,seen)){owner[x]=r;return true;}
        }
        return false;
    }
    int choose(int depth,int remaining,int free,int paid,int budget,const std::vector<int>& schedule) {
        allowed.fill(free);incoming.fill(remaining);
        for(int j:priority){
            const auto& s=scopes[j];const auto& a=layers[depth][j];
            auto& dst=s.inverse?incoming:allowed;
            int todo=s.inverse?free:remaining;
            for(int bits=todo&s.arc;bits;)dst[next(bits)]&=a.any_in;
            for(int bits=todo&~s.arc;bits;)dst[next(bits)]&=a.any_out;
        }
        for(int bits=free;bits;){
            int x=next(bits);
            for(int bad=remaining&~incoming[x];bad;)allowed[next(bad)]&=~bit(x);
        }
        int best=-1,choices=n+1,least=paid,greatest=paid;
        for(int r:schedule)if(remaining&bit(r)){
            int count=pc(allowed[r]),lo=n,hi=0;
            if(!count)return -1;
            if(count<choices){best=r;choices=count;}
            for(int bits=allowed[r];bits;){
                int d=AgreeingRun::distance(r,next(bits));lo=std::min(lo,d);hi=std::max(hi,d);
            }
            least+=lo;greatest+=hi;
        }
        if(least>(budget==37?183:179) || greatest<(budget==37?124:135))return -1;
        std::array<int,n> owner;owner.fill(-1);
        for(int bits=remaining;bits;){
            int r=next(bits),seen=0;
            if(!augment(r,allowed,owner,seen))return -1;
        }
        return best;
    }
};
