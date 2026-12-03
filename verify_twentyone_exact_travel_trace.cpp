// Signed half-circle walks graded by the total circular travel of the actual labels.
#define WRAPPED4_CONSECUTIVE_TRACE_LIBRARY
#include "verify_twentyone_consecutive_trace.cpp"
#include <unordered_set>

namespace {
constexpr int half_travel=100; // h <= 10, with h omitted ranks on each half.
struct TravelPolynomial {
    std::array<Paths,half_travel+1> terms{};
    int first=half_travel+1,last=-1;
    void put(int w,Paths p) {
        if (!p.all) return;
        first=std::min(first,w);last=std::max(last,w);
        terms[w].all+=p.all;terms[w].signed_sum+=p.signed_sum;
    }
};
struct SparsePolynomials {
    std::vector<int> index,keys;
    std::vector<TravelPolynomial> values;
    explicit SparsePolynomials(int size):index(size,-1) {}
    void clear() {
        for (int i:keys) index[i]=-1;
        keys.clear();values.clear();
    }
    TravelPolynomial& at(int key) {
        if (index[key]<0) {
            index[key]=int(values.size());keys.push_back(key);values.emplace_back();
        }
        return values[index[key]];
    }
    const TravelPolynomial* get(int key) const {
        return key<0 || index[key]<0?nullptr:&values[index[key]];
    }
};
struct TravelLayer {
    SparsePolynomials nodes,previous;
    TravelLayer(int states,int keys):nodes(states),previous(keys) {}
    void clear() {nodes.clear();previous.clear();}
    void add(int node,int memory,int w,Paths p) {
        if (w>half_travel) throw std::runtime_error("half travel is too large");
        nodes.at(node).put(w,p);
        if (memory>=0) previous.at(memory).put(w,p);
    }
};
// For each physical interval, record the possible rank memberships of a prefix
// of omissions and its overlap with the ranks of the starting window.
struct InverseOmissions {
    using Row=std::array<unsigned short,21>;
    std::array<std::vector<Row>,2> trie;
    std::array<std::array<int,21>,2> omitted{};
    std::array<int,21> site_arcs{};
    // Entries for a completed prefix distinguish the actual ranks at the four
    // boundary sites of an inverse window. Slots 4 onward retain an ordered
    // pair when both endpoints of that window have already been assigned.
    using EndpointRow=std::array<unsigned short,14>;
    std::array<std::vector<EndpointRow>,2> endpoints;
    int n,h,length,leaves;
    int address(int o,int code,int overlap) const {
        return (o*leaves+code-leaves)*(h+1)+overlap;
    }
    InverseOmissions(const Graph& g,int levels,bool boundary):n(g.n),h(g.h),length(levels),leaves(1<<levels) {
        int leaf=1<<length,arc=(1<<h)-1;
        for(int o=0;o<n;++o)site_arcs[o]=g.relative(arc,(n-o)%n);
        for(int dir=0;dir<2;++dir){
            trie[dir].resize(2*leaf);
            for(int j=0;j<length;++j)
                omitted[dir][j]=(j*(dir?n-h:h)+(dir?h:n-1))%n;
            std::vector<unsigned short> digits;
            if(boundary) {
                endpoints[dir].resize(n*leaf*(h+1));
                digits.resize(1<<n);
                std::array<unsigned short,21> flags{};
                for(int j=0;j<length;++j)flags[omitted[dir][j]]=1<<j;
                for(int m=1;m<(1<<n);++m)
                    digits[m]=digits[m&(m-1)]|flags[__builtin_ctz(unsigned(m))];
            }
            for(int index=0;index<int(g.nodes.size());++index) {
                const auto& v=g.nodes[index];
                if(!v.edge[0].sites || !v.edge[1].sites) continue;
                int first=0,last=0;
                const auto& ends=g.marks->rows[index].ends;
                if(boundary) for(int bits=v.mask;bits;) {
                    int a=next(bits);
                    if(ends[a])first|=1<<a;
                    last|=ends[a];
                }
                for(int o=0;o<n;++o) {
                    int ranks=g.relative(v.mask,(n-o)%n),code=1;
                    for(int j=0;j<length;++j)code=2*code+((ranks>>omitted[dir][j])&1);
                    int overlap=pop(ranks&arc);
                    trie[dir][code][o]|=1<<overlap;
                    if(boundary) {
                        auto& r=endpoints[dir][address(o,code,overlap)];
                        auto packed=[&](int mask){return digits[g.relative(mask,(n-o)%n)];};
                        r[0]|=packed(first);r[1]|=packed(last);
                        r[2]|=packed(v.edge[1].sites);r[3]|=packed(v.edge[0].sites);
                        for(int j=0;j<length;++j)
                            r[4+j]|=packed(ends[(omitted[dir][j]+n-o)%n]);
                    }
                }
            }
            for(int j=leaf-1;j>0;--j)for(int o=0;o<n;++o)
                trie[dir][j][o]=trie[dir][2*j][o]|trie[dir][2*j+1][o];
        }
    }
    bool boundaries(const Row& sig,const std::array<int,11>& sites,const Row& overlap,int dir) const {
        if(endpoints[dir].empty())return true;
        std::array<int,21> at{};
        for(int j=0;j<length;++j)at[sites[j]]=j+1;
        for(int o=0;o<n;++o) {
            int a=at[o],b=at[(o+h-1)%n],c=at[(o+h)%n],z=at[(o+n-1)%n];
            if(!(a|b|c|z))continue;
            const auto& marks=endpoints[dir][address(o,sig[o],__builtin_ctz(unsigned(overlap[o])))];
            if(a && !(marks[0]&(1<<(a-1))))return false;
            if(b && !(marks[1]&(1<<(b-1))))return false;
            if(c && !(marks[2]&(1<<(c-1))))return false;
            if(z && !(marks[3]&(1<<(z-1))))return false;
            if(a && b && !(marks[4+a-1]&(1<<(b-1))))return false;
        }
        return true;
    }
    bool step(const Row& prev,Row& current,int site,int dir,const Row& overlap) const {
        for(int o=0;o<n;++o){
            int code=2*prev[o]+((site_arcs[o]>>site)&1);
            if(!(trie[dir][code][o]&overlap[o]))return false;
            current[o]=code;
        }
        return true;
    }
};
#include "twentyone_omission_patterns.hpp"
struct TravelTrace : Consecutive {
    std::unique_ptr<OmissionPatterns> patterns;
    std::unique_ptr<InverseOmissions> inverse;
    TravelTrace(const Graph& graph,const char* edges,bool check_inverse=false,bool boundary=false,int geometry=0):Consecutive(graph,edges) {
        if(geometry) patterns=std::make_unique<OmissionPatterns>(graph.n,graph.marks->length,geometry);
        if(check_inverse) inverse=std::make_unique<InverseOmissions>(graph,graph.marks->length,boundary);
    }
    using Pool=std::array<TravelLayer,3>;
    int travel(int z,int dir) const {
        int diff=std::abs(z-(dir?h:n-1));
        return std::min(diff,n-diff);
    }
    void start(int root,int dir,int first,TravelLayer &out) const {
        out.clear();
        int length=g.marks?g.marks->length:1;
        std::array<int,11> vertex{},origin{},omit{},allowed{};
        vertex[0]=root;
        std::array<InverseOmissions::Row,11> signatures{};
        InverseOmissions::Row overlaps{};
        if(inverse) {
            signatures[0].fill(1);
            for(int o=0;o<n;++o)overlaps[o]=1<<pop(g.nodes[root].mask&inverse->site_arcs[o]);
        }
        for (int t=0;t<length;++t) {
            allowed[t]=g.permitted(root,t,dir);
            origin[t]=(t*(dir?n-h:h))%n;
        }
        allowed[0]&=first;
        if(patterns && patterns->forbidden(g.nodes[root].mask,dir,0,omit))return;
        if(lower_neighbors && lower_neighbors->forbidden(neighbor_tests[dir][0],g.nodes[root].mask,0,omit))return;
        auto visit=[&](auto &&self,int t,int sign,int sum)->void {
            int i=vertex[t];
            const auto &edge=g.nodes[i].edge[dir];
            int banned=patterns?patterns->forbidden(g.nodes[root].mask,dir,t+1,omit):0;
            if(lower_neighbors) banned|=lower_neighbors->forbidden(neighbor_tests[dir][t+1],g.nodes[root].mask,t+1,omit);
            for (int bits=edge.sites&allowed[t]&~g.relative(banned,origin[t]);bits;) {
                int z=next(bits);
                if (t && (by_vertex[i][dir].forbidden[z]&(1<<norm(omit[t-1]-origin[t])))) continue;
                vertex[t+1]=edge.dest[z];
                omit[t]=norm(origin[t]+z);
                if (g.marks && t>=3) {
                    int a=omit[t-3],b=omit[t],c=omit[t-2],last=omit[t-1];
                    if (dir) {std::swap(a,b);std::swap(c,last);}
                    if (!g.marks->permits(vertex[t-1],origin[t-1],a,b,c,last)) continue;
                }
                if(inverse && !inverse->step(signatures[t],signatures[t+1],omit[t],dir,overlaps)) continue;
                if(inverse && t+1==length && !inverse->boundaries(signatures[t+1],omit,overlaps,dir)) continue;
                if(patterns && t+1==length && !patterns->permits_runs(dir,omit))continue;
                int s=(edge.negative&(1<<z))?-sign:sign, w=sum+travel(z,dir);
                if (t+1==length) out.add(vertex[t+1],by_vertex[i][dir].send[z],w,{1,s});
                else self(self,t+1,s,w);
            }
        };
        visit(visit,0,1,0);
    }
    // Subtract incompatible previous omissions one polynomial coefficient at a time.
    TravelPolynomial permitted(const TravelLayer& layer,int i,int dir,int z) const {
        const auto *all_paths=layer.nodes.get(i);
        if (!all_paths) return {};
        TravelPolynomial p=*all_paths;
        const auto &record=by_vertex[i][dir];
        for (int bits=record.forbidden[z];bits;) {
            const auto *omit=layer.previous.get(record.saved[next(bits)]);
            if (!omit) continue;
            for (int w=omit->first;w<=omit->last;++w) {
                p.terms[w].all-=omit->terms[w].all;
                p.terms[w].signed_sum-=omit->terms[w].signed_sum;
            }
        }
        return p;
    }
    void grow(const TravelLayer& from,TravelLayer& to,int allowed,int dir) const {
        to.clear();
        for (int i:from.nodes.keys) {
            const auto &edge=g.nodes[i].edge[dir];
            for (int bits=edge.sites&allowed;bits;) {
                int z=next(bits),dist=travel(z,dir),key=by_vertex[i][dir].send[z];
                auto p=permitted(from,i,dir,z);
                for (int w=p.first;w<=p.last;++w) {
                    auto v=p.terms[w];
                    if (!v.all) continue;
                    if (edge.negative&(1<<z)) v.signed_sum=-v.signed_sum;
                    to.add(edge.dest[z],key,w+dist,v);
                }
            }
        }
    }
    std::array<std::int64_t,2> paths(int root,Pool& pool,int forward,int backward,int lo,int hi) const {
        auto *left=&pool[0],*right=&pool[1],*spare=&pool[2];
        start(root,0,forward,*left);start(root,1,backward,*right);
        for (int t=g.marks?g.marks->length:1;t<h;++t) {
            grow(*left,*spare,g.permitted(root,t,0),0);std::swap(left,spare);
            grow(*right,*spare,g.permitted(root,t,1),1);std::swap(right,spare);
        }
        std::int64_t total=0,difference=0;
        for (int i:right->nodes.keys) {
            const auto& edge=g.nodes[i].edge[1];
            for (int bits=edge.sites&g.permitted(root,h,1);bits;) {
                int z=next(bits),j=edge.dest[z],k=n/4,cost=travel(z,1);
                if (!left->nodes.get(j)) continue;
                if (g.middle && !g.middle->permits(g.nodes[root].mask,g.relative(g.nodes[j].mask,k),
                      g.relative(g.nodes[i].mask,n-k),norm(z+k),-1)) continue;
                auto p=permitted(*right,i,1,z),q=permitted(*left,j,0,norm(z+h));
                std::int64_t joined=0,signed_join=0;
                for (int w=p.first;w<=p.last;++w) if (p.terms[w].all) {
                    int a=std::max(q.first,lo-cost-w),b=std::min(q.last,hi-cost-w);
                    for (int v=a;v<=b;++v) {
                        joined+=std::int64_t(p.terms[w].all)*q.terms[v].all;
                        signed_join+=std::int64_t(p.terms[w].signed_sum)*q.terms[v].signed_sum;
                    }
                }
                total+=joined;difference+=(edge.negative&(1<<z))?-signed_join:signed_join;
            }
        }
        if (total<std::abs(difference) || (total-difference)%2) throw std::runtime_error("invalid travel grades");
        return {(total+difference)/2,(total-difference)/2};
    }
    std::array<std::int64_t,2> count(int root,Pool &pool,int lo,int hi) const {
        auto result=paths(root,pool,all,all,lo,hi);
        for (int bits=g.nodes[root].edge[1].sites;bits;) {
            int c=next(bits),wrong=by_vertex[root][1].forbidden[c];
            if (!wrong) continue;
            auto extra=paths(root,pool,wrong,1<<c,lo,hi);
            for (int s:{0,1}) result[s]-=extra[s];
        }
        if (result[0]<0 || result[1]<0) throw std::runtime_error("invalid starting closure");
        return result;
    }
};
}
int main(int argc,char** argv) {
    int geometry=0;
    const char* neighbor_path=nullptr;
    if(argc>2 && std::string(argv[argc-2])=="--rank-neighbor-masks") {
        neighbor_path=argv[argc-1];argc-=2;
    }
    if(argc>2) {
        std::string mode=argv[argc-2];
        if(mode=="--physical-patterns" || mode=="--updated-patterns") {
            int cap=std::stoi(argv[argc-1]);
            if(cap!=37 && cap!=38)return 2;
            geometry=cap+(mode=="--updated-patterns"?100:0);
            argc-=2;
        }
    }
    bool boundaries=argc>1 && std::string(argv[argc-1])=="--inverse-endpoints";
    bool prefixes=boundaries || (argc>1 && std::string(argv[argc-1])=="--inverse-omissions");
    if(prefixes) --argc;
    bool joint=argc==12 && std::string(argv[11])=="--inverse-marks";
    if ((!joint && argc!=9 && argc!=11) || std::string(argv[4])!="--origin-masks") return 2;
    int n=std::stoi(argv[1]),workers=std::stoi(argv[6]),lo=std::stoi(argv[7]),hi=std::stoi(argv[8]);
    if (n<5 || n>21 || !(n%2) || workers<1 || lo<0 || hi<lo) return 2;
    if(prefixes && !joint) return 2;
    Graph g(n,argv[2],joint?lo:-1,joint?hi:-1,argc>=11?argv[9]:nullptr,argc>=11?std::stoi(argv[10]):0,joint);
    if(geometry && !boundaries)return 2;
    TravelTrace test(g,argv[3],prefixes,boundaries,geometry);
    if(neighbor_path) {
        if(geometry!=137 && geometry!=138)return 2;
        test.require_lower_neighbors(neighbor_path);
    }
    std::ifstream input(argv[5]);int mask;
    std::vector<int> masks;
    while (input>>mask) masks.push_back(mask);
    if (!input.eof() || masks.empty()) return 2;
    std::vector<std::array<std::int64_t,2>> counts(masks.size());std::atomic<int> cursor{0};
    auto run=[&]() {
        int size=g.nodes.size();
        TravelTrace::Pool pool{TravelLayer(size,test.special),TravelLayer(size,test.special),TravelLayer(size,test.special)};
        for (;;) {
            int i=cursor++;
            if (i>=int(masks.size())) return;
            auto it=std::lower_bound(g.nodes.begin(),g.nodes.end(),masks[i],[](const Vertex& v,int m){return v.mask<m;});
            if (it!=g.nodes.end() && it->mask==masks[i]) counts[i]=test.count(int(it-g.nodes.begin()),pool,lo,hi);
        }
    };
    std::cout<<"Exact circular travel "<<lo<<' '<<hi<<std::endl;
    std::vector<std::thread> threads;
    for (int i=1;i<workers;++i) threads.emplace_back(run);
    run();for (auto& worker:threads) worker.join();
    for (std::size_t i=0;i<masks.size();++i) std::cout<<masks[i]<<' '<<counts[i][0]<<' '<<counts[i][1]<<'\n';
}
