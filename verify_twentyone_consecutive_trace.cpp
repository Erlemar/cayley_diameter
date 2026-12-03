// Trace half-circle walks, keeping the previous omission only where a pair is forbidden.
#define WRAPPED4_GEODESIC_TRACE_LIBRARY
#include "verify_twentyone_geodesic_trace.cpp"
#include "twentyone_neighbor_masks.hpp"

namespace {
struct Selective {
    std::array<int,21> forbidden{},saved{},send{};
    Selective() { saved.fill(-1); send.fill(-1); }
};
struct Remembered : Layer {
    std::vector<Paths> incoming;
    std::vector<unsigned> stamp;
    unsigned epoch=0;
    Remembered(std::size_t nodes,int count):Layer(nodes),incoming(count),stamp(count) {}
    void reset() { clear(); if (!++epoch) throw std::runtime_error("too many layer updates"); }
    void record(int id,Paths v) {
        if (id<0) return;
        if (stamp[id]!=epoch) {stamp[id]=epoch; incoming[id]=v;}
        else {incoming[id].all+=v.all; incoming[id].signed_sum+=v.signed_sum;}
    }
};
struct Consecutive {
    const Graph &g;
    bool require_inverse_priority=true;
    int n,h,all,special=0;
    long long transitions=0,blocked=0;
    std::vector<std::array<Selective,2>> by_vertex;
    std::unique_ptr<RankTurnMasks> lower_neighbors;
    std::array<RankTurnMasks::Tests,2> neighbor_tests;
    void require_lower_neighbors(const char* path) {
        if(!g.marks)throw std::invalid_argument("Named omissions required for rank-neighbor masks");
        lower_neighbors=std::make_unique<RankTurnMasks>(n,RankTurnMasks::read_active_masks(n,path));
        for(int dir=0;dir<2;++dir) {
            std::vector<int> ranks;
            for(int t=0;t<g.marks->length;++t)ranks.push_back((t*(dir?n-h:h)+(dir?h:n-1))%n);
            neighbor_tests[dir]=lower_neighbors->prepare((1<<h)-1,ranks);
        }
    }
    Consecutive(const Graph &graph,const char *file):g(graph),n(g.n),h(g.h),all(g.all),by_vertex(g.nodes.size()) {
        std::vector<int> id(all+1,-1),reflect(all+1);
        for (int i=0;i<int(g.nodes.size());++i) id[g.nodes[i].mask]=i;
        for (int m=1;m<=all;++m) {
            int s=__builtin_ctz(unsigned(m));
            reflect[m]=reflect[m&(m-1)]|(1<<norm(h-s));
        }
        std::vector<std::array<int,21>> slide(g.nodes.size());
        std::ifstream in(file);
        int m;
        while (in>>m) {
            if (m<0 || m>all || pop(m)!=h) throw std::runtime_error("invalid sliding source");
            int i=id[m];
            for (int s=m;s;) {
                int a=next(s),cs;
                if (!(in>>cs) || (cs&m) || (cs&~all)) throw std::runtime_error("invalid sliding choices");
                if (i>=0) slide[i][a]=cs;
            }
        }
        if (!in.eof()) throw std::runtime_error("unreadable sliding table");
        for (int i=0;i<int(g.nodes.size());++i) {
            const auto &v=g.nodes[i];
            for (int zs=v.edge[0].sites;zs;) {
                int z=next(zs),j=v.edge[0].dest[z],enter=norm(z-h);
                for (int cs=v.edge[1].sites&~(1<<z);cs;) {
                    int c=next(cs),leave=norm(c-h);
                    ++transitions;
                    int mirrored=id[reflect[g.nodes[j].mask^(1<<leave)^(1<<enter)]];
                    if (mirrored>=0 && (slide[j][leave]&(1<<enter)) &&
                        (slide[mirrored][norm(h-enter)]&(1<<norm(h-leave)))) continue;
                    ++blocked;
                    by_vertex[i][0].forbidden[z]|=1<<c;
                    by_vertex[i][1].forbidden[c]|=1<<z;
                }
            }
            for (auto &s:by_vertex[i]) {
                int used=0;
                for (int f:s.forbidden) used|=f;
                while (used) s.saved[next(used)]=special++;
            }
        }
        for (int i=0;i<int(g.nodes.size());++i) for (int dir:{0,1}) {
            const auto &e=g.nodes[i].edge[dir];
            for (int zs=e.sites;zs;) {
                int z=next(zs),j=e.dest[z],incoming=norm(z+(dir?h:-h));
                by_vertex[i][dir].send[z]=by_vertex[j][dir].saved[incoming];
            }
        }
    }
    int norm(int x) const { return (x+n)%n; }
    Paths available(const Remembered &layer,int i,int dir,int z) const {
        auto p=layer.ways[i];
        const auto &s=by_vertex[i][dir];
        for (int bs=s.forbidden[z];bs;) {
            int key=s.saved[next(bs)];
            if (layer.stamp[key]==layer.epoch) {
                p.all-=layer.incoming[key].all;
                p.signed_sum-=layer.incoming[key].signed_sum;
            }
        }
        return p;
    }
    static void add(Remembered &to,int j,int key,Paths p) {
        if (!p.all) return;
        auto &v=to.ways[j];
        if (!v.all) to.active.push_back(j);
        v.all+=p.all; v.signed_sum+=p.signed_sum;
        to.record(key,p);
    }
    template<bool minimum> void grow(const Remembered &from,Remembered &to,int allowed,int dir,int threshold) const {
        to.reset();
        for (int i:from.active) {
            const auto &e=g.nodes[i].edge[dir];
            for (int bs=e.sites&allowed;bs;) {
                int z=next(bs);
                if constexpr (minimum) if (g.nodes[e.dest[z]].priority<threshold) continue;
                auto p=available(from,i,dir,z);
                if (e.negative&(1<<z)) p.signed_sum=-p.signed_sum;
                add(to,e.dest[z],by_vertex[i][dir].send[z],p);
            }
        }
    }
    template<bool minimum> void start(int root,int dir,Remembered &out,int first) const {
        out.reset();
        int length=g.marks?g.marks->length:1;
        std::array<int,11> vertex{},origin{},omit{},allowed{};
        vertex[0]=root;
        for (int t=0;t<length;++t) {
            allowed[t]=g.permitted(root,t,dir);
            origin[t]=(t*(dir?n-h:h))%n;
        }
        allowed[0]&=first;
        if(lower_neighbors && lower_neighbors->forbidden(neighbor_tests[dir][0],g.nodes[root].mask,0,omit))return;
        auto visit=[&](auto &&self,int t,int sign)->void {
            int i=vertex[t];
            const auto &e=g.nodes[i].edge[dir];
            int denied=lower_neighbors?lower_neighbors->forbidden(neighbor_tests[dir][t+1],g.nodes[root].mask,t+1,omit):0;
            for (int bs=e.sites&allowed[t]&~g.relative(denied,origin[t]);bs;) {
                int z=next(bs);
                if (t && (by_vertex[i][dir].forbidden[z]&(1<<norm(omit[t-1]-origin[t])))) continue;
                int j=e.dest[z],sgn=(e.negative&(1<<z))?-sign:sign;
                if constexpr (minimum) if (g.nodes[j].priority<g.nodes[root].priority) continue;
                vertex[t+1]=j;
                omit[t]=norm(origin[t]+z);
                if (g.marks && t>=3) {
                    int a=omit[t-3],b=omit[t],c=omit[t-2],last=omit[t-1];
                    if (dir) {std::swap(a,b);std::swap(c,last);}
                    if (!g.marks->permits(vertex[t-1],origin[t-1],a,b,c,last)) continue;
                }
                if (t+1==length) add(out,j,by_vertex[i][dir].send[z],{1,sgn});
                else self(self,t+1,sgn);
            }
        };
        visit(visit,0,1);
    }
    template<bool minimum> std::array<std::int64_t,2> paths(int root,std::array<Remembered,3> &pool,int forward,int backward) const {
        Remembered *left=&pool[0],*right=&pool[1],*spare=&pool[2];
        start<minimum>(root,0,*left,forward); start<minimum>(root,1,*right,backward);
        for (int t=g.marks?g.marks->length:1;t<h;++t) {
            grow<minimum>(*left,*spare,g.permitted(root,t,0),0,g.nodes[root].priority); std::swap(left,spare);
            grow<minimum>(*right,*spare,g.permitted(root,t,1),1,g.nodes[root].priority); std::swap(right,spare);
        }
        std::int64_t total=0,difference=0;
        for (int i:right->active) {
            const auto &e=g.nodes[i].edge[1];
            for (int bs=e.sites&g.permitted(root,h,1);bs;) {
                int z=next(bs),j=e.dest[z];
                if (!left->ways[j].all) continue;
                auto p=available(*right,i,1,z),q=available(*left,j,0,norm(z+h));
                if (!p.all || !q.all) continue;
                int k=n/4;
                if (g.middle && !g.middle->permits(g.nodes[root].mask,g.relative(g.nodes[j].mask,k),
                   g.relative(g.nodes[i].mask,n-k),norm(z+k),minimum && require_inverse_priority?g.nodes[root].priority:-1)) continue;
                total+=std::int64_t(p.all)*q.all;
                auto val=std::int64_t(p.signed_sum)*q.signed_sum;
                difference+=(e.negative&(1<<z))?-val:val;
            }
        }
        if (total<std::abs(difference) || (total-difference)%2) throw std::runtime_error("invalid path counts");
        return {(total+difference)/2,(total-difference)/2};
    }
    template<bool minimum> std::array<std::int64_t,2> rooted(int i,std::array<Remembered,3> &pool) const {
        auto total=paths<minimum>(i,pool,all,all);
        // The join checks both of its neighboring transitions. Correct the one
        // left at the starting vertex by its distinct possible incoming sites.
        for (int cs=g.nodes[i].edge[1].sites;cs;) {
            int c=next(cs),wrong=by_vertex[i][1].forbidden[c];
            if (!wrong) continue;
            auto drop=paths<minimum>(i,pool,wrong,1<<c);
            for (int p:{0,1}) total[p]-=drop[p];
        }
        if (total[0]<0 || total[1]<0) throw std::runtime_error("invalid closure correction");
        return total;
    }
};
}
#ifndef WRAPPED4_CONSECUTIVE_TRACE_LIBRARY
int main(int argc,char **argv) {
    const char* neighbor_path=nullptr;
    if(argc>2 && std::string(argv[argc-2])=="--rank-neighbor-masks") {
        neighbor_path=argv[argc-1];argc-=2;
    }
    bool forward_only=argc>1 && std::string(argv[argc-1])=="--forward-minimum";
    if (forward_only) --argc;
    bool joint=argc>1 && std::string(argv[argc-1])=="--inverse-marks";
    if (joint) --argc;
    if (argc!=7 && argc!=9 && argc!=11) return 2;
    int n=std::stoi(argv[1]),workers=std::stoi(argv[6]);
    if (n<5 || n>21 || n%2==0 || workers<1) return 2;
    int low=argc>=9?std::stoi(argv[7]):-1,high=argc>=9?std::stoi(argv[8]):-1;
    Graph g(n,argv[2],low,high,argc==11?argv[9]:nullptr,argc==11?std::stoi(argv[10]):0,joint);
    Consecutive test(g,argv[3]);
    if(neighbor_path)test.require_lower_neighbors(neighbor_path);
    if (forward_only && (!joint || std::string(argv[4])!="--roots")) return 2;
    test.require_inverse_priority=!forward_only;
    std::cout<<"Distinct consecutive omissions "<<test.transitions<<" excluded "<<test.blocked
             <<" remembered edge counts "<<test.special<<std::endl;
    bool minimum=std::string(argv[4])=="--roots";
    bool anchored=minimum || std::string(argv[4])=="--origin-masks";
    std::vector<int> requested;
    if (anchored) {
        std::ifstream input(argv[5]);int m;
        while (input>>m) requested.push_back(m);
        if (!input.eof() || requested.empty()) return 2;
    }
    int lo=anchored?0:std::stoi(argv[4]),hi=anchored?int(requested.size()):std::stoi(argv[5]);
    if (hi==-1) hi=int(g.nodes.size());
    if (lo<0 || lo>hi || (!anchored && hi>int(g.nodes.size()))) return 2;
    if (lo==hi) return 0;
    std::atomic<int> cursor{lo};
    std::vector<std::array<Wide,2>> totals(workers);
    std::vector<std::array<std::int64_t,2>> branches(requested.size());
    auto run=[&](int w) {
        auto count=g.nodes.size();
        std::array<Remembered,3> pool{Remembered(count,test.special),Remembered(count,test.special),
                                      Remembered(count,test.special)};
        for (;;) {
            int root=cursor++;
            if (root>=hi) return;
            if (anchored) {
                auto it=std::lower_bound(g.nodes.begin(),g.nodes.end(),requested[root],
                                         [](const Vertex& v,int m){return v.mask<m;});
                if (it!=g.nodes.end() && it->mask==requested[root]) {
                    int index=int(it-g.nodes.begin());
                    branches[root]=minimum?test.rooted<true>(index,pool):test.rooted<false>(index,pool);
                }
                continue;
            }
            int weight=g.nodes[root].weight;
            if (!weight) continue;
            auto t=test.rooted<false>(root,pool);
            for (int p:{0,1}) totals[w][p]+=weight*t[p];
        }
    };
    std::vector<std::thread> threads;
    for (int i=1;i<workers;++i) threads.emplace_back(run,i);
    run(0);
    for (auto &thread:threads) thread.join();
    if (anchored) {
        for (int i=0;i<hi;++i) std::cout<<requested[i]<<' '<<branches[i][0]<<' '<<branches[i][1]<<'\n';
        return 0;
    }
    Wide even=0,odd=0;
    for (auto a:totals) {even+=a[0];odd+=a[1];}
    std::cout<<"Roots "<<lo<<' '<<hi<<" even "<<decimal(even)<<" odd "<<decimal(odd)<<std::endl;
}
#endif
