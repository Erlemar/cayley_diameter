// Reconstruct labeled boards by joining the two walks at a prescribed canonical root.
#define WRAPPED4_CONSECUTIVE_TRACE_LIBRARY
#include "verify_twentyone_consecutive_trace.cpp"

#ifdef WRAPPED4_PHYSICAL_ROOTS
bool covered_sharp_board(const int *labels,int cap);
#endif
namespace {
using Half=std::array<unsigned char,10>;
using Board=std::array<int,21>;
struct StoredHalf {
    Half sites;
    int key; // Path sign followed by the total travel of its assigned ranks.
};

// Each completed half assigns prescribed ranks to exact sites. At an inverse
// origin its assigned ranks specify part of the mask and any known endpoints.
struct HalfInverseWindows {
    const Graph &g;
    const Consecutive &edges;
    const int n,h,stride;
    std::array<std::array<int,10>,2> ranks{};
    std::array<std::array<int,21>,2> known{};
    std::vector<std::vector<int>> buckets;
    struct Entry {std::uint64_t key=~std::uint64_t(0); bool accepted=false;};
    std::vector<Entry> cache;

    HalfInverseWindows(const Graph& graph,const Consecutive& transitions):
        g(graph),edges(transitions),n(g.n),h(g.h),stride(1<<h),buckets(2*n*stride),cache(1<<19) {
        std::vector<int> indices(g.nodes.size());
        for (int i=0;i<int(indices.size());++i) indices[i]=i;
        std::sort(indices.begin(),indices.end(),[&](int a,int b){return g.nodes[a].priority>g.nodes[b].priority;});
        for (int d:{0,1}) {
            for (int j=0;j<h;++j) ranks[d][j]=norm(d ? h-j*h : j*h-1);
            for (int o=0;o<n;++o) {
                std::array<int,21> bit{};
                for (int j=0;j<h;++j) {
                    int r=norm(ranks[d][j]-o);
                    known[d][o]|=1<<r;bit[r]=1<<j;
                }
                for (int i:indices) {
                    int pattern=0;
                    for (int s=g.nodes[i].mask&known[d][o];s;) pattern|=bit[next(s)];
                    buckets[(d*n+o)*stride+pattern].push_back(i);
                }
            }
        }
    }
    int norm(int x) const {return (x%n+n)%n;}
    bool permits(int d,int o,int pattern,const std::array<int,21>& inv,int threshold) {
        int bucket=(d*n+o)*stride+pattern;
        std::uint64_t key=(std::uint64_t(threshold)<<16)|bucket;
        int options[4],r=0;
        for (int x:{o,(o+h-1)%n,(o+h)%n,(o+n-1)%n}) {
            int relative=inv[x]<0?n:norm(inv[x]-o);
            options[r++]=relative==n?(g.all^known[d][o]):1<<relative;
            key=(key<<5)|relative;
        }
        auto &item=cache[(key*11400714819323198485ull)>>(64-19)];
        if (item.key==key) return item.accepted;
        item={key,false};
        for (int i:buckets[bucket]) {
            const auto &v=g.nodes[i];
            if (v.priority<threshold) break;
            int front=options[2]&v.edge[1].sites,back=options[3]&v.edge[0].sites;
            if (!front || !back) continue;
            for (int as=options[0]&v.mask;as;) {
                int a=next(as);
                for (int bs=options[1]&g.marks->rows[i].ends[a];bs;) {
                    int b=next(bs);
                    for (int zs=back;zs;) {
                        int z=next(zs);
                        for (int cs=front&~(edges.by_vertex[i][0].forbidden[z]|(1<<z));cs;) {
                            if (g.marks->permits(i,0,a,b,next(cs),z)) return item.accepted=true;
                        }
                    }
                }
            }
        }
        return false;
    }
    bool survives(int d,const Half& sites,int threshold) {
        std::array<int,21> inverse{},bits{};inverse.fill(-1);
        int mask=0;
        for (int j=0;j<h;++j) {
            int x=sites[j];inverse[x]=ranks[d][j];bits[x]=1<<j;
            if (x<h) mask|=bits[x];
        }
        for (int o=0;o<n;++o) {
            if (!permits(d,o,mask,inverse,threshold)) return false;
            mask^=bits[o]|bits[(o+h)%n];
        }
        return true;
    }
};
struct Reconstruction {
    const Graph &g;
    const Consecutive &test;
    int n,h,low,high,sign;
    std::uint64_t limit;
    std::vector<int> id,occupied;
    std::vector<std::vector<StoredHalf>> forward;
    std::unique_ptr<HalfInverseWindows> inverse_halves;
    std::array<std::vector<unsigned char>,11> good[2];
    std::vector<int> bridges;
    int root=-1,threshold=0;
    std::uint64_t visits=0,halves[2]{},joins=0,terminals=0;
    bool complete=true,emit=false,physical=false,index_travel=false,forward_minimum=false;
    std::uint64_t open=0;

    Reconstruction(const Graph& graph,const Consecutive& transitions,int lo,int hi,int parity,
                   std::uint64_t maximum,bool output,bool prices,bool indexed,bool partial_inverse,bool only_forward):
        g(graph),test(transitions),n(g.n),h(g.h),low(lo),high(hi),sign(parity),limit(maximum),
        id(g.all+1,-1),forward(g.nodes.size()),bridges(g.nodes.size()),emit(output),physical(prices),
        index_travel(indexed),forward_minimum(only_forward) {
        for (int i=0;i<int(g.nodes.size());++i) id[g.nodes[i].mask]=i;
        if (partial_inverse) inverse_halves=std::make_unique<HalfInverseWindows>(g,test);
    }
    int norm(int x) const {return (x%n+n)%n;}
    int distance(int a,int b) const {int d=std::abs(a-b);return std::min(d,n-d);}
    void viable_endpoints() {
        // First ignore the previous omissions to obtain a superset of the
        // reachable vertices. Then retain only paths through a compatible join.
        std::array<std::vector<int>,11> reach[2];
        for (int dir:{0,1}) {
            for (int t=0;t<=h;++t) good[dir][t].assign(g.nodes.size(),0);
            good[dir][0][root]=1;reach[dir][0].push_back(root);
            for (int t=0;t<h;++t) {
                int allowed=g.permitted(root,t,dir);
                for (int i:reach[dir][t]) {
                    const auto &edge=g.nodes[i].edge[dir];
                    for (int bs=edge.sites&allowed;bs;) {
                        int j=edge.dest[next(bs)];
                        if (g.nodes[j].priority>=threshold && !good[dir][t+1][j]) {
                            good[dir][t+1][j]=1;reach[dir][t+1].push_back(j);
                        }
                    }
                }
            }
        }
        std::fill(bridges.begin(),bridges.end(),0);
        int k=n/4;
        for (int i:reach[1][h]) {
            const auto &edge=g.nodes[i].edge[1];
            for (int bs=edge.sites&g.permitted(root,h,1);bs;) {
                int z=next(bs),j=edge.dest[z];
                if (good[0][h][j] && g.middle->permits(g.nodes[root].mask,g.relative(g.nodes[j].mask,k),
                        g.relative(g.nodes[i].mask,n-k),norm(z+k),forward_minimum ? -1 : threshold)) {
                    good[0][h][j]=2;bridges[i]|=1<<z;
                }
            }
            good[1][h][i]=bridges[i]!=0;
        }
        for (int i:reach[0][h]) good[0][h][i]=good[0][h][i]==2;
        for (int dir:{0,1}) for (int t=h-1;t>=0;--t) {
            int allowed=g.permitted(root,t,dir);
            for (int i:reach[dir][t]) {
                const auto &edge=g.nodes[i].edge[dir];bool viable=false;
                for (int bs=edge.sites&allowed;bs && !viable;) viable=good[dir][t+1][edge.dest[next(bs)]];
                good[dir][t][i]=viable;
            }
        }
    }
    bool windows(const Board& p,int minimum) const {
        int mask=0;
        for (int r=0;r<h;++r) mask|=1<<p[r];
        for (int o=0;o<n;++o) {
            int i=id[g.relative(mask,o)];
            if (i<0 || g.nodes[i].priority<minimum) return false;
            int a=p[o],b=p[(o+h-1)%n],c=p[(o+h)%n],z=p[(o+n-1)%n];
            int first=norm(c-o),last=norm(z-o);
            if (!(g.nodes[i].edge[1].sites&(1<<first)) || !(g.nodes[i].edge[0].sites&(1<<last)) ||
                (test.by_vertex[i][0].forbidden[last]&(1<<first)) || !g.marks->permits(i,o,a,b,c,z)) return false;
            mask^=(1<<a)|(1<<c);
        }
        return true;
    }
    void board(const Half &left,const Half &right,int middle) {
        Board p{},inverse{};
        for (int j=0;j<h;++j) {
            p[norm(j*h-1)]=left[j];
            p[norm(-j*h+h)]=right[j];
        }
        p[norm(-h*h+h)]=middle;
        int used=0,total=0,parity=0;
        for (int r=0;r<n;++r) {
            int x=p[r];
            if (used&(1<<x)) return;
            parity^=pop(used>>(x+1))&1;used|=1<<x;inverse[x]=r;
            int d=std::abs(r-x);total+=std::min(d,n-d);
        }
        if (parity!=sign || total<low || total>high || !windows(p,threshold) ||
            !windows(inverse,forward_minimum ? 0 : threshold)) return;
        ++terminals;
#ifdef WRAPPED4_PHYSICAL_ROOTS
        if (physical && !covered_sharp_board(inverse.data(),sign?37:38)) {
            ++open;std::cout<<"Open "<<g.nodes[root].mask;
            for (int i=0;i<n;++i) std::cout<<' '<<inverse[i];
            std::cout<<std::endl;
        }
#endif
        if (emit) {
            std::cout<<"B "<<g.nodes[root].mask;
            for (int i=0;i<n;++i) std::cout<<' '<<p[i];
            std::cout<<'\n';
        }
    }
    void walk(int dir,int depth,int node,int used,Half& sites,std::array<int,11>& vertices,int parity=0,int travel=0) {
        if (!complete) return;
        if (++visits>limit) {complete=false;return;}
        int o=norm((dir?-h:h)*depth);
        const auto& e=g.nodes[node].edge[dir];
        if (depth==h) {
            if (inverse_halves && !inverse_halves->survives(dir,sites,forward_minimum ? 0 : threshold)) return;
            ++halves[dir];
            if (!dir) {
                if (forward[node].empty()) occupied.push_back(node);
                forward[node].push_back({sites,256*parity+travel});
            } else for (int bs=bridges[node];bs && complete;) {
                int z=next(bs),j=e.dest[z],site=norm(o+z);
                if (used&(1<<site)) continue;
                const auto& possible=forward[j];
                auto begin=possible.begin(),end=possible.end();
                if (index_travel) {
                    int need=sign^parity^((e.negative>>z)&1);
                    int other=travel+distance(norm(o+h),site);
                    int lo=std::max(0,low-other),hi=std::min(255,high-other);
                    if (lo>hi) continue;
                    auto less=[](const StoredHalf& a,int boundary){return a.key<boundary;};
                    begin=std::lower_bound(begin,end,256*need+lo,less);
                    end=std::lower_bound(begin,end,256*need+hi+1,less);
                }
                for (auto item=begin;item!=end;++item) {
                    if (++joins>limit) {complete=false;return;}
                    board(item->sites,sites,site);
                }
            }
            return;
        }
        for (int bs=e.sites&g.permitted(root,depth,dir);bs && complete;) {
            int z=next(bs),j=e.dest[z],site=norm(o+z);
            if (!good[dir][depth+1][j] || (used&(1<<site))) continue;
            if (depth && (test.by_vertex[node][dir].forbidden[z]&(1<<norm(sites[depth-1]-o)))) continue;
            sites[depth]=site;vertices[depth+1]=j;
            if (depth>=3) {
                int a=sites[depth-3],b=site,c=sites[depth-2],last=sites[depth-1];
                if (dir) {std::swap(a,b);std::swap(c,last);}
                if (!g.marks->permits(vertices[depth-1],norm(o+(dir?h:-h)),a,b,c,last)) continue;
            }
            int rank=norm(o+(dir?h:-1));
            walk(dir,depth+1,j,used|(1<<site),sites,vertices,parity^((e.negative>>z)&1),travel+distance(rank,site));
        }
    }
    void check(int mask) {
        if (mask<0 || mask>g.all || pop(mask)!=h) throw std::runtime_error("invalid root mask");
        for (int i:occupied) forward[i].clear();
        occupied.clear();visits=halves[0]=halves[1]=joins=terminals=open=0;complete=true;root=id[mask];
        if (root>=0) {
            threshold=g.nodes[root].priority;
            Half sites{};std::array<int,11> vertices{};vertices[0]=root;
            viable_endpoints();
            if (good[0][0][root]) {
                walk(0,0,root,0,sites,vertices);
                if (index_travel) for (int i:occupied)
                    std::sort(forward[i].begin(),forward[i].end(),[](const StoredHalf& a,const StoredHalf& b){return a.key<b.key;});
                walk(1,0,root,0,sites,vertices);
            }
        }
        std::cout<<"Root "<<mask<<' '<<(complete?"complete":"partial")<<" visits "<<visits<<" halves "
                 <<halves[0]<<' '<<halves[1]<<" joins "<<joins<<" terminals "<<terminals;
        if (physical) std::cout<<" open "<<open;
        std::cout<<std::endl;
    }
};
}

int main(int argc,char** argv) {
    bool forward_minimum=argc>1 && std::string(argv[argc-1])=="--forward-minimum";
    if (forward_minimum) --argc;
    bool partial_inverse=argc>1 && std::string(argv[argc-1])=="--inverse-halves";
    bool indexed=partial_inverse || (argc>1 && std::string(argv[argc-1])=="--indexed");
    if (indexed) --argc;
    if (argc!=10 && argc!=11) return 2;
    int n=std::stoi(argv[1]),lo=std::stoi(argv[6]),hi=std::stoi(argv[7]),sign=std::stoi(argv[8]);
    if (n<9 || n>21 || n%4!=1 || sign<0 || sign>1 || lo<0 || hi<lo) return 2;
    bool emit=argc==11 && std::string(argv[10])=="--boards";
    bool physical=false;
#ifdef WRAPPED4_PHYSICAL_ROOTS
    physical=argc==11 && n==21 && std::string(argv[10])=="--physical";
#endif
    if (argc==11 && !emit && !physical) return 2;
    Graph g(n,argv[2],lo,hi,argv[4],4,true);
    Consecutive edges(g,argv[3]);
    Reconstruction search(g,edges,lo,hi,sign,std::stoull(argv[9]),emit,physical,indexed,partial_inverse,forward_minimum);
    std::ifstream roots(argv[5]);int m;
    while (roots>>m) search.check(m);
    return roots.eof()?0:1;
}
