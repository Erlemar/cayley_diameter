// A ten-rank walk with six prescribed physical sites and an unrestricted exterior.
#define WRAPPED4_GEODESIC_TRACE_LIBRARY
#include "verify_twentyone_geodesic_trace.cpp"

namespace {
struct PrescribedWalk {
    const Graph &g;
    int width,offset,fixed=0;
    std::array<int,21> allowed{};
    std::array<std::vector<unsigned char>,21> eligible;
    std::vector<int> roots;
    PrescribedWalk(const Graph &graph,int w,int d):g(graph),width(w),offset(d) {
        for (int r=0;r<width;++r) fixed|=1<<((r+offset)%g.n);
        for (int t=0;t<g.n;++t) {
            int o=(g.n-(t*g.h)%g.n)%g.n,rank=(o+g.h)%g.n;
            int sites=rank<width?(1<<((rank+offset)%g.n)):(g.all^fixed);
            allowed[t]=g.relative(sites,o);
            int required=0;
            for (int r=0;r<width;++r)
                if ((r+g.n-o)%g.n<g.h) required|=1<<((r+offset)%g.n);
            int use=g.relative(fixed,o),need=g.relative(required,o);
            auto &ok=eligible[t];
            for (const Vertex &v:g.nodes) ok.push_back((v.mask&use)==need);
        }
        for (int i=0;i<int(g.nodes.size());++i) if (eligible[0][i]) roots.push_back(i);
    }
    std::array<std::uint64_t,2> count(int root,Layer &first,Layer &second) const {
        Layer *current=&first,*dest=&second;
        current->start(root);
        for (int t=0;t<g.n;++t) {
            int choices=allowed[t]&g.permitted(root,t,1);
            const auto &valid=eligible[(t+1)%g.n];
            dest->clear();
            for (int i:current->active) {
                const auto &e=g.nodes[i].edge[1];
                auto p=current->ways[i];
                for (int bs=e.sites&choices;bs;) {
                    int z=next(bs),j=e.dest[z];
                    if (!valid[j]) continue;
                    auto &v=dest->ways[j];
                    if (!v.all) dest->active.push_back(j);
                    v.all+=p.all;
                    v.signed_sum+=(e.negative&(1<<z))?-p.signed_sum:p.signed_sum;
                }
            }
            std::swap(current,dest);
        }
        if (!current->active.empty() && (current->active.size()!=1 || current->active[0]!=root))
            throw std::runtime_error("a distinct omission walk did not close");
        auto r=current->ways[root];
        std::int64_t total=r.all,diff=r.signed_sum;
        return {std::uint64_t((total+diff)/2),std::uint64_t((total-diff)/2)};
    }
};
}
int main(int argc,char **argv) {
    if (argc!=4 && argc!=5) return 2;
    int n=argc==5?std::stoi(argv[4]):21;
    int width=std::stoi(argv[2]),offset=std::stoi(argv[3]);
    if (n<3 || n>21 || n%2==0 || width<1 || width>n/2 || offset<0 || offset>=n) return 2;
    // A partial walk can be extended in the unrestricted color graph.
    // The number of possible fixed-color bijections bounds its multiplicity.
    std::int64_t bound=1;
    for (int size:{n/2-width,n/2+1}) for (int j=2;j<=size;++j) bound*=j;
    if (bound>INT32_MAX) return 2;
    Graph g(n,argv[1]);
    PrescribedWalk walk(g,width,offset);
    Layer first(g.nodes.size()),second(g.nodes.size());
    std::array<std::uint64_t,2> total{};
    for (int root:walk.roots) {
        auto v=walk.count(root,first,second);
        for (int s:{0,1}) total[s]+=v[s];
    }
    std::cout<<"Fixed "<<width<<" offset "<<offset<<" live masks "<<walk.roots.size()
             <<" even "<<total[0]<<" odd "<<total[1]<<'\n';
}
