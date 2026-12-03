// Certify a physical graph by transferring a packet across a twelve-site certificate.
// Compile with -DPACKET_CELLS=1 through 5 for thirteen through seventeen sites.
// Build tables with: certify_packet build DIRECTORY OFFSET   (OFFSET=0,...,6)
// Run the exhaustive test with: certify_packet verify DIRECTORY [THREADS [THRESHOLD]]
// audit DIRECTORY checks each retained geometric route; word DIRECTORY emits physical words.
// DIRECTORY must exist. The seven files together use 3.36 GB.
#include "two_cut_census.hpp"
#include <array>
#include <fcntl.h>
#include <fstream>
#include <map>
#include <optional>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>

namespace {
#ifndef PACKET_CELLS
#define PACKET_CELLS 3
#endif
constexpr int marked=PACKET_CELLS, inner=12, n=inner+marked, cap=(n*n/4+4)/3;
static_assert(marked>=1 && marked<=5);
constexpr int power(int base,int exponent) { return exponent ? base*power(base,exponent-1) : 1; }
constexpr int representations=power(n,marked);
using Byte=std::uint8_t;
using Packet=std::array<Byte,marked>;
using Parent=std::array<Byte,n>;
using Child=std::array<Byte,inner>;
using Histogram=std::array<std::uint64_t,32>;

int mod(int x,int m) { return (x%m+m)%m; }
int key(const Packet& t) {
    int k=0;
    for(int v:t) k=k*n+v;
    return k;
}
Packet initial_packet() {
    Packet t;
    std::iota(t.begin(),t.end(),0);
    return t;
}
std::string filename(const std::string& dir,int b) {
    return dir+"/w4_packet_radius_"+std::to_string(b)+".bin";
}

void physical_turn(Parent& p,int move) {
    const int i=std::abs(move)-1, sign=move>0 ? 1 : -1;
    Parent old=p;
    for (int h=0;h<4;++h) p[(i+h)%n]=old[(i+mod(h+sign,4))%n];
}
int translate_turn(int move,int shift,int period) {
    return (move>0?1:-1)*(1+mod(std::abs(move)-1+shift,period));
}
struct Projection {
    struct Vertex {int parent=-1, letter=0, distance=-1;};
    std::vector<Vertex> vertices=std::vector<Vertex>(representations);
    Projection() {
        Packet root=initial_packet();
        std::vector<Packet> queue{root};
        vertices[key(root)]={key(root),0,0};
        for (std::size_t q=0;q<queue.size();++q) {
            auto t=queue[q];
            for (int i=0;i<n;++i) for (int s : {1,-1}) {
                Packet u=t;
                for (auto& v:u) {
                    int h=mod(int(v)-i,n);
                    if(h<4) v=(i+mod(h-s,4))%n;
                }
                if(vertices[key(u)].distance>=0) continue;
                vertices[key(u)]={key(t),s*(i+1),vertices[key(t)].distance+1};
                queue.push_back(u);
            }
        }
        std::size_t expected=1;
        for(int i=0;i<marked;++i) expected*=n-i;
        if(queue.size()!=expected) throw std::logic_error("Incomplete projection");
    }
};

struct Distances {
    const Byte* table[7]{};
    Histogram histogram[7]{};
    State total;
    Distances(const std::string& dir,State width) : total(width) {
        for(int b=0;b<=6;++b) {
            auto path=filename(dir,b);
            int fd=open(path.c_str(),O_RDONLY);
            if(fd<0) throw std::runtime_error("Cannot open "+path);
            struct stat statbuf;
            if(fstat(fd,&statbuf)!=0 || statbuf.st_size!=total)
                throw std::runtime_error("Unexpected table size in "+path);
            void* mapping=mmap(nullptr,total,PROT_READ,MAP_PRIVATE,fd,0);
            close(fd);
            if(mapping==MAP_FAILED) throw std::runtime_error("Cannot map "+path);
            table[b]=static_cast<const Byte*>(mapping);
            for(State i=0;i<total;++i) {
                const int d=table[b][i];
                if(d>=int(histogram[b].size())) throw std::runtime_error("Invalid distance");
                ++histogram[b][d];
            }
            if(histogram[b][0]!=1) throw std::runtime_error("Invalid number of roots");
        }
    }
    ~Distances() { for(const Byte* p:table) if(p) munmap(const_cast<Byte*>(p),total); }
    std::uint64_t above(int b,int k) const {
        const auto& a=histogram[b];
        return std::accumulate(a.begin()+std::clamp(k+1,0,int(a.size())),a.end(),std::uint64_t(0));
    }
};

struct Transfer {
    Packet order;
    int shift;
    Order word;
};
struct Route {
    Packet destinations;
    Child remaining;
    Parent rank;
    int shift,offset,cost,transfer;
    bool invert;
    std::uint64_t exceptions;
};
struct PacketProof {
    const Census& graph;
    const Distances& distances;
    Projection projection;
    std::vector<std::vector<Route>> routes=std::vector<std::vector<Route>>(representations);
    std::vector<Transfer> transfers;
    std::array<std::vector<int>,2*n-1> by_shift;
    std::array<std::array<int,64>,6> rank_add{};
    PacketProof(const Census& g,const Distances& d) : graph(g), distances(d) {
        int fac[]={1,1,2,6,24,120,720};
        for(int v=0;v<6;++v) for(int mask=0;mask<64;++mask)
            rank_add[v][mask]=fac[__builtin_popcount(unsigned(mask))]
                            *__builtin_popcount(unsigned(mask&((1<<v)-1)));
        build_transfers();
        for(int k=0;k<representations;++k) {
            int code=k,used=0;
            Packet t;
            for(int j=marked-1;j>=0;--j) {
                t[j]=code%n; code/=n;
                used|=1<<t[j];
            }
            if(__builtin_popcount(unsigned(used))!=marked) continue;
            auto& choices=routes[k];
            for(const auto& group:by_shift) {
                int best=-1, cost=cap+1;
                for(int id:group) {
                    const Transfer& f=transfers[id];
                    int candidate=int(f.word.size())+projection.vertices[key(relative_packet(t,f))].distance;
                    if(candidate<cost) {cost=candidate; best=id;}
                }
                if(best>=0) choices.push_back(make_route(t,best));
            }
            std::stable_sort(choices.begin(),choices.end(),[](const Route& p,const Route& q){
                return p.exceptions<q.exceptions || (p.exceptions==q.exceptions && p.cost<q.cost);
            });
        }
    }

    static Packet relative_packet(const Packet& t,const Transfer& f) {
        Packet relative;
        for(int j=0;j<marked;++j) relative[j]=mod(int(t[f.order[j]])-f.shift,n);
        return relative;
    }
    void add_transfer(Transfer f) {
        by_shift[f.shift+n-1].push_back(int(transfers.size()));
        transfers.push_back(std::move(f));
    }
    void build_transfers() {
        if(marked==3) {
            for(int d=1-n;d<n;++d) {
                Order word;
                if(d>0) for(int j=0;j<d;++j) word.push_back(-(j+1));
                if(d<0) for(int j=1;j<=-d;++j) word.push_back(1+mod(-j,n));
                add_transfer({initial_packet(),d,word});
            }
            return;
        }
        for(int d=marked-inner;d<=inner-marked;++d) {
            auto order=initial_packet();
            do {
                int cheapest=100;
                Order best;
                for(int pad=0;pad+marked+std::abs(d)<=inner;++pad) {
                    Order g(inner);
                    std::iota(g.begin(),g.end(),0);
                    if(d>=0) {
                        for(int j=0;j<d;++j) g[pad+j]=pad+marked+j;
                        for(int j=0;j<marked;++j) g[pad+d+j]=pad+order[j];
                    } else {
                        for(int j=0;j<marked;++j) g[pad+j]=pad-d+order[j];
                        for(int j=0;j<-d;++j) g[pad+marked+j]=pad+j;
                    }
                    int cost=distances.table[0][graph.encode(g)];
                    if(cost>=cheapest) continue;
                    cheapest=cost;
                    Order inv(inner);
                    for(int j=0;j<inner;++j) inv[g[j]]=j;
                    auto [left,right]=graph.recover(inv,[&](State v){return distances.table[0][v];});
                    left.insert(left.end(),right.begin(),right.end());
                    best.clear();
                    for(int v:left) best.push_back(translate_turn(v,std::min(d,0)-pad,n));
                }
                add_transfer({order,d,best});
            } while(std::next_permutation(order.begin(),order.end()));
        }
    }

    Route make_route(Packet t,int id) const {
        const auto& f=transfers[id];
        int shift=f.shift;
        Packet relative=relative_packet(t,f);
        int z=key(relative);
        const int cost=int(f.word.size())+projection.vertices[z].distance;
        Parent target;
        std::iota(target.begin(),target.end(),0);
        while(projection.vertices[z].distance) {
            auto v=projection.vertices[z];
            physical_turn(target,translate_turn(-v.letter,shift,n));
            z=v.parent;
        }
        for(int i=0;i<marked;++i)
            if(target[mod(shift+i,n)]!=t[f.order[i]]) throw std::logic_error("Invalid gathered packet");
        Route r{};
        r.destinations=t;
        r.shift=shift; r.transfer=id;
        const int b=mod(shift,inner);
        r.offset=std::min(b,inner-b);
        r.invert=(b==r.offset);
        r.cost=cost;
        r.exceptions=distances.above(r.offset,cap-cost);
        r.rank.fill(255);
        for(int j=0;j<inner;++j) {
            Byte v=target[mod(shift+marked+j,n)];
            r.remaining[j]=v;
            r.rank[v]=j;
        }
        return r;
    }

    State encode_relative(const Parent& x,const Route& r) const {
        int low=0,high=0,lo=0,hi=0,mask=0;
        for(int j=inner-1;j>=0;--j) {
            int v=r.rank[x[j+marked]];
            if(v<6) {
                lo+=rank_add[v][low];
                low|=1<<v; mask|=1<<j;
            } else {
                v-=6;
                hi+=rank_add[v][high];
                high|=1<<v;
            }
        }
        return State(graph.mask_index[mask])*graph.chunk+lo*720+hi;
    }

    int length(const Parent& p,const Route& r) const {
        State w=encode_relative(p,r);
        return r.cost+distances.table[r.offset][r.invert ? graph.inverse(w) : w];
    }
    static Parent reroot(const Parent& x,int s) {
        Parent out;
        for(int i=0;i<n;++i) out[i]=(x[(s+i)%n]+n-s)%n;
        return out;
    }
    const std::vector<Route>& choices(const Parent& p) const {
        Packet t;
        std::copy_n(p.begin(),marked,t.begin());
        return routes[key(t)];
    }
    const Route* witness(const Parent& x,int budget,int& chosen_seam) const {
        // Visit widely separated source packets first.
        for (int pass=0;pass<2;++pass) for(int j=0;j<n;++j) {
            constexpr int stride=n==14?5:7;
            int s=(stride*j+marked+2)%n;
            Parent p=reroot(x,s);
            const auto& rs=choices(p);
            std::size_t start=pass?1:0, end=pass?rs.size():1;
            for(std::size_t k=start;k<end;++k) {
                const auto& r=rs[k];
                if((r.exceptions==0 && budget==cap) || (r.cost<=budget && length(p,r)<=budget)) {
                    chosen_seam=s; return &r;
                }
            }
        }
        return nullptr;
    }
    Order replayable_word(const Parent& x,const Route& r,int seam) const {
        auto p=reroot(x,seam);
        Order sigma(inner);
        for(int i=0;i<inner;++i) sigma[i]=r.rank[p[i+marked]];
        auto [front,back]=graph.recover(sigma,[&](State id){
            return distances.table[r.offset][r.invert ? id : graph.inverse(id)];
        });
        Order word;
        for(int v:front) word.push_back(translate_turn(v,marked,n));
        auto& f=transfers[r.transfer];
        word.insert(word.end(),f.word.begin(),f.word.end());
        for(int v:back) word.push_back(translate_turn(v,r.shift+marked,n));
        Order ungather;
        for(int z=key(relative_packet(r.destinations,f));projection.vertices[z].distance;) {
            auto node=projection.vertices[z];
            ungather.push_back(translate_turn(node.letter,r.shift,n));
            z=node.parent;
        }
        word.insert(word.end(),ungather.rbegin(),ungather.rend());
        if(int(word.size())!=length(p,r)) throw std::logic_error("Incorrect physical word length");
        for(int& v:word) v=translate_turn(v,seam,n);
        Parent end=x;
        for(int v:word) physical_turn(end,v);
        for(int i=0;i<n;++i) if(end[i]!=i) throw std::logic_error("Incorrect physical endpoint");
        return word;
    }
    struct Witness {
        const Route* route;
        int seam,first;
        bool inverted;
    };
    static Parent inverse_parent(const Parent& x) {
        Parent v;
        for(int i=0;i<n;++i) v[x[i]]=i;
        return v;
    }
    static Parent reflect_parent(const Parent& x) {
        Parent reflected;
        for(int i=0;i<n;++i)
            reflected[i]=mod(marked-1-int(x[mod(marked-1-i,n)]),n);
        return reflected;
    }
    Witness resolve(const Parent& x) const {
        int seam=0;
        if(auto r=witness(x,cap,seam)) return {r,seam,0,false};
        Parent inv=inverse_parent(x);
        if(auto r=witness(inv,cap,seam)) return {r,seam,0,true};
        for(bool reverse:{false,true}) for(int i=0;i<n;++i) for(int sign:{1,-1}) {
            Parent y=reverse ? inv : x;
            int first=sign*(i+1);
            physical_turn(y,first);
            if(auto r=witness(y,cap-1,seam)) return {r,seam,first,reverse};
        }
        return {nullptr,0,0,false};
    }
    Order full_word(const Parent& x,const Witness& w) const {
        Parent y=w.inverted ? inverse_parent(x) : x;
        if(w.first) physical_turn(y,w.first);
        Order word=replayable_word(y,*w.route,w.seam);
        if(w.first) word.insert(word.begin(),w.first);
        if(w.inverted) {
            std::reverse(word.begin(),word.end());
            for(int& v:word) v=-v;
        }
        y=x;
        for(int v:word) physical_turn(y,v);
        for(int i=0;i<n;++i) if(y[i]!=i) throw std::logic_error("Failed final word replay");
        if(word.size()>cap) throw std::logic_error("Word over cap");
        return word;
    }
    std::optional<Order> solve(const Parent& x) const {
        for(bool reflect:{false,true}) {
            Parent y=reflect ? reflect_parent(x) : x;
            auto w=resolve(y);
            if(!w.route) continue;
            Order word=full_word(y,w);
            if(reflect) {
                for(int& v:word) {
                    int start=std::abs(v)-1;
                    v=(v>0?-1:1)*(1+mod(marked-1-start-3,n));
                }
                y=x;
                for(int v:word) physical_turn(y,v);
                for(int i=0;i<n;++i) if(y[i]!=i) throw std::logic_error("Failed reflected word replay");
            }
            return word;
        }
        return std::nullopt;
    }
    void audit_routes() const {
        std::uint64_t tested=0;
        for(const auto& choices:routes) for(const auto& r:choices) {
            Parent x;
            std::copy(r.destinations.begin(),r.destinations.end(),x.begin());
            for(int j=0;j<inner;++j) x[marked+j]=r.remaining[mod(j-r.shift,inner)];
            if(length(x,r)!=r.cost) throw std::logic_error("Incorrect child root");
            replayable_word(x,r,0);
            ++tested;
        }
        std::cout<<"Replayed all "<<tested<<" geometries against a zero-length child.\n";
    }
    struct Counts {
        std::uint64_t primary=0,other=0,by_inverse=0,by_step=0,missed=0;
        std::vector<Parent> examples;
        std::optional<Parent> inverse_example,step_example;
        void add(const Counts& c) {
            primary+=c.primary; other+=c.other; by_inverse+=c.by_inverse;
            by_step+=c.by_step; missed+=c.missed;
            for(auto& p:c.examples) if(examples.size()<20) examples.push_back(p);
            if(!inverse_example) inverse_example=c.inverse_example;
            if(!step_example) step_example=c.step_example;
        }
    };
    void check_candidate(const Parent& x,Counts& c) const {
        ++c.primary;
        auto w=resolve(x);
        if(w.route) {
            if(w.first) {++c.by_step; if(!c.step_example) c.step_example=x;}
            else if(w.inverted) {++c.by_inverse; if(!c.inverse_example) c.inverse_example=x;}
            else ++c.other;
            return;
        }
        ++c.missed;
        if(c.examples.size()<20) c.examples.push_back(x);
    }
    using PermMask=std::uint32_t;
    static constexpr int short_codes=power(n,marked-1);
    using EndMasks=std::vector<PermMask>;

    static int reflected_key(const Packet& t) {
        Packet reflected;
        for(int i=0;i<marked;++i) reflected[i]=mod(marked-1-int(t[marked-1-i]),n);
        return key(reflected);
    }

    EndMasks build_end_masks(const std::vector<bool>& covered) const {
        EndMasks ends(n*short_codes);
        for(int k=0;k<representations;++k) {
            if(routes[k].empty() || covered[k]) continue;
            const Packet& relative=routes[k].front().destinations;
            for(int seam=0;seam<n;++seam) {
                int prefix=0;
                for(int j=0;j<marked-1;++j) prefix=n*prefix+(relative[j]+seam)%n;
                ends[seam*short_codes+prefix]|=PermMask(1)<<((relative.back()+seam)%n);
            }
        }
        return ends;
    }

    static PermMask allowed_last(const EndMasks& ends,const Parent& p,int seam) {
        int prefix=0;
        for(int j=0;j<marked-1;++j) prefix=n*prefix+p[(seam+j)%n];
        return ends[seam*short_codes+prefix];
    }

    struct Remainder {
        Counts results;
        std::array<std::uint64_t,n+1> visits{};
    };
    void visit_remainder(const EndMasks& ends,const std::array<PermMask,n>& windows,
                         Parent& x,Parent& inverse,int site,PermMask used,Remainder& r) const {
        ++r.visits[site];
        if(site==n) {
            for(int seam=n-marked+1;seam<n;++seam)
                if(!(allowed_last(ends,x,seam)&(PermMask(1)<<x[(seam+marked-1)%n]))) return;
            check_candidate(x,r.results);
            return;
        }
        PermMask choices=((PermMask(1)<<n)-1)^used;
        if(site>=marked-1) choices&=allowed_last(ends,x,site-marked+1);
        while(choices) {
            int v=__builtin_ctz(choices);
            choices&=choices-1;
            x[site]=v;inverse[v]=site;
            PermMask next=used|(PermMask(1)<<v);
            bool keep=true;
            for(int j=0;j<marked && keep;++j) {
                int seam=(v+n-j)%n;
                if((next&windows[seam])==windows[seam])
                    keep=allowed_last(ends,inverse,seam)&(PermMask(1)<<inverse[(seam+marked-1)%n]);
            }
            if(keep) visit_remainder(ends,windows,x,inverse,site+1,next,r);
        }
    }

    Counts verify(int threads,std::uint64_t threshold,bool only_remainder=false) const {
        Counts result;
        std::uint64_t expected=0;
        std::array<std::vector<const Route*>,7> primary;
        std::vector<bool> covered(representations,false);
        std::uint64_t representative_count=0, covered_count=0;
        bool reduce=threshold<graph.total;
        for(int k=0;k<representations;++k) if(!routes[k].empty()) {
            const Route& r=routes[k].front();
            int mirror=reflected_key(r.destinations);
            auto other=routes[mirror].front().exceptions;
            if(std::min(r.exceptions,other)>threshold) continue;
            covered[k]=true;
            ++covered_count;
            if(reduce && std::make_pair(other,mirror)<std::make_pair(r.exceptions,k)) continue;
            ++representative_count;
            expected+=r.exceptions;
            if(r.exceptions) primary[r.offset].push_back(&r);
        }
        std::uint64_t layouts=0;
        for(auto& rs:routes) layouts+=!rs.empty();
        std::cout<<"Total permutations "<<layouts*graph.total
                 <<", covered first packets "<<covered_count<<" representatives "<<representative_count
                 <<", exceptions to the first choice "<<expected<<std::endl;
        if(!threads) {
            std::map<std::uint64_t,std::uint64_t> classes;
            for(const auto& rs:routes) if(!rs.empty()) ++classes[rs.front().exceptions];
            std::uint64_t cases=0,raw=0;
            for(auto [e,k]:classes) {
                cases+=k;raw+=e*k;
                std::cout<<"Threshold "<<e<<" layouts "<<cases<<" primary exceptions "<<raw<<'\n';
            }
            return result;
        }
        for(int b=0;b<=6 && !only_remainder;++b) {
            if(primary[b].empty()) continue;
            std::array<std::vector<const Route*>,32> by_depth;
            for(int d=0;d<32;++d) for(auto r:primary[b])
                if(r->cost+d>cap) by_depth[d].push_back(r);
            int min_depth=0;
            while(by_depth[min_depth].empty()) ++min_depth;
            std::vector<Counts> parts(threads);
            std::vector<std::thread> jobs;
            for(int h=0;h<threads;++h) jobs.emplace_back([&,h] {
                auto& counts=parts[h];
                State start=std::uint64_t(graph.total)*h/threads, stop=std::uint64_t(graph.total)*(h+1)/threads;
                for(State w=start;w<stop;++w) {
                    const int d=distances.table[b][w];
                    if(d<min_depth) continue;
                    auto q=graph.decode(w);
                    Child inverse;
                    for(int i=0;i<inner;++i) inverse[q[i]]=i;
                    for(const Route* r:by_depth[d]) {
                        Parent x;
                        std::copy(r->destinations.begin(),r->destinations.end(),x.begin());
                        for(int i=0;i<inner;++i) x[i+marked]=r->remaining[r->invert ? inverse[i] : q[i]];
                        // Compare the reconstruction with the independent ranking on a subsample.
                        if(w%997==0 && length(x,*r)!=r->cost+d) std::abort();
                        check_candidate(x,counts);
                    }
                }
            });
            for(auto& t:jobs) t.join();
            Counts part;
            for(auto& c:parts) part.add(c);
            result.add(part);
            std::cout<<"Offset "<<b<<" tested "<<part.primary<<" other "<<part.other
                     <<" inverse "<<part.by_inverse<<" neighbor "<<part.by_step<<" missing "<<part.missed<<std::endl;
        }
        if(!only_remainder && result.primary!=expected) throw std::logic_error("Primary exception count mismatch");
        if(covered_count<layouts) {
            EndMasks ends=build_end_masks(covered);
            std::array<PermMask,n> windows{};
            for(int s=0;s<n;++s) for(int j=0;j<marked;++j) windows[s]|=PermMask(1)<<((s+j)%n);
            std::vector<Remainder> parts(threads);
            std::vector<std::thread> jobs;
            for(int h=0;h<threads;++h) jobs.emplace_back([&,h]{
                Parent x{},inverse{};
                for(int first=h;first<n;first+=threads) {
                    x[0]=first; inverse[first]=0;
                    visit_remainder(ends,windows,x,inverse,1,PermMask(1)<<first,parts[h]);
                }
            });
            for(auto& t:jobs) t.join();
            Counts rest;
            std::array<std::uint64_t,n+1> nodes{};
            for(const auto& t:parts) {
                rest.add(t.results);
                for(int j=1;j<=n;++j) nodes[j]+=t.visits[j];
            }
            std::cout<<"Remainder search nodes";
            for(int j=1;j<=n;++j) std::cout<<' '<<nodes[j];
            std::cout<<"\nRemaining permutations "<<rest.primary<<" other "<<rest.other
                     <<" inverse "<<rest.by_inverse<<" neighbor "<<rest.by_step<<" missing "<<rest.missed<<std::endl;
            result.add(rest);
        }
        return result;
    }
};
}

int main(int argc,char**argv) {
    if(argc<3) {
        std::cerr<<"Usage: certify_packet build DIR OFFSET | verify DIR [THREADS [THRESHOLD]] | word DIR | audit DIR\n";
        return 2;
    }
    try {
        Census graph(inner);
        std::string action=argv[1],dir=argv[2];
        if(action=="build" && argc==4) {
            int b=std::stoi(argv[3]);
            if(b<0||b>6) return 2;
            graph.check_representation();
            auto ds=graph.explore(b);
            std::ofstream file(filename(dir,b),std::ios::binary);
            file.write(reinterpret_cast<const char*>(ds.data()),ds.size());
            file.close();
            if(!file) throw std::runtime_error("Table write failed");
            return 0;
        }
        if((action!="verify" && action!="stats" && action!="word" && action!="audit" && action!="remainder") || argc>5) return 2;
        int threads=argc>=4?std::stoi(argv[3]):4;
        std::uint64_t threshold=argc==5?std::stoull(argv[4]):(marked==3 ? graph.total : 121210);
        if(threads<1||threads>32) return 2;
        Distances ds(dir,graph.total);
        PacketProof proof(graph,ds);
        if(action=="audit") {proof.audit_routes();return 0;}
        if(action=="word") {
            int first;
            while(std::cin>>first) {
                Parent x; int seen=0;
                for(int i=0;i<n;++i) {
                    int v=first;
                    if(i && !(std::cin>>v)) return 2;
                    if(v<0||v>=n||(seen&(1<<v))) return 2;
                    seen|=1<<v; x[i]=v;
                }
                auto word=proof.solve(x);
                if(!word) { std::cout<<"No packet certificate\n"; continue; }
                std::cout<<"Word "<<word->size();
                for(int v:*word) std::cout<<' '<<v;
                std::cout<<'\n';
            }
            return 0;
        }
        auto r=proof.verify(action=="stats" ? 0 : threads,threshold,action=="remainder");
        if(action=="stats") return 0;
        std::cout<<"Total tested "<<r.primary<<" other "<<r.other<<" inverse "<<r.by_inverse
                 <<" neighbor "<<r.by_step<<" missing "<<r.missed<<'\n';
        for(const auto& example:{r.inverse_example,r.step_example}) if(example) {
            std::cout<<"Additional certificate";
            for(int v:*example) std::cout<<' '<<v;
            auto found=proof.resolve(*example);
            std::cout<<" word";
            for(int v:proof.full_word(*example,found)) std::cout<<' '<<v;
            std::cout<<'\n';
        }
        for(const auto& x:r.examples) {
            std::cout<<"Uncovered";
            for(int v:x) std::cout<<' '<<v;
            std::cout<<'\n';
        }
        return r.missed ? 1 : 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
}
