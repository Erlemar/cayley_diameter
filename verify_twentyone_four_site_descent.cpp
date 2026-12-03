// Retain all four physical sites while testing one-turn descent and overlapping triples.
#define WRAPPED4_TRIPLE_OMISSIONS_LIBRARY
#include "verify_twentyone_three_omissions.cpp"

namespace {
struct Quadruples : Triples {
    using Triples::Triples;
    void load_triples(const char *path) {
        std::ifstream in(path,std::ios::binary);
        std::uint32_t head[2],m;
        if (!in.read(reinterpret_cast<char*>(head),sizeof head) || head[0]!=0x57345452 || head[1]!=unsigned(n))
            throw std::runtime_error("invalid three-site header");
        std::vector<bool> seen(windows.size());
        while (in.read(reinterpret_cast<char*>(&m),sizeof m)) {
            if (m>unsigned(all) || id[m]<0 || seen[id[m]]) throw std::runtime_error("invalid three-site mask");
            int i=id[m];seen[i]=true;
            if (!in.read(reinterpret_cast<char*>(live[i].data()),h*(h+1)*sizeof(int))) throw std::runtime_error("incomplete three-site row");
        }
        if (!in.eof()) throw std::runtime_error("cannot read three-site rows");
        for (int i:active) if (!seen[i]) throw std::runtime_error("missing three-site mask");
    }
    std::uint64_t size() const {
        std::uint64_t total=0;
        for (auto m:marked) total+=pop(m);
        return total;
    }
    void overlaps() {
        for (int i:active) {
            const auto& w=windows[i];
            for (int zs=all^w.mask;zs;) {
                int z=take_site(zs),j=id[relative(all^w.mask^(1<<z),h)];
                bool step=(w.steps&(1<<z)) && j>=0 && windows[j].steps;
                for (int bs=w.mask;bs;) {
                    int b=take_site(bs),eligible=0;
                    if (step) for (int cs=(all^w.mask)^(1<<z);cs;) {
                        int c=take_site(cs);
                        if (live[j][key(j,norm(c-h),norm(b-h))]&(1<<norm(z-h))) eligible|=1<<c;
                    }
                    for (int as=w.mask;as;) {
                        int a=take_site(as);
                        auto& row=marked[offset(i,a,b,z)];
                        int sites=0;
                        if (w.ends[a]&(1<<b)) sites=live[i][key(i,a,z)]&eligible&blue[i].decode(row);
                        std::uint16_t bits=0;
                        while (sites) bits|=1<<ordinal[i][take_site(sites)];
                        row=bits;
                    }
                }
            }
        }
        prepare_prices();
    }
    void descend_four(const char *graph,const char *file) {
        Profiles lower(n,graph);
        lower.read_marks(file);
        const std::size_t stride=h*h*(h+1);
        std::vector<Turn> moves;
        for (int start=0;start<n;++start) for (int sign:{-1,1}) moves.emplace_back(n,start,sign);
        for (int i:active) {
            unsigned mask=windows[i].mask;
            auto *current=marked.data()+std::size_t(marked_row[i])*stride;
            for (const auto& g:moves) {
                int j=lower.id[g.apply(mask)];
                if (j<0 || lower.marked_row[j]<0) {std::fill(current,current+stride,0);break;}
                int red[10],other[11];
                std::array<std::uint16_t,11> inverse{};
                for (int k=0;k<n;++k) {
                    int old=ordinal[i][k],next=lower.ordinal[j][g.site[k]];
                    if (mask&(1u<<k)) red[old]=next;
                    else {other[old]=next; inverse[next]=1<<old;}
                }
                std::array<std::uint16_t,64> lo{},hi{};
                for (int s=1;s<(1<<std::min(6,h+1));++s) lo[s]=lo[s&(s-1)]|inverse[__builtin_ctz(unsigned(s))];
                for (int s=1;s<(1<<std::max(0,h-5));++s) hi[s]=hi[s&(s-1)]|inverse[6+__builtin_ctz(unsigned(s))];
                const auto *previous=lower.marked.data()+std::size_t(lower.marked_row[j])*stride;
                for (int a=0;a<h;++a) for (int b=0;b<h;++b) if (a!=b) {
                    auto *row=current+(a*h+b)*(h+1);
                    const auto *prev=previous+(red[a]*h+red[b])*(h+1);
                    for (int z=0;z<=h;++z) if (row[z]) {
                        int c=prev[other[z]];
                        row[z]&=lo[c&63]|hi[c>>6];
                    }
                }
            }
        }
    }
    void compatible_walks() {
        // A quadruple is a directed edge between two consecutive three-site
        // states. The fourth named position specifies the next state exactly.
        std::vector<TripleRow> incoming(windows.size());
        for (int pass=0;;++pass) {
            std::fill(live.begin(),live.end(),TripleRow{});
            std::fill(incoming.begin(),incoming.end(),TripleRow{});
            for (int i:active) {
                int m=windows[i].mask;
                for (int zs=windows[i].steps;zs;) {
                    int z=take_site(zs),j=id[relative(all^m^(1<<z),h)];
                    if (j<0 || !windows[j].steps) continue;
                    for (int bs=m;bs;) {
                        int b=take_site(bs),used=0;
                        for (int as=m^(1<<b);as;) {
                            int a=take_site(as),cs=blue[i].decode(marked[offset(i,a,b,z)]);
                            live[i][key(i,a,z)]|=cs;
                            used|=cs;
                        }
                        for (;used;) {
                            int c=take_site(used);
                            incoming[j][key(j,norm(c-h),norm(b-h))]|=1<<norm(z-h);
                        }
                    }
                }
            }
            for (int i:active) for (int k=0;k<h*(h+1);++k) live[i][k]&=incoming[i][k];
            std::uint64_t removed=0;
            for (int i:active) {
                int m=windows[i].mask;
                for (int zs=windows[i].steps;zs;) {
                    int z=take_site(zs),j=id[relative(all^m^(1<<z),h)];
                    for (int bs=m;bs;) {
                        int b=take_site(bs),allowed=0;
                        if (j>=0 && windows[j].steps) for (int cs=(all^m)^(1<<z);cs;) {
                            int c=take_site(cs);
                            if (live[j][key(j,norm(c-h),norm(b-h))]&(1<<norm(z-h))) allowed|=1<<c;
                        }
                        for (int as=m^(1<<b);as;) {
                            int a=take_site(as);
                            auto& row=marked[offset(i,a,b,z)];
                            int denied=blue[i].decode(row)&~(allowed&live[i][key(i,a,z)]);
                            removed+=pop(denied);
                            while (denied) row&=~(1<<ordinal[i][take_site(denied)]);
                        }
                    }
                }
            }
            std::cout<<"Four-site walk pass "<<pass<<" removed "<<removed<<std::endl;
            if (!removed) break;
        }
    }
    void save(const char *path) const {
        std::ofstream out(path,std::ios::binary);
        std::uint32_t head[2]={0x57344d4b,unsigned(n)};
        out.write(reinterpret_cast<const char*>(head),sizeof head);
        int stride=h*h*(h+1);
        for (int i:active) {
            std::uint32_t m=windows[i].mask;
            out.write(reinterpret_cast<const char*>(&m),sizeof m);
            out.write(reinterpret_cast<const char*>(marked.data()+std::size_t(marked_row[i])*stride),stride*sizeof(marked[0]));
        }
        if (!out) throw std::runtime_error("cannot write four-site rows");
    }
};

void project_states(int n,const char *graph,const char *marks,const char *result_graph,
                    const char *result_edges,const char *result_marks) {
    Profiles data(n,graph);
    data.read_marks(marks);
    std::ofstream g(result_graph),e(result_edges),out(result_marks,std::ios::binary);
    std::uint32_t header[2]={0x57344d4b,unsigned(n)};
    out.write(reinterpret_cast<const char*>(header),sizeof header);
    int h=n/2,stride=h*h*(h+1);
    std::array<std::uint64_t,4> total{};
    for (int i=0;i<int(data.windows.size());++i) {
        const auto &w=data.windows[i];
        Ends ends{},pairs{};int steps=0;
        if (w.steps) {
            for (int as=w.mask;as;) {
                int a=take_site(as),selected=0;
                for (int bs=w.mask^(1<<a);bs;) {
                    int b=take_site(bs),seen=0;
                    for (int zs=w.steps;zs;) {
                        int z=take_site(zs),cs=data.blue_choices(i,a,b,z);
                        if (cs) {seen|=cs;steps|=1<<z;}
                    }
                    if (seen) {ends[a]|=1<<b;selected|=seen;}
                }
                for (int cs=data.all^w.mask;cs;) {
                    int c=take_site(cs);
                    if (selected&(1<<data.ordinal[i][c])) pairs[a]|=1<<c;
                }
            }
        }
        g<<w.mask<<' '<<w.mirror<<' '<<steps;e<<w.mask;
        for (int as=w.mask;as;) {
            int a=take_site(as);g<<' '<<ends[a];e<<' '<<pairs[a];
            total[2]+=pop(ends[a]);total[3]+=pop(pairs[a]);
        }
        g<<'\n';e<<'\n';
        if (steps) {
            ++total[0];total[1]+=pop(steps);
            std::uint32_t m=w.mask;
            out.write(reinterpret_cast<const char*>(&m),sizeof m);
            const auto* row=data.marked.data()+std::size_t(data.marked_row[i])*stride;
            out.write(reinterpret_cast<const char*>(row),stride*sizeof(*row));
        }
    }
    if (!g || !e || !out) throw std::runtime_error("cannot write projected four-site tables");
    std::cout<<"Projected masks, omissions, red pairs and exchanged pairs";
    for (auto count:total) std::cout<<' '<<count;
    std::cout<<std::endl;
}
}
int main(int argc,char **argv) {
    if ((argc==7 || argc==9) && std::string(argv[1])=="--refine-marks") {
        int n=std::stoi(argv[2]);if(n<7 || n>21 || n%2==0)return 2;
        Quadruples g(n,argv[3],argv[4],argv[5]);
        auto initial=g.size();
        if(argc==9)g.descend_four(argv[7],argv[8]);
        std::cout<<"Input marked tuples "<<initial<<" after all site turns "<<g.size()<<std::endl;
        g.compatible_walks();g.save(argv[6]);
        std::cout<<"Compatible marked tuples "<<g.size()<<std::endl;
        return 0;
    }
    if (argc==8 && std::string(argv[1])=="--project") {
        int n=std::stoi(argv[2]);if (n<7 || n>21 || n%2==0) return 2;
        project_states(n,argv[3],argv[4],argv[5],argv[6],argv[7]);
        return 0;
    }
    bool closure=argc>1 && std::string(argv[1])=="--closure";
    if (closure) {--argc; ++argv;}
    if (argc!=7 && argc!=9) return 2;
    int n=std::stoi(argv[1]);if (n<7 || n>21 || n%2==0) return 2;
    Quadruples g(n,argv[2],argv[3],argv[4]);g.load_triples(argv[5]);
    g.overlaps();auto count=g.size();
    if (argc==9) g.descend_four(argv[7],argv[8]);
    std::cout<<"Four-site assignments after overlaps "<<count<<" after every physical turn "<<g.size()<<std::endl;
    if (closure) {
        g.compatible_walks();
        std::cout<<"Four-site compatible walks "<<g.size()<<std::endl;
    }
    g.save(argv[6]);
}
