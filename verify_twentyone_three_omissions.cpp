// Three consecutive omissions retain the first red and both blue endpoints.
#define WRAPPED4_SLIDING_WINDOW_LIBRARY
#include "verify_twentyone_sliding_windows.cpp"

namespace {
using TripleRow=std::array<int,110>;
struct Triples : Sliding {
    std::vector<TripleRow> live;
    std::vector<std::array<unsigned char,21>> rank;
    std::vector<int> active;
    Triples(int size,const char *graph,const char *prices,const char *edges)
        :Sliding(size,graph,prices),rank(windows.size()) {
        for (std::size_t i=0;i<windows.size();++i) {
            int x=0,y=0;
            for (int j=0;j<n;++j) rank[i][j]=(windows[i].mask&(1<<j))?x++:y++;
            if (windows[i].steps) active.push_back(int(i));
        }
        std::ifstream file(edges);
        int m,c;
        for (auto &row:sliding) row={};
        while (file>>m) {
            if (m<0 || m>all || pop(m)!=h) throw std::runtime_error("invalid quotient mask");
            int i=id[m];
            for (int r=m;r;) {
                int a=take_site(r);
                if (!(file>>c) || (c&m) || (c&~all)) throw std::runtime_error("invalid quotient edge");
                if (i>=0) sliding[i][a]=c;
            }
        }
        if (!file.eof()) throw std::runtime_error("missing quotient table");
        live.resize(windows.size());
        for (int i:active) {
            int mask=windows[i].mask;
            for (int fs=mask;fs;) {
                int a=take_site(fs);
                for (int zs=windows[i].steps;zs;) {
                    int z=take_site(zs);
                    live[i][key(i,a,z)]=sliding[i][a]&~(1<<z);
                }
            }
        }
    }
    int key(int i,int a,int z) const { return rank[i][a]*(h+1)+rank[i][z]; }
    int norm(int x) const {return (x+n)%n;}
    void descend_triples(const char *path) {
        std::ifstream in(path,std::ios::binary);
        std::uint32_t header[2],mask;
        int stride=h*(h+1);
        if (!in.read(reinterpret_cast<char*>(header),sizeof header) || header[0]!=0x57345452 ||
            int(header[1])!=n) throw std::runtime_error("invalid triple header");
        std::vector<int> original(all+1,-1);
        std::vector<TripleRow> rows;
        std::vector<std::array<unsigned char,21>> ord;
        while (in.read(reinterpret_cast<char*>(&mask),sizeof mask)) {
            if (mask>unsigned(all) || pop(mask)!=h || original[mask]>=0) throw std::runtime_error("invalid triple mask");
            original[mask]=int(rows.size());
            rows.emplace_back();
            if (!in.read(reinterpret_cast<char*>(rows.back().data()),stride*sizeof(int)))
                throw std::runtime_error("incomplete triple data");
            int r=0,b=0; auto &v=ord.emplace_back();
            for (int j=0;j<n;++j) v[j]=(mask&(1<<j))?r++:b++;
        }
        if (!in.eof()) throw std::runtime_error("cannot read lower triples");
        for (int s=0;s<n;++s) for (int dir:{-1,1}) {
            Turn g(n,s,dir),inv(n,s,-dir);
            for (int i:active) {
                int m=windows[i].mask,k=original[g.apply(m)];
                if (k<0) {live[i]={}; continue;}
                for (int as=m;as;) {
                    int a=take_site(as),ka=ord[k][g.site[a]]*(h+1);
                    for (int zs=windows[i].steps;zs;) {
                        int z=take_site(zs);
                        live[i][key(i,a,z)]&=inv.apply(rows[k][ka+ord[k][g.site[z]]]);
                    }
                }
            }
        }
    }
    long long population() const {
        long long count=0;
        for (int i:active) for (int x:live[i]) count+=pop(x);
        return count;
    }
    void update_triples() {
        std::vector<int> fwd(windows.size()),back(windows.size()),next_steps(windows.size());
        for (int i:active) {
            const auto &w=windows[i];
            for (int zs=w.steps;zs;) {
                int z=take_site(zs),j=id[relative(all^w.mask^(1<<z),h)];
                if (j<0 || !windows[j].steps || !(windows[windows[j].mirror].steps&(1<<norm(n-2-z)))) continue;
                fwd[i]|=1<<z; back[j]|=1<<norm(z-h);
            }
        }
        std::vector<TripleRow> before(windows.size()),after(windows.size());
        std::vector<Ends> next_ends(windows.size());
        for (int i:active) {
            const auto &w=windows[i];
            if (!fwd[i] || !back[i]) continue;
            Ends past{};
            for (int cs=back[i];cs;) {
                int c=take_site(cs),j=id[relative(all^w.mask^(1<<c),n-h)];
                for (int as=relative(back[j],h)&w.mask;as;) past[take_site(as)]|=1<<c;
            }
            for (int zs=fwd[i];zs;) {
                int z=take_site(zs),j=id[relative(all^w.mask^(1<<z),h)];
                for (int bs=relative(fwd[j],n-h)&w.mask;bs;) {
                    int b=take_site(bs),k=id[relative(w.mask^(1<<b)^(1<<z),n-1)];
                    if (k<0 || !(sliding[k][norm(z+1)]&(1<<norm(b+1)))) continue;
                    int eligible=0;
                    for (int cs=back[i]&~(1<<z);cs;) {
                        int c=take_site(cs);
                        if ((live[j][key(j,norm(c-h),norm(b-h))]&(1<<norm(z-h))) &&
                            (live[w.mirror][key(w.mirror,reflected(b),reflected(c))]&(1<<reflected(z))))
                            eligible|=1<<c;
                    }
                    int used=0;
                    for (int as=w.mask^(1<<b);eligible && as;) {
                        int a=take_site(as);
                        if (!(w.ends[a]&(1<<b))) continue;
                        int az=key(i,a,z);
                        int cs=eligible&past[a]&live[i][az];
                        if (cs && !marked.empty()) cs&=blue[i].decode(marked[offset(i,a,b,z)]);
                        if (cs) {
                            after[i][az]|=cs; next_ends[i][a]|=1<<b; used|=cs;
                        }
                    }
                    if (used) next_steps[i]|=1<<z;
                    while (used) {
                        int c=take_site(used);
                        before[j][key(j,norm(c-h),norm(b-h))]|=1<<norm(z-h);
                    }
                }
            }
        }
        for (int i:active) {
            for (int j=0;j<h*(h+1);++j) live[i][j]=after[i][j]&before[i][j];
            windows[i].steps=next_steps[i]; windows[i].ends=next_ends[i];
        }
        reflect_ends();
    }
    void write_triples(const char *path) const {
        std::ofstream out(path,std::ios::binary);
        std::uint32_t header[2]={0x57345452,unsigned(n)};
        out.write(reinterpret_cast<const char*>(header),sizeof header);
        for (int i:active) if (windows[i].steps) {
            std::uint32_t m=windows[i].mask;
            out.write(reinterpret_cast<const char*>(&m),sizeof m);
            out.write(reinterpret_cast<const char*>(live[i].data()),h*(h+1)*sizeof(int));
        }
        if (!out) throw std::runtime_error("cannot write triple table");
    }
};
}
#ifndef WRAPPED4_TRIPLE_OMISSIONS_LIBRARY
int main(int argc,char **argv) {
    if (argc!=7 && argc!=8) return 2;
    int n=std::stoi(argv[1]);
    if (n<7 || n>21 || n%2==0) return 2;
    Triples g(n,argv[2],argv[3],argv[4]);
    if (argc==8) g.descend_triples(argv[7]);
    for (int pass=0;;++pass) {
        auto s=g.sizes(); auto total=g.population();
        std::cout<<"Pass "<<pass<<" masks "<<s[0]<<" omissions "<<s[1]<<" red pairs "<<s[2]
                 <<" triples "<<total<<std::endl;
        g.update_triples();
        if (g.sizes()==s && g.population()==total) break;
    }
    g.write(argv[5]); g.write_triples(argv[6]);
}
#endif
