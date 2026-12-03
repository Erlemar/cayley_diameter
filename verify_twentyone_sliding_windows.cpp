// Consistency of consecutive rank windows with both named entering and leaving sites.
#define WRAPPED4_WINDOW_DESCENT_LIBRARY
#include "verify_twentyone_window_descent.cpp"

namespace {
int take_site(int &mask) {
    int site=__builtin_ctz(unsigned(mask));
    mask&=mask-1;
    return site;
}
struct Sliding : Necessary {
    std::vector<Ends> sliding;
    struct BlueExpansion {
        std::array<int,64> low{},high{};
        int decode(int x) const { return low[x&63]|high[x>>6]; }
    };
    std::vector<BlueExpansion> blue;

    Sliding(int size,const char *path,const char *prices) : Necessary(size,path,0),sliding(windows.size()) {
        reflect_ends();
        for (std::size_t i=0;i<windows.size();++i) if (windows[i].steps)
            for (int s=windows[i].mask;s;) sliding[i][take_site(s)]=all^windows[i].mask;
        if (std::string(prices)!="-") {
            // The input has the original list of live price rows. Defer changes
            // to the graph until after those rows have been authenticated.
            Profiles original(size,path);
            original.read_marks(prices);
            marked=std::move(original.marked);
            marked_row=std::move(original.marked_row);
            ordinal=std::move(original.ordinal);
            prepare_prices();
        }
    }
    int reflected(int x) const { return (h-1-x+n)%n; }
    std::size_t offset(int i,int a,int b,int z) const {
        const auto &ord=ordinal[i];
        return ((std::size_t(marked_row[i])*h+ord[a])*h+ord[b])*(h+1)+ord[z];
    }
    void prepare_prices() {
        blue.resize(windows.size());
        for (std::size_t i=0;i<windows.size();++i) if (windows[i].steps) {
            const auto &w=windows[i];
            int k=0;
            for (int bs=all^w.mask;bs;) {
                int c=take_site(bs);
                auto &tab=k<6?blue[i].low:blue[i].high;
                int bit=1<<(k%6);
                for (int x=0;x<bit;++x) tab[x+bit]=tab[x]|(1<<c);
                ++k;
            }
            int j=w.mirror;
            for (int fs=w.mask;fs;) {
                int a=take_site(fs),ar=reflected(a);
                for (int ls=w.ends[a];ls;) {
                    int b=take_site(ls),br=reflected(b);
                    for (int zs=all^w.mask;zs;) {
                        int z=take_site(zs),zr=reflected(z);
                        auto &v=marked[offset(int(i),a,b,z)];
                        int rzbit=1<<ordinal[j][zr];
                        for (int bits=blue[i].decode(v);bits;) {
                            int c=take_site(bits);
                            if (!(marked[offset(j,br,ar,reflected(c))]&rzbit))
                                v&=~(1<<ordinal[i][c]);
                        }
                    }
                }
            }
        }
    }
    void descend(const char *path) {
        std::ifstream in(path);
        std::vector<Ends> prior(all+1);
        int m;
        while (in>>m) {
            if (m<0 || m>all || pop(m)!=h) throw std::runtime_error("invalid lower-budget mask");
            for (int bits=m;bits;) {
                int a=take_site(bits);
                if (!(in>>prior[m][a])) throw std::runtime_error("missing sliding edge row");
            }
        }
        if (!in.eof()) throw std::runtime_error("unreadable lower-budget table");
        for (int s=0;s<n;++s) for (int dir:{-1,1}) {
            Turn g(n,s,dir),inv(n,s,-dir);
            for (std::size_t i=0;i<windows.size();++i) if (windows[i].steps) {
                int mask=windows[i].mask,j=g.apply(mask);
                for (int rs=mask;rs;) {
                    int a=take_site(rs);
                    sliding[i][a]&=inv.apply(prior[j][g.site[a]]);
                }
            }
        }
    }
    std::array<long long,4> counts() const {
        auto s=sizes(); long long edges=0;
        for (const auto &w:sliding) for (int mask:w) edges+=pop(mask);
        return {s[0],s[1],s[2],edges};
    }

    // A half-circle step omits z in the forward direction or c backwards.
    // An adjacent pair of such steps exposes b or a respectively.
    void update() {
        auto count=windows.size();
        std::vector<int> fwd(count),back(count),next_steps(count);
        for (std::size_t i=0;i<count;++i) {
            const auto &w=windows[i];
            for (int zs=w.steps;zs;) {
                int z=take_site(zs),j=id[relative(all^w.mask^(1<<z),h)];
                if (j<0 || !windows[j].steps) continue;
                if (!(windows[windows[j].mirror].steps&(1<<((n-2-z+n)%n)))) continue;
                fwd[i]|=1<<z;
                back[j]|=1<<((z+n-h)%n);
            }
        }
        std::vector<Ends> after(count),before(count),next_ends(count);
        for (std::size_t i=0;i<count;++i) {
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
                    int b=take_site(bs),prior=id[relative(w.mask^(1<<b)^(1<<z),n-1)];
                    int zp=(z+1)%n,bp=(b+1)%n;
                    if (prior<0 || !(sliding[prior][zp]&(1<<bp))) continue;
                    bool supported=false;
                    for (int as=w.mask^(1<<b);as;) {
                        int a=take_site(as);
                        if (!(w.ends[a]&(1<<b))) continue;
                        int cs=past[a]&sliding[i][a]&~(1<<z);
                        if (cs && !marked.empty()) cs&=blue[i].decode(marked[offset(int(i),a,b,z)]);
                        if (cs) {
                            after[i][a]|=cs;
                            next_ends[i][a]|=1<<b;
                            supported=true;
                        }
                    }
                    if (supported) {
                        next_steps[i]|=1<<z;
                        before[prior][zp]|=1<<bp;
                    }
                }
            }
        }
        for (std::size_t i=0;i<count;++i) {
            for (int bits=windows[i].mask;bits;) {
                int a=take_site(bits);
                sliding[i][a]=after[i][a]&before[i][a];
            }
            windows[i].steps=next_steps[i];
            windows[i].ends=next_ends[i];
        }
        reflect_ends();
    }
    void save_edges(const char *path) const {
        std::ofstream out(path);
        for (std::size_t i=0;i<windows.size();++i) {
            int m=windows[i].mask;
            out<<m;
            for (int rs=m;rs;) out<<' '<<sliding[i][take_site(rs)];
            out<<'\n';
        }
        if (!out) throw std::runtime_error("cannot save sliding edges");
    }
};
}
#ifndef WRAPPED4_SLIDING_WINDOW_LIBRARY
int main(int argc,char **argv) {
    if (argc!=6 && argc!=7) return 2;
    int n=std::stoi(argv[1]);
    if (n<7 || n>21 || n%2==0) return 2;
    Sliding g(n,argv[2],argv[3]);
    if (argc==7) g.descend(argv[6]);
    for (int pass=0;;++pass) {
        auto before=g.counts();
        std::cout<<"Pass "<<pass<<" masks "<<before[0]<<" omissions "<<before[1]
                 <<" endpoint pairs "<<before[2]<<" sliding edges "<<before[3]<<std::endl;
        g.update();
        if (g.counts()==before) break;
    }
    g.write(argv[4]);
    g.save_edges(argv[5]);
}
#endif
