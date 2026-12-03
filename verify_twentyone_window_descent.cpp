// Refine necessary window conditions by neighboring boards and by overlapping rank arcs.
#define WRAPPED4_WINDOW_TRAVEL_LIBRARY
#include "verify_twentyone_window_travel.cpp"

namespace {
struct Turn {
    int n, start;
    std::array<int,21> site{};
    std::array<int,16> difference{};

    Turn(int size, int origin, int direction) : n(size), start(origin) {
        for (int x=0;x<n;++x) {
            int local=(x-start+n)%n;
            site[x]=local>=4?x:(start+(local+direction+4)%4)%n;
        }
        for (int v=0;v<16;++v)
            for (int k=0;k<4;++k) if (v&(1<<k)) {
                int x=(start+k)%n;
                difference[v]^=(1<<x)^(1<<site[x]);
            }
    }

    int apply(int m) const {
        int v=((m>>start)|((m&((1<<start)-1))<<(n-start)))&15;
        return m^difference[v];
    }
};

struct Necessary : Profiles {
    Necessary(int size, const char *file, int threshold) : Profiles(size,file) {
        for (auto &w:windows)
            if (w.score<threshold) w.steps=0;
    }

    // A reflected board exchanges the first and last ranks in this window.
    void reflect_ends() {
        effective.assign(windows.size(),{});
        firsts.assign(windows.size(),0);
        lasts.assign(windows.size(),0);
        for (std::size_t i=0;i<windows.size();++i) {
            const auto &w=windows[i], &r=windows.at(w.mirror);
            if (!w.steps || !r.steps) continue;
            for (int f=w.mask;f;f&=f-1) {
                int a=__builtin_ctz(unsigned(f)), ar=(h-1-a+n)%n;
                for (int bs=w.ends[a];bs;bs&=bs-1) {
                    int b=__builtin_ctz(unsigned(bs)), br=(h-1-b+n)%n;
                    if (r.ends[br]&(1<<ar)) {
                        effective[i][a]|=1<<b;
                        firsts[i]|=1<<a;
                        lasts[i]|=1<<b;
                    }
                }
            }
        }
        for (std::size_t i=0;i<windows.size();++i) {
            windows[i].ends=effective[i];
            if (!firsts[i]) windows[i].steps=0;
        }
    }

    void descend_from(const Necessary &shorter) {
        for (int start=0;start<n;++start) {
            Turn forward(n,start,1), backward(n,start,-1);
            for (int direction : {-1,1}) {
                const Turn &g=direction==1?forward:backward, &inv=direction==1?backward:forward;
                for (auto &w:windows) if (w.steps) {
                    int j=shorter.id[g.apply(w.mask)];
                    if (j<0) {
                        w.steps=0;
                        continue;
                    }
                    const auto &target=shorter.windows[j];
                    w.steps&=inv.apply(target.steps);
                    for (int f=w.mask;w.steps && f;f&=f-1) {
                        int a=__builtin_ctz(unsigned(f));
                        w.ends[a]&=inv.apply(target.ends[g.site[a]]);
                    }
                }
            }
        }
        reflect_ends();
    }

    std::array<long long,3> sizes() const {
        std::array<long long,3> result{};
        for (const auto &w:windows) if (w.steps) {
            ++result[0];
            result[1]+=pop(w.steps);
            for (int bs:w.ends) result[2]+=pop(bs);
        }
        return result;
    }

    void consistent(bool iterate) {
        reflect_ends();
        for (int pass=0;;++pass) {
            auto before=sizes();
            std::cerr<<"Window pass "<<pass<<" masks "<<before[0]<<" links "<<before[1]
                     <<" endpoint pairs "<<before[2]<<'\n';
            if (!iterate) break;
            std::vector<Ends> retained(windows.size());
            std::vector<int> links(windows.size());
            for (std::size_t i=0;i<windows.size();++i) {
                const auto &w=windows[i];
                for (int zs=w.steps;zs;zs&=zs-1) {
                    int z=__builtin_ctz(unsigned(zs)), j=id[relative(all^w.mask^(1<<z),h)];
                    if (j<0 || !firsts[j]) continue;
                    Ends left{},right{};
                    supported(int(i),j,z,left,right);
                    for (int f=firsts[i];f;f&=f-1) {
                        int a=__builtin_ctz(unsigned(f));
                        if (left[a]) {
                            retained[i][a]|=left[a];
                            links[i]|=1<<z;
                        }
                    }
                }
            }
            for (std::size_t i=0;i<windows.size();++i) {
                windows[i].ends=retained[i];
                windows[i].steps=links[i];
            }
            reflect_ends();
            if (sizes()==before) break;
        }
    }

    void write(const char *path) const {
        std::ofstream out(path);
        for (const auto &w:windows) {
            out<<w.mask<<' '<<w.mirror<<' '<<w.steps;
            for (int f=w.mask;f;f&=f-1) out<<' '<<w.ends[__builtin_ctz(unsigned(f))];
            out<<'\n';
        }
        if (!out) throw std::runtime_error("cannot save window graph");
    }
};
}

#ifndef WRAPPED4_WINDOW_DESCENT_LIBRARY
int main(int argc,char **argv) {
    if (argc!=6 && argc!=7) return 2;
    int n=std::stoi(argv[1]), threshold=std::stoi(argv[3]);
    std::string mode=argv[5];
    if (n<7 || n>21 || n%2==0 || threshold<0 || (mode!="fixed" && mode!="once")) return 2;
    Necessary current(n,argv[2],threshold);
    if (argc==7) {
        Necessary shorter(n,argv[6],0);
        shorter.reflect_ends();
        current.descend_from(shorter);
    }
    current.consistent(mode=="fixed");
    current.write(argv[4]);
}
#endif
