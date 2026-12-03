// Exact distribution of the sum of crossing scores at two prescribed phases.
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef WRAPPED4_PAIRED_WINDOWS
#include "twentyone_target_phase_masks.hpp"
#endif

#ifdef WRAPPED4_RADIUS_PHYSICAL
bool covered_sharp_board(const int*,int);
#endif

namespace paired_crossings {
int bit(int i) { return 1<<i; }
int pop(int mask) { return __builtin_popcount(unsigned(mask)); }
using Phases=std::array<int,2>;

#ifdef WRAPPED4_PAIRED_WINDOWS
struct PhaseWindows : TargetPhaseMasks {
    std::vector<int> complete;
    std::array<int,n> where{};

    PhaseWindows(const std::string& path,bool even_only):TargetPhaseMasks(path,even_only),complete(1<<n) {
        for (int s=0;s<n;++s) {
            int m=rotate((1<<10)-1,s),rest=full^m;
            for (int extension=rest;;extension=(extension-1)&rest) {
                complete[m|extension]|=bit(s);
                if (!extension) break;
            }
        }
    }
    Phases allowed(const std::vector<int>& p,int i,int m,int next,Phases phases) {
        int y=p[i];
        where[y]=i;
        int run=1;
        while (run<=i && run<7 && (p[i-run]+run)%n==y) ++run;
        if (run>=3) {
            constexpr int widths[2][11]={{3,3,3,3,3,3,4,4,5,5,5},{3,3,3,3,3,3,4,5,6,6,7}};
            for (int sign=0;sign<2;++sign) for (int bits=phases[sign];bits;bits&=bits-1) {
                int t=__builtin_ctz(unsigned(bits)),d=(y-i+t+n)%n;
                if (run>=widths[sign][std::min(d,n-d)]) phases[sign]^=bit(t);
            }
        }
        if (i<9 || !(phases[0]|phases[1])) return phases;
        int start=i-9,block=0;
        for (int j=start;j<=i;++j) block|=bit(p[j]);
        int normalized=rotate(block,-start);
        for (int sign=0;sign<2;++sign) if (phases[sign]) phases[sign]&=direct[sign][normalized];
        for (int windows=complete[next]^complete[m];windows && (phases[0]|phases[1]);windows&=windows-1) {
            int d=__builtin_ctz(unsigned(windows)),sites=0;
            for (int j=0;j<10;++j) sites|=bit(where[(d+j)%n]);
            int code=rotate(sites,-d);
            for (int sign=0;sign<2;++sign) if (phases[sign]) phases[sign]&=inverse[sign][code];
        }
        if (i>=11) {
            int o=i-10,last=i-1;
            block^=bit(p[i])|bit(p[o]);
            for (int sign=0;sign<2;++sign) for (int bits=phases[sign];bits;bits&=bits-1) {
                int t=__builtin_ctz(unsigned(bits));
                if (!graph[sign]->pass(o,rotate(block,t),(p[o]+t)%n,(p[last]+t)%n,(y+t)%n,(p[o-1]+t)%n))
                    phases[sign]^=bit(t);
            }
        }
        return phases;
    }
    void controls() {
        std::mt19937 random(4137);
        std::vector<int> p(n);
        std::iota(p.begin(),p.end(),0);
        int checks=0,surviving=0;
        for (int trial=0;trial<192;++trial) {
            if (trial) std::shuffle(p.begin(),p.end(),random);
            int m=0;
            for (int i=0;i<n;++i) {
                int next=m|bit(p[i]);
                auto seen=allowed(p,i,m,next,{full,full});
                for (int sign=0;sign<2;++sign) for (int t=0;t<n;++t) {
                    std::array<int,n> a,inv;
                    inv.fill(-1);
                    for (int j=0;j<=i;++j) {a[j]=(p[j]+t)%n;inv[a[j]]=j;}
                    int run=1;
                    while (run<=i && a[i-run]==(a[i]-run+n)%n) ++run;
                    int offset=(a[i]-i+n)%n;
                    constexpr int required[2][11]={{3,3,3,3,3,3,4,4,5,5,5},{3,3,3,3,3,3,4,5,6,6,7}};
                    bool ok=run<required[sign][std::min(offset,n-offset)];
                    if (i>=9) {
                        int start=i-9,mask=0;
                        for (int j=start;j<=i;++j) mask|=bit(a[j]);
                        ok&=graph[sign]->id[graph[sign]->g.relative(mask,start)]>=0;
                        for (int d=0;d<n;++d) {
                            if ((a[i]-d+n)%n>=10) continue;
                            int sites=0;
                            for (int j=0;j<10;++j) {
                                int u=inv[(d+j)%n];
                                if (u>=0) sites|=bit(u);
                            }
                            if (pop(sites)==10) ok&=graph[sign]->id[graph[sign]->g.relative(sites,d)]>=0;
                        }
                    }
                    if (i>=11) {
                        int o=i-10,mask=0;
                        for (int j=o;j<i;++j) mask|=bit(a[j]);
                        ok&=graph[sign]->pass(o,mask,a[o],a[i-1],a[i],a[o-1]);
                    }
                    if (ok!=bool(seen[sign]&bit(t))) throw std::runtime_error("Incorrect exposed phase");
                    ++checks;surviving+=ok;
                }
                m=next;
            }
        }
        std::cout<<"Literal phased window comparisons "<<checks<<" permitting "<<surviving<<std::endl;
    }
};
#endif

struct Interval {
    int used=0,unused=0;
};

struct RadiusRow {
    std::uint64_t boards=0,orbits=0;
    int maximum=-1;
};

class CrossingLayers {
    int n,shift,limit,full;
    std::vector<std::array<Interval,2>> arcs;
    std::vector<int> prefix,suffix;
    std::vector<int> differences,residues,greater,reflected;
    std::vector<std::array<RadiusRow,2>> radii;
    void visit(int mask,int i,int score,int inversions,int energy,int sum,int squares) {
        if (i==n) {
            int stabilizer=0;
            for (int shift=0;shift<n;++shift) if (differences[shift]==differences[0]) {
                int j=1;
                while (j<n && differences[(shift+j)%n]==differences[j]) ++j;
                if (j==n) ++stabilizer;
                else if (differences[(shift+j)%n]<differences[j]) return;
            }
            int best=squares-sum*(sum/n);
            for (int z=0;z<n-1;++z) if (residues[z]) {
                squares+=residues[z]*n*(2*z+n);
                sum+=residues[z]*n;
                best=std::min(best,squares-sum*(sum/n));
            }
            int num=n*inversions-energy+best;
            if (num<0 || num%n || n%stabilizer) throw std::runtime_error("Incorrect reflected radius");
            int parity=(inversions+(n-1)/2)%2;
            auto& row=radii[score][parity];
            row.boards+=n/stabilizer;
            ++row.orbits;
            row.maximum=std::max(row.maximum,num/n);
            return;
        }
        for (int rest=full^mask;rest;rest&=rest-1) {
            int y=__builtin_ctz(unsigned(rest)),next=mask|bit(y),d=(y-i+n)%n;
            if (i && d<differences[0]) continue;
            int value=score+cost(mask,i,y);
            if (value+suffix[next]>limit) continue;
            int distance=reflected[y]-i,z=(distance+n)%n;
            differences[i]=d;
            ++residues[z];
            visit(next,i+1,value,inversions+pop(mask&greater[y]),energy+distance*distance,
                  sum+z,squares+z*z);
            --residues[z];
        }
    }
public:
    CrossingLayers(int size,int s,int cap):n(size),shift(s),limit(cap),full(bit(n)-1),
        arcs(n*n),prefix(full+1,100000),suffix(full+1,100000) {
        for (int i=0;i<n;++i) for (int y=0;y<n;++y) for (int phase=0;phase<2;++phase) {
            int add=phase*shift, u=(y+add+n-1)%n;
            auto& interval=arcs[i*n+y][phase];
            for (int z=0;z<n;++z) {
                int v=(z+add+n-1)%n;
                if (i<=v && v<u) interval.used|=bit(z);
                if (u<v && v<i) interval.unused|=bit(z);
            }
        }
        prefix[0]=suffix[full]=0;
        for (int mask=0;mask<full;++mask) {
            int i=pop(mask);
            for (int rest=full^mask;rest;rest&=rest-1) {
                int y=__builtin_ctz(unsigned(rest)),next=mask|bit(y);
                prefix[next]=std::min(prefix[next],prefix[mask]+cost(mask,i,y));
            }
        }
        for (int mask=full-1;mask>=0;--mask) {
            int i=pop(mask);
            for (int rest=full^mask;rest;rest&=rest-1) {
                int y=__builtin_ctz(unsigned(rest)),next=mask|bit(y);
                suffix[mask]=std::min(suffix[mask],suffix[next]+cost(mask,i,y));
            }
        }
    }
    int cost(int mask,int i,int y) const {
        int total=0;
        for (auto& arc:arcs[i*n+y])
            total+=pop(mask&arc.used)+pop((full^mask)&arc.unused);
        return total;
    }
    void audit_radii() {
        differences.resize(n);
        residues.assign(n,0);
        greater.assign(n,0);
        reflected.resize(n);
        radii.resize(limit+1);
        for (int y=0;y<n;++y) {
            reflected[y]=(n-y)%n;
            for (int z=0;z<n;++z) if ((n-z)%n>reflected[y]) greater[y]|=bit(z);
        }
        visit(0,0,0,0,0,0,0);
        for (int g=0;g<=limit;++g) for (int sign=0;sign<=1;++sign) {
            const auto& r=radii[g][sign];
            std::cout<<"Score "<<g<<" sign "<<sign<<" boards "<<r.boards<<" orbits "<<r.orbits
                     <<" maximum "<<r.maximum<<std::endl;
        }
    }
    void screen_radius(int radius,bool cyclic,bool finish=false,bool sharp=false,const std::string& graphs="") const {
        constexpr int neg=-100000000;
        std::vector<unsigned char> live(full+1);
        std::vector<int> viable(full+1,0),forward(full+1),back(full+1);
        std::vector<std::vector<int>> levels(n+1);
        for (int m=0;m<=full;++m) if (prefix[m]+suffix[m]<=limit) {
            live[m]=1;
            levels[pop(m)].push_back(m);
            for (int rest=full^m;rest;rest&=rest-1) {
                int y=__builtin_ctz(unsigned(rest));
                if (prefix[m]+cost(m,pop(m),y)+suffix[m|bit(y)]<=limit) viable[m]|=bit(y);
            }
        }
        std::vector<int> above(n,0),linear(n*n);
        for (int y=0;y<n;++y) {
            int v=(n-y)%n;
            for (int z=0;z<n;++z) if ((n-z)%n>v) above[y]|=bit(z);
            for (int i=0;i<n;++i) linear[i*n+y]=v-i;
        }
        auto rotate=[&](int m,int s) { return int((std::uint64_t(m)<<s)&full)|(m>>(n-s)); };
        if (sharp) for (int i=8;i<=13;++i) for (int j=0;j<n;++j)
            live[rotate(bit(i)-1,j)]=0;
        auto covered=[&]() {
            if (sharp) std::cout<<"All phases covered score "<<limit<<" sign "<<(radius==42?"even":"both")<<std::endl;
            else std::cout<<"All paths covered at radius "<<radius<<" score "<<limit<<std::endl;
        };
        auto cyclic_support=[&]() {
            bool changed=true;
            while (changed) {
                changed=false;
                for (int i=0;i<=n;++i) for (int m:levels[i]) if (live[m]) {
                    int mirror=0;
                    for (int bits=m;bits;bits&=bits-1) {
                        int y=__builtin_ctz(unsigned(bits));
                        mirror|=bit((i-shift-y+2*n)%n);
                    }
                    if (!live[mirror] || !live[rotate(full^m,(n-i)%n)]) {
                        live[m]=0;
                        changed=true;
                    }
                }
                for (int i=0;i<n;++i) for (int m:levels[i]) {
                    if (!live[m]) { viable[m]=0; continue; }
                    for (int rest=viable[m];rest;rest&=rest-1) {
                        int y=__builtin_ctz(unsigned(rest)),next=m|bit(y);
                        bool shorter=i==0,longer=i+1==n;
                        if (live[next]) {
                            for (int b=m;b && !shorter;b&=b-1)
                                shorter=viable[rotate(m^(b&-b),n-1)]&bit((y+n-1)%n);
                            for (int b=full^next;b && !longer;b&=b-1)
                                longer=viable[rotate(m|(b&-b),1)]&bit((y+1)%n);
                        }
                        if (!live[next] || !shorter || !longer) {
                            viable[m]^=bit(y);
                            changed=true;
                        }
                    }
                    if (!viable[m]) { live[m]=0; changed=true; }
                }
            }
        };
        for (int penalty:{n,3*n/2,2*n,0,n/2,3*n}) {
            for (int c=0;c<n;++c) {
                std::vector<int> fixed(n*n);
                for (int i=0;i<n;++i) for (int y=0;y<n;++y) {
                    int r=linear[i*n+y],z=(r-c+2*n)%n;
                    z=std::min(z,n-z);
                    fixed[i*n+y]=z*z-r*r;
                }
                auto price=[&](int m,int i,int y) {
                    return n*pop(m&above[y])+fixed[i*n+y]-penalty*cost(m,i,y);
                };
                std::fill(forward.begin(),forward.end(),neg);
                std::fill(back.begin(),back.end(),neg);
                forward[0]=back[full]=0;
                for (int i=0;i<n;++i) for (int m:levels[i]) if (live[m] && forward[m]!=neg) {
                    for (int rest=viable[m];rest;rest&=rest-1) {
                        int y=__builtin_ctz(unsigned(rest)),next=m|bit(y);
                        if (live[next]) forward[next]=std::max(forward[next],forward[m]+price(m,i,y));
                    }
                }
                if (forward[full]==neg) {
                    covered();
                    return;
                }
                for (int i=n-1;i>=0;--i) for (int m:levels[i]) if (live[m] && forward[m]!=neg) {
                    for (int rest=viable[m];rest;rest&=rest-1) {
                        int y=__builtin_ctz(unsigned(rest)),next=m|bit(y);
                        if (live[next] && back[next]!=neg) back[m]=std::max(back[m],back[next]+price(m,i,y));
                    }
                }
                int remain=0,middle=0;
                for (int i=0;i<=n;++i) for (int m:levels[i]) if (live[m]) {
                    if (forward[m]==neg || back[m]==neg || forward[m]+back[m]+penalty*limit<n*(radius+1))
                        live[m]=0;
                    else {
                        ++remain;
                        middle+=i==n/2;
                    }
                }
                if (c==n-1 || !middle)
                    std::cout<<"Penalty "<<penalty<<" center "<<c<<" live "<<remain<<" middle "<<middle<<std::endl;
                if (!middle) {
                    covered();
                    return;
                }
                if (cyclic && c==n-1) cyclic_support();
            }
        }
        if (!finish) {
            std::cout<<"Some paths still require a radius test at score "<<limit<<std::endl;
            return;
        }
        std::vector<int> order(n),hist(n);
        std::uint64_t visited=0,leaves=0,sharp_tests=0,charts=0;
        int witnessed=-1;
#ifdef WRAPPED4_PAIRED_WINDOWS
        std::unique_ptr<PhaseWindows> windows;
        if (!graphs.empty()) windows=std::make_unique<PhaseWindows>(graphs,radius==42);
#endif
        std::function<bool(int,int,int,Phases)> search=[&](int m,int i,int g,Phases phases) {
            ++visited;
            if (i==n) {
                ++leaves;
                int inv=0,energy=0,sum=0,squares=0,prior=0;
                std::fill(hist.begin(),hist.end(),0);
                for (int j=0;j<n;++j) {
                    int y=order[j],r=linear[j*n+y],z=(r+n)%n;
                    inv+=pop(prior&above[y]);
                    prior|=bit(y);
                    energy+=r*r;
                    sum+=z;
                    squares+=z*z;
                    ++hist[z];
                }
                int v=squares-sum*(sum/n);
                for (int z=0;z<n-1;++z) {
                    squares+=hist[z]*n*(2*z+n);
                    sum+=hist[z]*n;
                    v=std::min(v,squares-sum*(sum/n));
                }
                int rho=(n*inv-energy+v)/n;
                if (rho<=radius) return true;
                int sign=(inv+(n-1)/2)%2;
                if (sharp && ((radius==42 && sign) || (!sign && rho<=42))) return true;
                for (int j=0;j<n;++j) {
                    int used=0;
                    for (int k=0;k<n;++k) {
                        int y=(order[(j+k)%n]-j+n)%n;
                        if (!(viable[used]&bit(y))) return true;
                        used|=bit(y);
                    }
                }
                if (sharp) {
                    ++sharp_tests;
                    int runs=0;
                    std::array<int,21> differences{};
                    for (int j=0;j<n;++j) {
                        runs+=order[(j+1)%n]!=(order[j]+1)%n;
                        ++differences[(order[j]-j+n)%n];
                    }
                    if (runs<=12-sign || *std::max_element(differences.begin(),differences.end())>=12) return true;
                    for (int t=0;t<n;++t) {
                        int previous=0,inverted=0,footrule=0,excedances=0;
                        for (int j=0;j<n;++j) {
                            int y=(order[j]+t)%n;
                            inverted+=pop(previous>>(y+1));
                            previous|=bit(y);
                            footrule+=std::abs(y-j);
                            excedances+=y>j;
                        }
                        int q=footrule-inverted;
                        if (q<=8 || q==excedances) return true;
                    }
                    for (int t=0;t<n;++t) {
                        if (!(phases[sign]&bit(t))) continue;
                        std::array<int,21> board;
                        int travel=0;
                        for (int j=0;j<n;++j) {
                            board[j]=(order[j]+t)%n;
                            int d=std::abs(board[j]-j);
                            travel+=std::min(d,n-d);
                        }
                        if (travel<(sign?124:135) || travel>(sign?183:179)) continue;
                        bool half=false;
                        for (int j=0;j<n && !half;++j) for (int w:{9,10}) {
                            int exits=0;
                            for (int a=0;a<w;++a) exits+=(board[(j+a)%n]-j+n)%n>=w;
                            if (exits<=4 || (!sign && w==10 && exits==5)) half=true;
                        }
                        if (half) continue;
                        ++charts;
#ifdef WRAPPED4_RADIUS_PHYSICAL
                        if (covered_sharp_board(board.data(),38-sign)) continue;
#endif
                        std::cout<<"Unresolved phase "<<t<<std::endl;
                        witnessed=rho;
                        return false;
                    }
                    return true;
                }
                witnessed=rho;
                std::cout<<"Radius witness "<<rho<<" score "<<g<<" board";
                for (int y:order) std::cout<<' '<<y;
                std::cout<<std::endl;
                return false;
            }
            int choices=full^m,window=0;
            for (int j=i;j>=0 && choices;--j) {
                if (j<i) window|=bit(order[j]);
                choices&=rotate(viable[rotate(window,(n-j)%n)],j);
            }
            for (;choices;choices&=choices-1) {
                int y=__builtin_ctz(unsigned(choices)),next=m|bit(y);
                if (i && (y-i+n)%n<order[0]) continue;
                int score=g+cost(m,i,y);
                if (score+suffix[next]>limit) continue;
                order[i]=y;
                auto remaining=phases;
#ifdef WRAPPED4_PAIRED_WINDOWS
                if (windows) {
                    remaining=windows->allowed(order,i,m,next,phases);
                    if (!(remaining[0]|remaining[1])) continue;
                }
#endif
                if (!search(next,i+1,score,remaining)) return false;
            }
            return true;
        };
        search(0,0,0,{full,(sharp && radius==42)?0:full});
        std::cout<<"Final visits "<<visited<<" leaves "<<leaves<<" structural "<<sharp_tests<<" charts "<<charts<<std::endl;
        if (witnessed<0) covered();
    }
    void census() const {
        std::vector<size_t> starts(full+2);
        for (int mask=0;mask<=full;++mask)
            starts[mask+1]=starts[mask]+std::max(0,limit-prefix[mask]-suffix[mask]+1);
        std::vector<std::uint64_t> counts(starts.back(),0);
        counts[starts[full]]=1;
        for (int mask=full-1;mask>=0;--mask) {
            if (starts[mask+1]==starts[mask]) continue;
            int i=pop(mask);
            for (int rest=full^mask;rest;rest&=rest-1) {
                int y=__builtin_ctz(unsigned(rest)),next=mask|bit(y);
                int delta=cost(mask,i,y)+suffix[next]-suffix[mask];
                size_t width=starts[mask+1]-starts[mask];
                if (delta>=int(width)) continue;
                for (size_t j=0;j<width-delta;++j) {
                    auto& target=counts[starts[mask]+delta+j];
                    if (starts[next]+j>=starts[next+1]) throw std::runtime_error("Missing suffix");
                    auto term=counts[starts[next]+j];
                    if (term>std::numeric_limits<std::uint64_t>::max()-target)
                        throw std::overflow_error("Census exceeds 64 bits");
                    target+=term;
                }
            }
        }
        std::cout<<"States "<<full+1<<" coefficients "<<starts.back()<<std::endl;
        for (int g=suffix[0];g<=limit;++g)
            std::cout<<"Size "<<n<<" phase "<<shift<<" score "<<g<<" boards "<<counts[g-suffix[0]]<<std::endl;
    }
};
}

int main(int argc,char** argv) {
#ifdef WRAPPED4_PAIRED_WINDOWS
    if (argc==3 && std::string(argv[1])=="--check-windows") {
        paired_crossings::PhaseWindows(argv[2],false).controls();
        return 0;
    }
#endif
    if (argc<4 || argc>7) return 2;
    int n=std::stoi(argv[1]),s=std::stoi(argv[2]),k=std::stoi(argv[3]);
    if (n<3 || n>21 || s<1 || s>=n || k<0 || k>n*n) return 2;
    paired_crossings::CrossingLayers layers(n,s,k);
    if (argc==4) layers.census();
    else if (argc==5 && std::string(argv[4])=="--radii") layers.audit_radii();
    else if (argc==6 && (std::string(argv[4])=="--screen" || std::string(argv[4])=="--cyclic" ||
                         std::string(argv[4])=="--finish" || std::string(argv[4])=="--sharp")) {
        std::string mode=argv[4];
        int radius=std::stoi(argv[5]);
        if (mode=="--sharp" && (n!=21 || (radius!=37 && radius!=42))) return 2;
        layers.screen_radius(radius,mode!="--screen",mode=="--finish" || mode=="--sharp",mode=="--sharp");
    }
#ifdef WRAPPED4_PAIRED_WINDOWS
    else if (argc==7 && std::string(argv[4])=="--windows" && n==21) {
        int radius=std::stoi(argv[5]);
        if (radius!=37 && radius!=42) return 2;
        layers.screen_radius(radius,true,true,true,argv[6]);
    }
#endif
    else return 2;
}
