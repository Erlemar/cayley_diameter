// Count boards in a signed travel band that can pass two disjoint rank windows.
#define WRAPPED4_TRAVEL_DISTRIBUTION_LIBRARY
#include "verify_twentyone_pattern_travel.cpp"
#include <array>
#include <fstream>
#include <string>

namespace {
using Pair = Counts<std::uint32_t>;
struct Window {
    int mask, mirror, steps, score;
    std::array<int,21> ends{};
};
using Ends = std::array<int,21>;
struct Profiles {
    int n,h,all,maximum;
    std::vector<int> id;
    std::vector<Window> windows;
    std::vector<Pair> prices, cumulative;
    std::vector<Segment> segments;
    std::vector<Pair> middle;
    std::vector<Ends> effective;
    std::vector<int> firsts,lasts;
    std::vector<int> marked_row;
    std::vector<std::uint16_t> marked;
    std::vector<std::array<unsigned char,21>> ordinal;

    Profiles(int size, const char *path) : n(size), h(n/2), all((1<<n)-1),
            maximum(h*h), id(all+1,-1) {
        std::ifstream input(path);
        int m,r,steps;
        while (input>>m>>r>>steps) {
            if (m<0 || m>all || pop(m)!=h || id[m]>=0) throw std::runtime_error("invalid mask");
            Window row{m,r,steps,0,{}};
            for (int bits=m;bits;bits&=bits-1) {
                int a=__builtin_ctz(unsigned(bits));
                if (!(input>>row.ends[a])) throw std::runtime_error("missing endpoint row");
                row.score+=pop(row.ends[a]);
            }
            row.score*=pop(steps);
            id[m]=int(windows.size());
            windows.push_back(row);
        }
        if (!input.eof() || windows.empty()) throw std::runtime_error("invalid graph");
    }

    int relative(int m, int shift) const {
        return (m>>shift)|((m&((1<<shift)-1))<<(n-shift));
    }

    void read_marks(const char *path) {
        std::ifstream file(path,std::ios::binary);
        std::uint32_t head[2],m;
        if (!file.read(reinterpret_cast<char*>(head),sizeof head) || head[0]!=0x57344d4b || head[1]!=unsigned(n))
            throw std::runtime_error("invalid four-mark header");
        int stride=h*h*(h+1), live=0;
        for (const auto &w:windows) live+=w.steps!=0;
        marked.resize(std::size_t(live)*stride);
        marked_row.assign(windows.size(),-1);
        ordinal.resize(windows.size());
        for (int k=0;k<live;++k) {
            if (!file.read(reinterpret_cast<char*>(&m),sizeof m) || m>unsigned(all)) throw std::runtime_error("invalid four-mark mask");
            int i=id[m];
            if (i<0 || !windows[i].steps || marked_row[i]>=0) throw std::runtime_error("unexpected four-mark row");
            marked_row[i]=k;
            int red=0,blue=0;
            for (int x=0;x<n;++x) ordinal[i][x]=(m&(1<<x))?red++:blue++;
            auto *data=marked.data()+std::size_t(k)*stride;
            if (!file.read(reinterpret_cast<char*>(data),stride*sizeof(*data))) throw std::runtime_error("truncated four-mark row");
        }
        if (file.peek()!=EOF) throw std::runtime_error("trailing four-mark rows");
    }

    int blue_choices(int i,int a,int b,int z) const {
        const auto &v=ordinal[i];
        auto k=(std::size_t(marked_row[i])*h+v[a])*h+v[b];
        return marked[k*(h+1)+v[z]];
    }

    bool marked_extension(int i,int a,int b,int c,int z) const {
        if (marked.empty()) return true;
        int fm=a<0?firsts[i]:1<<a;
        int zm=z<0?windows[i].steps:windows[i].steps&(1<<z);
        for (;fm;fm&=fm-1) {
            int first=__builtin_ctz(unsigned(fm));
            int bm=b<0?effective[i][first]:effective[i][first]&(1<<b);
            for (;bm;bm&=bm-1) {
                int last=__builtin_ctz(unsigned(bm));
                for (int ds=zm;ds;ds&=ds-1) {
                    int omitted=__builtin_ctz(unsigned(ds));
                    int choices=blue_choices(i,first,last,omitted);
                    if (c<0?choices!=0:(choices&(1<<ordinal[i][c]))) return true;
                }
            }
        }
        return false;
    }

    void build(int threshold) {
        std::vector<std::vector<int>> layers(h-1);
        segments.resize(all+1);
        for (int m=1;m<=all;++m) if (pop(m)<=h-2) layers[pop(m)].push_back(m);
        middle.resize(1);
        middle[0].sign[0]=1;
        for (int j=1;j<=h-2;++j) middle=extend<std::uint32_t>(n,j,layers[j],segments,middle);
        int stride=maximum+1;
        prices.resize(windows.size()*stride);
        cumulative.resize(prices.size());
        effective.resize(windows.size());
        firsts.resize(windows.size());
        lasts.resize(windows.size());
        for (std::size_t i=0;i<windows.size();++i) {
            const auto &w=windows[i], &mirror=windows.at(w.mirror);
            if (!w.steps || !mirror.steps || std::min(w.score,mirror.score)<threshold) continue;
            Pair *out=prices.data()+i*stride;
            for (int f=w.mask;f;f&=f-1) {
                int a=__builtin_ctz(unsigned(f));
                for (int ends=w.ends[a];ends;ends&=ends-1) {
                    int b=__builtin_ctz(unsigned(ends));
                    if (a==b || !(w.mask&(1<<b))) throw std::runtime_error("invalid endpoints");
                    int ma=(h-1-a+n)%n, mb=(h-1-b+n)%n;
                    if (!(mirror.ends[mb]&(1<<ma))) continue;
                    effective[i][a]|=1<<b;
                    firsts[i]|=1<<a;
                    lasts[i]|=1<<b;
                    const auto &seg=segments[w.mask^(1<<a)^(1<<b)];
                    int cost=distance(n,0,a)+distance(n,h-1,b);
                    int flip=(pop(w.mask&((1<<a)-1))+pop(w.mask>>(b+1))-(a>b))&1;
                    for (int k=seg.lo;k<=seg.hi;++k) {
                        const auto &count=middle[seg.offset+k-seg.lo];
                        out[k+cost].sign[flip]+=count.sign[0];
                        out[k+cost].sign[flip^1]+=count.sign[1];
                    }
                }
            }
            Pair running{};
            for (int k=0;k<=maximum;++k) {
                running.sign[0]+=out[k].sign[0];
                running.sign[1]+=out[k].sign[1];
                cumulative[i*stride+k]=running;
            }
        }
    }

    void relations(int i, int j, int z, Ends &compatible_first, Ends &compatible_last) const {
        const auto &one=windows[i], &two=windows[j];
        int m=one.mask, other=all^m^(1<<z);
        for (int bset=lasts[i];bset;bset&=bset-1) {
            int b=__builtin_ctz(unsigned(bset));
            if (!(two.steps&(1<<((b+n-h)%n)))) continue;
            int prev=id[relative(m^(1<<b)^(1<<z),n-1)];
            if (prev<0 || !(firsts[prev]&(1<<((z+1)%n)))) continue;
            for (int ds=lasts[j];ds;ds&=ds-1) {
                int dr=__builtin_ctz(unsigned(ds)), d=(dr+h)%n;
                int before=id[relative(other^(1<<d)^(1<<b),h-1)];
                if (before>=0 && (firsts[before]&(1<<((b+n-h+1)%n))) &&
                    (windows[prev].steps&(1<<((d+1)%n))) &&
                    marked_extension(prev,(z+1)%n,-1,(b+1)%n,(d+1)%n) &&
                    marked_extension(before,(b+n-h+1)%n,-1,(d+n-h+1)%n,-1))
                    compatible_last[b]|=1<<dr;
            }
        }
        for (int cs=firsts[j];cs;cs&=cs-1) {
            int cr=__builtin_ctz(unsigned(cs)), c=(cr+h)%n;
            int next=id[relative(other^(1<<c)^(1<<z),h+1)];
            if (next<0 || !(lasts[next]&(1<<((z+n-h-1)%n))) ||
                !(windows[next].steps&(1<<((c+n-h-1)%n)))) continue;
            for (int aset=firsts[i];aset;aset&=aset-1) {
                int a=__builtin_ctz(unsigned(aset));
                int after=id[relative(m^(1<<a)^(1<<c),1)];
                if (after>=0 && (lasts[after]&(1<<((c+n-1)%n))) &&
                    (windows[after].steps&(1<<((a+n-1)%n))) &&
                    marked_extension(after,-1,(c+n-1)%n,-1,(a+n-1)%n) &&
                    marked_extension(next,-1,(z+n-h-1)%n,(a+n-h-1)%n,(c+n-h-1)%n))
                    compatible_first[a]|=1<<cr;
            }
        }
    }

    void supported(int i, int j, int z, Ends &left, Ends &right) const {
        Ends compatible_first{}, compatible_last{};
        relations(i,j,z,compatible_first,compatible_last);
        // Retain a pair on either panel only when a single pair on the other
        // satisfies both cross-panel conditions simultaneously.
        for (int aset=firsts[i];aset;aset&=aset-1) {
            int a=__builtin_ctz(unsigned(aset));
            for (int cs=compatible_first[a];cs;cs&=cs-1) {
                int c=__builtin_ctz(unsigned(cs));
                for (int bs=effective[i][a];bs;bs&=bs-1) {
                    int b=__builtin_ctz(unsigned(bs)), ds=compatible_last[b]&effective[j][c];
                    if (ds) {
                        left[a]|=1<<b;
                        right[c]|=ds;
                    }
                }
            }
        }
    }

    const Pair *restricted(int i, const Ends &allowed, bool cdf, std::array<Pair,101> &out) const {
        int stride=maximum+1, all_pairs=0, kept=0, m=windows[i].mask;
        for (int f=firsts[i];f;f&=f-1) {
            int a=__builtin_ctz(unsigned(f));
            all_pairs+=pop(effective[i][a]);
            kept+=pop(allowed[a]);
        }
        if (!kept) return nullptr;
        if (kept==all_pairs) return (cdf?cumulative:prices).data()+std::size_t(i)*stride;
        bool subtract=2*kept>all_pairs;
        if (subtract) std::copy_n(prices.data()+std::size_t(i)*stride,stride,out.begin());
        else std::fill_n(out.begin(),stride,Pair{});
        for (int f=firsts[i];f;f&=f-1) {
            int a=__builtin_ctz(unsigned(f));
            int bs=subtract?(effective[i][a]^allowed[a]):allowed[a];
            for (;bs;bs&=bs-1) {
                int b=__builtin_ctz(unsigned(bs));
                const auto &seg=segments[m^(1<<a)^(1<<b)];
                int cost=distance(n,0,a)+distance(n,h-1,b);
                int flip=(pop(m&((1<<a)-1))+pop(m>>(b+1))-(a>b))&1;
                for (int k=seg.lo;k<=seg.hi;++k) {
                    const auto &v=middle[seg.offset+k-seg.lo];
                    if (subtract) {
                        out[k+cost].sign[flip]-=v.sign[0];
                        out[k+cost].sign[flip^1]-=v.sign[1];
                    } else {
                        out[k+cost].sign[flip]+=v.sign[0];
                        out[k+cost].sign[flip^1]+=v.sign[1];
                    }
                }
            }
        }
        if (cdf) for (int k=1;k<=maximum;++k)
            for (int p : {0,1}) out[k].sign[p]+=out[k-1].sign[p];
        return out.data();
    }

    std::uint64_t combine(const Pair *one, const Pair *two, int flip, int lo_bound, int hi_bound) const {
        std::uint64_t total=0;
        for (int k=0;k<=maximum;++k) {
            int lo=std::max(0,lo_bound-k), hi=std::min(maximum,hi_bound-k);
            if (lo>hi) continue;
            for (int p : {0,1}) {
                auto ways=two[hi].sign[p^flip]-(lo?two[lo-1].sign[p^flip]:0);
                total+=std::uint64_t(one[k].sign[p])*ways;
            }
        }
        return total;
    }

    // Partition the left endpoint pairs by their exact compatible right
    // endpoints. Each left order then occurs in only one product.
    std::uint64_t joint(int i, int j, int z, int flip, int low, int high) const {
        Ends first{},last{};
        relations(i,j,z,first,last);
        struct Group { int cs,ds,other_last; Ends left{}; };
        std::array<Group,90> groups;
        std::array<Ends,21> physically_allowed{};
        bool physical=!marked.empty();
        if (physical) {
            int blue_first=1<<ordinal[j][(z+n-h)%n];
            for (int bs=lasts[i];bs;bs&=bs-1) {
                int b=__builtin_ctz(unsigned(bs)), blue_last=(b+n-h)%n;
                for (int cs=firsts[j];cs;cs&=cs-1) {
                    int c=__builtin_ctz(unsigned(cs));
                    for (int ds=effective[j][c];ds;ds&=ds-1) {
                        int d=__builtin_ctz(unsigned(ds));
                        if (blue_choices(j,c,d,blue_last)&blue_first)
                            physically_allowed[b][c]|=1<<d;
                    }
                }
            }
        }
        int size=0;
        for (int fs=firsts[i];fs;fs&=fs-1) {
            int a=__builtin_ctz(unsigned(fs));
            if (!first[a]) continue;
            for (int bs=effective[i][a];bs;bs&=bs-1) {
                int b=__builtin_ctz(unsigned(bs)), ds=last[b], cs=first[a], partner=physical?b:-1;
                if (physical) {
                    int keep=blue_choices(i,a,b,z);
                    for (int bits=cs;bits;bits&=bits-1) {
                        int c=__builtin_ctz(unsigned(bits));
                        if (!(keep&(1<<ordinal[i][(c+h)%n]))) cs^=1<<c;
                    }
                }
                if (!ds || !cs) continue;
                int k=0;
                while (k<size && (groups[k].cs!=cs || groups[k].ds!=ds || groups[k].other_last!=partner)) ++k;
                if (k==size) groups[size++]={cs,ds,partner,{}};
                groups[k].left[a]|=1<<b;
            }
        }
        std::uint64_t total=0;
        for (int k=0;k<size;++k) {
            const auto &g=groups[k];
            Ends permitted{};
            for (int cs=g.cs;cs;cs&=cs-1) {
                int c=__builtin_ctz(unsigned(cs));
                permitted[c]=effective[j][c]&g.ds;
                if (physical) permitted[c]&=physically_allowed[g.other_last][c];
            }
            std::array<Pair,101> left,right;
            auto two=restricted(j,permitted,true,right);
            if (two) total+=combine(restricted(i,g.left,false,left),two,flip,low,high);
        }
        return total;
    }

    unsigned __int128 count(int sign, int lower, int upper, const std::string &mode) const {
        unsigned __int128 boards=0;
        int stride=maximum+1;
        for (std::size_t i=0;i<windows.size();++i) {
            const auto &w=windows[i];
            const Pair &total=cumulative[i*stride+maximum];
            if (!total.sign[0] && !total.sign[1]) continue;
            int between=0;
            for (int bits=w.mask;bits;bits&=bits-1)
                between+=pop((all^w.mask)&((bits&-bits)-1));
            for (int steps=w.steps;steps;steps&=steps-1) {
                int z=__builtin_ctz(unsigned(steps));
                if (w.mask&(1<<z)) throw std::runtime_error("omitted site is inside");
                int other=all^w.mask^(1<<z);
                int j=id[relative(other,h)];
                if (j<0) continue;
                int wrap=pop(other&((1<<h)-1));
                int flip=sign ^ ((between+pop(other>>(z+1))+wrap*(h-wrap))&1);
                int extra=distance(n,n-1,z);
                if (mode=="--joint") {
                    boards+=joint(int(i),j,z,flip,lower-extra,upper-extra);
                    continue;
                }
                const Pair *one=prices.data()+i*stride;
                const Pair *two=cumulative.data()+std::size_t(j)*stride;
                std::array<Pair,101> first, second;
                if (mode=="--adjoining") {
                    Ends left{},right{};
                    supported(int(i),j,z,left,right);
                    one=restricted(int(i),left,false,first);
                    if (!one) continue;
                    two=restricted(j,right,true,second);
                    if (!two) continue;
                }
                boards+=combine(one,two,flip,lower-extra,upper-extra);
            }
        }
        return boards;
    }
};
}

#ifndef WRAPPED4_WINDOW_TRAVEL_LIBRARY
int main(int argc,char **argv) {
    if (argc<7 || argc>9) return 2;
    std::string mode=argc>=8?argv[7]:"two";
    if (mode!="two" && mode!="--adjoining" && mode!="--joint") return 2;
    if (argc==9 && mode!="--joint") return 2;
    int n=std::stoi(argv[1]), sign=std::stoi(argv[3]), lo=std::stoi(argv[4]),
        hi=std::stoi(argv[5]), threshold=std::stoi(argv[6]);
    if (n<7 || n>21 || n%2==0 || (sign & ~1) || lo<0 || hi<lo || threshold<0) return 2;
    Profiles table(n,argv[2]);
    if (argc==9) table.read_marks(argv[8]);
    table.build(threshold);
    auto result=table.count(sign,lo,hi,mode);
    std::string digits;
    do {
        digits.push_back(char('0'+result%10));
        result/=10;
    } while (result);
    std::reverse(digits.begin(),digits.end());
    std::cout << digits << '\n';
}
#endif
