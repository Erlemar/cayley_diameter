// Generate the 21-site products of distinct cyclic adjacent swaps, up to common intervals and rotation.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
#ifdef DISTINCT_ADJACENT_CENSUS_SIZE
constexpr int n = DISTINCT_ADJACENT_CENSUS_SIZE;
#else
constexpr int n = 21;
#endif
static_assert(n>=5 && n<=21 && n%2==1);
constexpr unsigned full = (1u<<n)-1;
using Board = std::array<int,n>;
unsigned rotate(unsigned mask) {
    return ((mask<<1)&full)|(mask>>(n-1));
}
std::array<bool,1u<<n> interval{};
std::array<std::array<std::uint64_t,2>,10> count{};

bool has_common(const Board& p) {
    unsigned first = 0;
    for (int i=0;i<8;++i) first |= 1u<<p[i];
    for (int a=0;a<n;++a) {
        unsigned nine = first|(1u<<p[(a+8)%n]);
        if (interval[first] || interval[nine] || interval[nine|(1u<<p[(a+9)%n])])
            return true;
        first = nine^(1u<<p[a]);
    }
    return false;
}

void output(const Board& p,int row,std::ostream& out) {
    ++count[row][0];
    if (has_common(p)) return;
    ++count[row][1];
    out<<(row==9 ? 333 : (row==8 ? 22 : 1));
    for (int x:p) out<<' '<<x;
    out<<'\n';
}

void order_cycle(Board& p,const std::vector<int>& seq) {
    for (unsigned i=0;i<seq.size();++i) p[seq[i]]=seq[(i+1)%seq.size()];
}

template<class Sink>
void assign(const std::vector<int>& lengths,unsigned part,int at,Board& p,Sink& sink) {
    if (part==lengths.size()) {
        if (at!=n) throw std::logic_error("Component lengths");
        sink(p);
        return;
    }
    int len=lengths[part];
    if (len==1) {
        p[at]=at;
        assign(lengths,part+1,at+1,p,sink);
        return;
    }
    std::vector<int> cycle(len);
    for (unsigned mask=0;mask<(1u<<(len-2));++mask) {
        int left=1,right=len-1;
        cycle[0]=at;
        for (int i=1;i<len-1;++i) {
            if (mask&(1u<<(i-1))) cycle[left++]=at+i;
            else cycle[right--]=at+i;
        }
        cycle[left]=at+len-1;
        order_cycle(p,cycle);
        assign(lengths,part+1,at+len,p,sink);
    }
}

void complete_lengths(std::vector<int>& lengths,int remaining,Board& p,int row,std::ostream& out) {
    if (!remaining) {
        auto sink=[&](const Board& v){ output(v,row,out); };
        assign(lengths,0,0,p,sink);
        return;
    }
    for (int k=1;k<=remaining;++k) {
        lengths.push_back(k);
        complete_lengths(lengths,remaining-k,p,row,out);
        lengths.pop_back();
    }
}

void check_free_cuts() {
    std::uint64_t clustered=0, three=0, separated=0;
    for (unsigned mask=1;mask<=full;++mask) {
        unsigned shift=mask;
        bool common=false;
        for (int j=1;j<=10;++j) {
            shift=rotate(shift);
            if (j>=8 && (mask&shift)) common=true;
        }
        if (common) { ++separated; continue; }
        std::vector<int> cuts;
        for (int i=0;i<n;++i) if (mask&(1u<<i)) cuts.push_back(i);
        int longest=0;
        for (unsigned i=0;i<cuts.size();++i) {
            int next=i+1<cuts.size() ? cuts[i+1] : cuts[0]+n;
            longest=std::max(longest,next-cuts[i]);
        }
        if (longest>=14) ++clustered;
        else if (longest==7 && cuts.size()==3) ++three;
        else throw std::logic_error("Missing free-cut geometry");
    }
    std::cout<<"Free-cut sets "<<separated<<' '<<clustered<<' '<<three<<'\n';
}

int cut_inversions(const Board& p,int start) {
    unsigned used=0;
    int inv=0;
    for (int i=0;i<n;++i) {
        int x=(p[(i+start)%n]+n-start)%n;
        inv+=__builtin_popcount(used>>(x+1));
        used|=1u<<x;
    }
    return inv;
}

int full_cycle_cuts(const Board& p) {
    Board inverse;
    for (int i=0;i<n;++i) inverse[p[i]]=i;
    int inv=cut_inversions(p,0), sum=0;
    for (int a=0;a<n;++a) {
        sum+=(inv==n-1);
        int image=(p[a]+n-a)%n, preimage=(inverse[a]+n-a)%n;
        inv+=2*(n-image-preimage);
    }
    return sum;
}

bool represented(const Board& p) {
    unsigned left=full;
    int cycles=0,cut=0;
    bool intervals=true;
    std::array<bool,2> forward{},backward{};
    while (left) {
        int start=__builtin_ctz(left), i=start, asc=0,desc=0;
        unsigned mask=0;
        do {
            mask|=1u<<i;
            int j=p[i];
            asc+=i<j;
            desc+=i>j;
            i=j;
        } while (i!=start);
        left^=mask;
        if (!cycles && !left) return full_cycle_cuts(p)>0;
        unsigned first=mask&~rotate(mask);
        if (first&(first-1)) intervals=false;
        else cut=__builtin_ctz(first);
        if (cycles<2) {
            forward[cycles]=desc<=1;
            backward[cycles]=asc<=1;
        }
        ++cycles;
        if (cycles>=3 && !intervals) return false;
    }
    if (cycles==2 && ((forward[0]&&backward[1]) || (forward[1]&&backward[0])))
        return true;
    return intervals && cut_inversions(p,cut)==n-cycles;
}

int next_phase(Board p) {
    int bits=0;
    for (int t=1;t<=2;++t) {
        for (int& x:p) x=(x+1)%n;
        if (represented(p)) bits|=1<<(t-1);
    }
    return bits;
}

int rotation_orbit(unsigned mask) {
    unsigned next=rotate(mask);
    int period=1;
    while (next!=mask) {
        if (next<mask) return 0;
        ++period;
        next=rotate(next);
    }
    return period;
}

int phase_count() {
    using Counts=std::array<std::array<std::uint64_t,4>,2>;
    Counts all{};
    std::array<std::array<std::uint64_t,4>,n+1> one{};
    Board p{};
    auto one_cycle=[&](const Board& v) {
        int cuts=full_cycle_cuts(v);
        if (!cuts) throw std::logic_error("Missing single-cycle cut");
        ++one[cuts][next_phase(v)];
    };
    assign({n},0,0,p,one_cycle);
    for (int c=1;c<=n;++c) for (int k=0;k<4;++k) {
        if (n*one[c][k]%c) throw std::logic_error("Single-cycle multiplicity");
        all[(n-1)%2][k]+=n*one[c][k]/c;
    }
    for (unsigned mask=1;mask<=full;++mask) {
        int period=rotation_orbit(mask);
        if (!period) continue;
        std::vector<int> sites;
        for (int i=0;i<n;++i) if (mask&(1u<<i)) sites.push_back(i);
        int c=static_cast<int>(sites.size());
        if (c>=2) {
            std::vector<int> lengths;
            for (int i=0;i<c;++i) lengths.push_back((sites[(i+1)%c]+n-sites[i])%n);
            auto proper=[&](const Board& v){ all[(n-c)%2][next_phase(v)]+=period; };
            assign(lengths,0,0,p,proper);
        }
        if (c>n/2 || __builtin_popcount(mask&~rotate(mask))<=1) continue;
        std::vector<int> neg;
        for (int i=0;i<n;++i) if (!(mask&(1u<<i))) neg.push_back(i);
        std::reverse(neg.begin(),neg.end());
        order_cycle(p,sites);
        order_cycle(p,neg);
        all[n%2][next_phase(p)]+=period;
        Board inverse;
        for (int i=0;i<n;++i) inverse[p[i]]=i;
        all[n%2][next_phase(inverse)]+=period;
    }
    for (int sign=0;sign<=1;++sign) {
        std::cout<<"Phase incidence "<<sign;
        for (auto x:all[sign]) std::cout<<' '<<x;
        std::cout<<'\n';
    }
    return 0;
}
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    if (std::string(argv[1])=="--count") return phase_count();
    std::ofstream out(argv[1]);
    if (!out) return 1;
    for (int w=8;w<=10;++w) {
        unsigned mask=(1u<<w)-1;
        for (int i=0;i<n;++i) { interval[mask]=true; mask=rotate(mask); }
    }
    check_free_cuts();
    Board p{};
    for (int l=0;l<=7;++l) {
        std::vector<int> lengths{n-l};
        complete_lengths(lengths,l,p,l,out);
    }
    auto triple=[&](const Board& v){ output(v,8,out); };
    assign({7,7,7},0,0,p,triple);
    for (unsigned mask=1;mask<full;++mask) {
        if (__builtin_popcount(mask)>n/2) continue;
        bool representative=true;
        for (unsigned next=rotate(mask);next!=mask;next=rotate(next)) {
            if (next<mask) { representative=false; break; }
        }
        if (!representative) continue;
        std::vector<int> pos,neg;
        for (int i=0;i<n;++i) ((mask&(1u<<i))?pos:neg).push_back(i);
        std::reverse(neg.begin(),neg.end());
        order_cycle(p,pos);
        order_cycle(p,neg);
        output(p,9,out);
    }
    for (int i=0;i<10;++i) std::cout<<"Class "<<i<<' '<<count[i][0]<<' '<<count[i][1]<<'\n';
    out.close();
    return out ? 0 : 1;
}
