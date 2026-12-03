// Enumerate all legal six-letter tight-ring necklaces with 21 physical sites.
// A common middle interval gives the signed bound at every destination by (542).
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int N = 21;
using Board = std::array<int,N>;
using Signature = unsigned __int128;

int mod(int x, int n = N) { return (x%n+n)%n; }
bool follows(int u, int v) { return u%3 <= 1+v/3 && v/3 <= u%3+u/3; }

bool interval(const Board& p) {
    for (int i=0;i<N;++i) {
        unsigned sites=0;
        for (int k=0;k<13;++k) {
            sites |= 1u<<p[(i+k)%N];
            if (k>=7) {
                unsigned consecutive=(sites<<1)|(sites>>(N-1));
                if (__builtin_popcount(sites & ~consecutive)==1) return true;
            }
        }
    }
    return false;
}

Signature orbit(const Board& p,bool destinations,int sign) {
    // Simultaneous translations rotate the displacement vector. Independent
    // source and target translations rotate the vector of consecutive differences.
    Signature x=0;
    for (int i=0;i<N;++i)
        x=(x<<5)|mod(destinations?p[(i+1)%N]-p[i]:p[i]-i);
    constexpr Signature mask=(Signature(1)<<(5*N))-1;
    Signature best=x, row=x;
    int stabilizer=0;
    for (int j=0;j<N;++j) {
        best=std::min(best,row);
        stabilizer+=row==x;
        row=((row<<5)&mask)|(row>>(5*(N-1)));
    }
    return (best<<6)|((N/stabilizer)<<1)|sign;
}

void distinct(std::vector<Signature>& keys,int phase_factor) {
    std::sort(keys.begin(),keys.end());
    auto end=std::unique(keys.begin(),keys.end());
    std::uint64_t signs[2]{};
    for (auto k=keys.begin();k!=end;++k) signs[*k&1]+=phase_factor*unsigned((*k>>1)&31);
    std::cout<<"Distinct "<<phase_factor<<" orbits "<<(end-keys.begin())
             <<" even "<<signs[0]<<" odd "<<signs[1]<<'\n';
}

struct Enumeration {
    std::array<int,N+1> digits{};
    std::array<std::uint64_t,N+1> necklaces{}, rooted{}, common{}, residual{};
    std::vector<Signature> prescribed, destinations;
    std::ostream& out;
    explicit Enumeration(std::ostream& file) : out(file) {}

    void check(int a, int period) {
        Board p{}, left{}, slots{};
        int b=N-a, delta=0, left_count=0, slot_count=0;
        unsigned right=0, images=0;
        int site=0;
        for (int i=1;i<=a;++i) {
            int h=1+digits[i]/3;
            int x=mod(site+b-h);
            if (images&(1u<<x)) throw std::logic_error("Repeated right target");
            p[site]=x;
            right |= 1u<<site;
            images |= 1u<<x;
            delta+=b-h;
            site+=1+digits[i]%3;
        }
        if (site!=N) throw std::logic_error("Wrong circumference");
        for (int i=0;i<N;++i) {
            if (!(right&(1u<<i))) { left[left_count++]=i; delta-=i; }
            if (!(images&(1u<<i))) { slots[slot_count++]=i; delta+=i; }
        }
        if (delta%N || left_count!=b || slot_count!=b) throw std::logic_error("Invalid winding");
        for (int j=0;j<b;++j) p[left[j]]=slots[mod(j-delta/N,b)];
        unsigned seen=0;
        int sign=0;
        for (int x:p) {
            sign^=__builtin_popcount(seen>>(x+1))&1;
            seen|=1u<<x;
        }
        prescribed.push_back(orbit(p,false,sign));
        destinations.push_back(orbit(p,true,sign));
        ++necklaces[a];
        rooted[a]+=period;
        if (interval(p)) { ++common[a]; return; }
        ++residual[a];
        for (int i=1;i<=a;++i) out<<digits[i];
        for (int x:p) out<<' '<<x;
        out<<'\n';
    }

    // Lexicographic necklace generation. The first choice copies the current
    // repeat, and a larger digit starts a longer candidate period.
    void generate(int a, int i, int period, int gap) {
        if (i>a) {
            if (a%period==0 && gap==N-a && follows(digits[a],digits[1])) check(a,period);
            return;
        }
        int base=digits[i-period];
        for (int d=base;d<6;++d) {
            int next=gap+d%3;
            if (next>N-a || next+2*(a-i)<N-a || (i>1 && !follows(digits[i-1],d))) continue;
            digits[i]=d;
            generate(a,i+1,d==base ? period : i,next);
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    std::ofstream out(argv[1]);
    if (!out) return 2;
    Enumeration e(out);
    for (int a=7;a<N;++a) {
        e.generate(a,1,1,0);
        std::cout<<a<<' '<<N-a<<' '<<e.rooted[a]<<' '<<e.necklaces[a]<<' '
                 <<e.common[a]<<' '<<e.residual[a]<<std::endl;
    }
    distinct(e.prescribed,1);
    distinct(e.destinations,N);
    out.close();
    return out ? 0 : 1;
}
