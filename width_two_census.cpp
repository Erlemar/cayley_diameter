// Finite certificates for two increasing subsequences and the six-zero lemma.
// Build as C++17 and pass the twelve-site offset-zero distance table.
#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

#ifdef NDEBUG
#error Compile the certificate checker with assertions enabled.
#endif

namespace {
constexpr int width = 12;
constexpr int limit = 100;
int popcount(int bits) { return __builtin_popcount(unsigned(bits)); }
int bound(int area) { return (area+4)/3; }

struct Placement {
    int mask;
    Order labels, positions;
    Placement(int bits, int n) : mask(bits), labels(n), positions(n) {
        int low = 0, high = n-popcount(bits);
        for (int i=0; i<n; ++i) {
            int label = (bits >> (n-1-i)) & 1 ? high++ : low++;
            labels[i]=label;
            positions[label]=i;
        }
    }
};

class LocalDistances {
    Census graph{width};
    std::vector<unsigned char> data;
public:
    explicit LocalDistances(const char* file) : data(graph.total) {
        std::ifstream input(file, std::ios::binary);
        if (!input.read(reinterpret_cast<char*>(data.data()), data.size()) || input.peek()!=EOF)
            throw std::runtime_error("Expected the 12! bytes of the offset-zero table");
    }

    int operator()(const Placement& a, const Placement& b, int pad) const {
        Order p(width);
        std::iota(p.begin(),p.end(),0);
        for (int j=0; j<int(a.labels.size()); ++j)
            p[pad+j]=pad+b.positions[a.labels[j]];
        return data[graph.encode(p)];
    }

    int padded(const Placement& a,const Placement& b) const {
        int cost=0;
        for (int j=0;j<=width-int(a.labels.size());++j)
            cost=std::max(cost,(*this)(a,b,j));
        return cost;
    }

    int gather(int mask,int n) const {
        const Placement a(mask,n);
        int largest=0;
        for (int pad=0;pad<=width-n;++pad) {
            int best=limit;
            // The first three sites of the target have zero bits.
            for (int t=0;t<(1<<(n-3));++t) if (popcount(t)==popcount(mask))
                best=std::min(best,(*this)(a,Placement(t,n),pad));
            largest=std::max(largest,best);
        }
        return largest;
    }
};

void check_six_zeros(const LocalDistances& distance) {
    int small[3][3];
    for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
        std::string w="0"+std::string(a,'1')+"0"+std::string(b,'1')+"0";
        int n=int(w.size());
        small[a][b]=distance.padded(Placement(std::stoi(w,nullptr,2),n),Placement((1<<(a+b))-1,n));
        assert(small[a][b]-a-b<=4);
    }
    int count=0;
    for (int a=0;a<=11;++a) for (int b=0;b<=5;++b)
    for (int c=0;c<=3;++c) for (int d=0;d<=3;++d) for (int e=0;e<=3;++e) {
        int ones=a+b+c+d+e;
        if (2*(a/3)+b/3+small[a%3][b%3]<=ones) continue;
        std::string w="0";
        for (int g : {a,b,c,d,e}) w+=std::string(g,'1')+"0";
        if (w.find("000")!=std::string::npos) continue;
        int best=limit, mask=0;
        for (int j=0;j<std::min(width,int(w.size()));++j) {
            mask=2*mask+(w[j]=='1');
            if (j+1-popcount(mask)>=3)
                best=std::min(best,distance.gather(mask,j+1));
        }
        assert(best<=ones);
        ++count;
    }
    assert(count==29);
    std::cout<<count<<" six-zero prefix certificates verified.\n";
}

using Signature=std::array<int,5>;
using Radii=std::array<std::array<int,width>,width>;

struct Ends {
    std::array<int,4096> gather{}, reversed{};
    explicit Ends(const LocalDistances& distance) {
        for (int mask=0;mask<4096;++mask) {
            gather[mask]=width-popcount(mask)>=3 ? distance.gather(mask,width) : limit;
            for (int bit=0;bit<width;++bit)
                reversed[mask]|=((mask>>bit)&1)<<(11-bit);
        }
    }

    Signature costs(int w,int u,int v) const {
        const int n=u+v;
        int prefix=0, inversions=0;
        Signature x={limit,limit,limit,limit,0};
        for (int j=0;j<n;++j) {
            if (j<=n-width) {
                const int m=(w>>(n-width-j))&4095, ones=popcount(m);
                x[0]=std::min(x[0],prefix+gather[m]);
                x[1]=std::min(x[1],v-prefix-ones+gather[reversed[m]]);
                x[2]=std::min(x[2],j-prefix+gather[m^4095]);
                x[3]=std::min(x[3],u-j+prefix-(width-ones)+gather[reversed[m]^4095]);
            }
            if (j<=n-3) {
                int triple=(w>>(n-3-j))&7;
                if (triple==0) {
                    x[0]=std::min(x[0],prefix);
                    x[1]=std::min(x[1],v-prefix);
                } else if (triple==7) {
                    x[2]=std::min(x[2],j-prefix);
                    x[3]=std::min(x[3],u-j+prefix);
                }
            }
            if ((w>>(n-1-j))&1) ++prefix;
            else inversions+=prefix;
        }
        x[4]=inversions%2;
        return x;
    }

    std::vector<Signature> maximal(int u,int v) const {
        std::set<Signature> unique;
        for (int w=0;w<(1<<(u+v));++w) if (popcount(w)==v)
            unique.insert(costs(w,u,v));
        std::vector<Signature> maxima;
        for (auto it=unique.rbegin();it!=unique.rend();++it) {
            const auto& x=*it;
            // Descending lexicographic order already ensures y[0] >= x[0].
            bool covered=std::any_of(maxima.begin(),maxima.end(),[&](const auto& y) {
                return y[4]==x[4] && y[1]>=x[1] && y[2]>=x[2] && y[3]>=x[3];
            });
            if (!covered) maxima.push_back(x);
        }
        return maxima;
    }
};

int small_radius(const LocalDistances& distance,int u,int v) {
    std::vector<Placement> states;
    for (int w=0;w<(1<<(u+v));++w) if (popcount(w)==v)
        states.emplace_back(w,u+v);
    int radius=0;
    for (std::size_t i=0;i<states.size();++i) for (std::size_t j=0;j<=i;++j)
        radius=std::max(radius,distance.padded(states[i],states[j]));
    return radius;
}

int pair_bound(const Signature& a,const Signature& b,const Radii& previous,int u,int v) {
    int best=3*limit;
    if (u>=6) best=previous[u-3][v]+std::min(a[0]+b[0],a[1]+b[1]);
    if (v>=6) best=std::min(best,previous[u][v-3]+std::min(a[2]+b[2],a[3]+b[3]));
    assert(best<limit);
    return best-(best+a[4]+b[4])%2;
}

std::map<Order,int> read_words(const char* file) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("Could not read the finite words");
    std::map<Order,int> known;
    std::string row;
    int verified=0;
    while (std::getline(input,row)) {
        std::istringstream fields(row);
        int n,cap;
        if (!(fields>>n>>cap)) throw std::runtime_error("Invalid word header");
        assert(n==13 || n==15 || n==16 || n==22);
        Order p(n),id(n);
        std::iota(id.begin(),id.end(),0);
        for (int& v:p) if (!(fields>>v)) throw std::runtime_error("Incomplete permutation");
        Order state=p;
        char bar;
        fields>>bar;
        assert(bar=='|');
        int cost=0;
        for (int m;fields>>m;) {
            int i=std::abs(m)-1;
            assert(i>=0 && i+4<=n);
            std::rotate(state.begin()+i,state.begin()+i+(m>0?1:3),state.begin()+i+4);
            ++cost;
        }
        assert(state==id && cost<=cap);
        ++verified;
        Order inverse(n);
        for (int j=0;j<n;++j) inverse[p[j]]=j;
        for (Order q:{p,inverse}) {
            for (int k=0;k<2;++k) {
                auto [it,inserted]=known.emplace(q,cost);
                if (!inserted) it->second=std::min(it->second,cost);
                std::reverse(q.begin(),q.end());
                for (int& v:q) v=n-1-v;
            }
        }
    }
    assert(verified==324);
    std::cout<<verified<<" nonwrapping words physically verified.\n";
    return known;
}

void verify_tail(int u,int v,int cap,const Ends& ends,const Radii& previous,
                 const std::map<Order,int>& known) {
    std::map<Signature,std::vector<Placement>> groups;
    int n=u+v;
    for (int w=0;w<(1<<n);++w) if (popcount(w)==v)
        groups[ends.costs(w,u,v)].emplace_back(w,n);
    int checked=0, corners=0;
    const int low_first=(1<<v)-1, high_first=low_first<<u;
    // Swap the unlike middle neighbors of a completely separated layout.
    const int low_corner=low_first^(3<<(v-1));
    const int high_corner=high_first^(3<<(u-1));
    for (auto a=groups.begin();a!=groups.end();++a)
        for (auto b=a;b!=groups.end();++b) {
            if (pair_bound(a->first,b->first,previous,u,v)<=cap) continue;
            for (const auto& x:a->second) for (const auto& y:b->second) {
                Order p(n);
                for (int j=0;j<n;++j) p[j]=y.positions[x.labels[j]];
                auto witness=known.find(p);
                if (witness!=known.end() && witness->second<=cap) {
                    ++checked;
                } else if (u==11 && v==11 &&
                        ((x.mask==low_first && y.mask==high_corner) ||
                         (y.mask==low_first && x.mask==high_corner) ||
                         (x.mask==high_first && y.mask==low_corner) ||
                         (y.mask==high_first && x.mask==low_corner))) {
                    ++corners;
                } else {
                    throw std::runtime_error("Uncertified terminal pair");
                }
            }
        }
    if (u==11 && v==11) {
        assert(checked==156 && corners==2);
        std::cout<<corners<<" opposite-corner pairs use the sharp shuffle theorem.\n";
    }
    std::cout<<"Checked "<<checked<<" tail pairs at "<<u<<','<<v<<".\n";
}
}

int main(int argc,char** argv) {
    if (argc!=3) { std::cerr<<"Usage: width_two_census FILE_FOR_OFFSET_ZERO WORDS\n"; return 2; }
    LocalDistances distance(argv[1]);
    check_six_zeros(distance);
    Ends ends(distance);
    auto known=read_words(argv[2]);
    Radii radii{};
    int count=0;
    for (int n=6;n<=22;++n) for (int u=3;u<=n/2;++u) {
        int v=n-u;
        if (v>11) continue;
        int radius;
        if (n<=width) radius=small_radius(distance,u,v);
        else {
            auto signatures=ends.maximal(u,v);
            count+=int(signatures.size());
            radius=0;
            for (const auto& a:signatures) for (const auto& b:signatures)
                radius=std::max(radius,pair_bound(a,b,radii,u,v));
            if ((u==5 && v==8) || (u==6 && v==9) || (u==7 && v==9)) {
                radius=bound(u*v)+(u==5 && v==8);
                verify_tail(u,v,radius,ends,radii,known);
            }
            if (u==11 && v==11) {
                assert(radius==42);
                verify_tail(u,v,41,ends,radii,known);
            }
        }
        assert(radius<=bound(u*v)+3);
        radii[u][v]=radii[v][u]=radius;
        std::cout<<u<<' '<<v<<' '<<radius<<'\n';
    }
    std::cout<<count<<" maximal endpoint signatures checked.\n";
    assert(count==1376);
    return 0;
}
