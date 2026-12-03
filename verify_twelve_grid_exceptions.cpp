// The finite 36-, 60- and 84-site cases for the translated twelve-site intervals.
// Compile as C++17. An argument naming the 12-site tables enables the 36-site scan.
#include "two_cut_census.hpp"
#include <array>
#include <cstdio>
#include <fcntl.h>
#include <map>
#include <queue>
#include <set>
#include <sys/mman.h>
#include <unistd.h>

using Profile = std::array<int,4>;
using Prices = std::vector<std::vector<Profile>>;
const std::vector<Profile> generic{{19,14,13,14},{22,15,12,15},{23,16,11,16}};

int adjacent_length(const Order& p) {
    int n = int(p.size()), sum = 0;
    Order d(n), indices(n);
    for (int i=0;i<n;++i) {
        d[i]=(p[i]-i+n)%n;
        sum+=d[i];
        indices[i]=i;
    }
    std::sort(indices.begin(),indices.end(),[&](int i,int j){return d[i]>d[j];});
    for (int j=0;j<sum/n;++j) d[indices[j]]-=n;
    int length=0;
    for (int j=0;j<n;++j) for (int i=0;i<j;++i) {
        int gap=j+d[j]-i-d[i];
        length+=std::abs(gap>=0 ? gap/n : -((n-1-gap)/n));
    }
    return length;
}

int middle_price(const Order& pi,int b,int offsets) {
    int n=4*int(pi.size()), u=b%3, shift=b/3;
    Order y(n), z(n);
    for (int i=0;i<int(pi.size());++i,offsets>>=2) for (int j=0;j<4;++j) {
        int v=4*pi[i]+((j+4-(offsets&3))%4);
        y[4*i+j]=(v+shift)%n;
        z[4*i+j]=(y[4*i+j]+1)%n;
    }
    int cost=(3-u)*adjacent_length(y);
    if (!u) return cost;
    cost+=u*adjacent_length(z)+2;
    bool rotation=true;
    for (int i=1;i<n;++i) rotation &= y[i]==(y[0]+i)%n;
    if (rotation && (3*y[0]+u==1 || 3*y[0]+u==3*n-1)) cost+=2;
    return cost;
}

int worst_choice(const Order& pi,int b,const Prices& prices) {
    Order costs(1<<(2*pi.size()));
    for (int code=0;code<int(costs.size());++code) costs[code]=middle_price(pi,b,code);
    int block=1;
    for (const auto& choices:prices) {
        int groups=int(costs.size())/(4*block), types=int(choices.size());
        Order next(groups*types*block,10000);
        for (int g=0;g<groups;++g) for (int t=0;t<types;++t) for (int j=0;j<block;++j) {
            for (int s=0;s<4;++s) {
                int& best=next[(g*types+t)*block+j];
                best=std::min(best,costs[(4*g+s)*block+j]+choices[t][s]);
            }
        }
        costs.swap(next);
        block*=types;
    }
    return *std::max_element(costs.begin(),costs.end());
}

Order cyclic_key(const Order& p) {
    int r=int(p.size());
    Order reflected_inverse(r), work(r), best=p;
    for (int i=0;i<r;++i) reflected_inverse[r-1-p[i]]=r-1-i;
    for (const Order& order:{p,reflected_inverse}) for (int s=0;s<r;++s) {
        for (int i=0;i<r;++i) work[i]=(order[(i+s)%r]+r-s)%r;
        best=std::min(best,work);
    }
    return best;
}

void quarter_cases(int m,int h,int f,int expected_charts,int expected_worst) {
    int r=m+f,b=6*r-5,charts=0,worst=0;
    Order p(r);
    std::iota(p.begin(),p.end(),0);
    std::set<Order> seen;
    do {
        Order inv(r);
        int fixed=0,pos=0,levels=0,crossings=0;
        for (int i=0;i<r;++i) {inv[p[i]]=i;fixed+=p[i]==i;pos+=p[i]>i;}
        if (fixed!=f || b<12*pos || b>12*(pos+f)) continue;
        for (int i=0;i<r;++i) {
            levels+=(p[i]>i)!=(inv[i]>i);
            for (const Order* q:{&p,&inv})
                for (int j=i+1;j<(*q)[i];++j) crossings+=(*q)[j]>(*q)[i];
        }
        if (levels!=h || crossings) continue;
        ++charts;
        if (seen.insert(cyclic_key(p)).second)
            worst=std::max(worst,worst_choice(p,b,Prices(r,generic)));
    } while (std::next_permutation(p.begin(),p.end()));
    if (charts!=expected_charts || worst!=expected_worst) throw std::runtime_error("Quarter-case mismatch");
    std::printf("Verified %d charts at %d sites, largest bound %d\n",charts,12*r,worst);
}

void sixty_sites() {
    const Profile fixed{23,14,11,16}, even{22,15,12,15}, odd{23,16,11,16};
    for (Order pi:{Order{0,2,1,4,3},Order{0,4,3,2,1}}) {
        int worst=0;
        for (unsigned mask=0;mask<16;++mask) if (__builtin_popcount(mask)==2) {
            Prices rows{{fixed}};
            for (int j=0;j<4;++j) rows.push_back({(mask>>j)&1 ? odd : even});
            worst=std::max(worst,worst_choice(pi,25,rows));
        }
        if (worst!=298) throw std::runtime_error("Exceptional sixty-site chart");
    }
    std::puts("Verified both four-mover orders with the restricted prices, maximum 298");
}

using Key = std::array<int,7>;
using MaskPair = std::array<int,2>;
struct Arc { int budget; std::array<MaskPair,3> parts{}; };

int linear(int w) {return (w*(w-1)/2+4)/3;}
int rotate_mask(int x,int i,int dir) {
    int old=(x>>i)&15;
    int next=dir ? (2*old%16)+(old>>3) : (old>>1)+8*(old&1);
    return (x&~(15<<i))|(next<<i);
}

struct Binary {
    std::array<unsigned char,4096> distances;
    Order neighbors;
    explicit Binary(int base) {
        distances.fill(255);
        std::queue<int> q;
        distances[base]=0;q.push(base);
        while (!q.empty()) {
            int x=q.front();q.pop();
            for (int i=0;i<=8;++i) for (int d:{0,1}) {
                int y=rotate_mask(x,i,d);
                if (distances[y]!=255) continue;
                distances[y]=1+distances[x];q.push(y);
                if (x==base) neighbors.push_back(y);
            }
        }
    }
};
int mask_image(const Order& p,unsigned mask) {
    int image=0;
    while (mask) {image|=1<<p[__builtin_ctz(mask)];mask&=mask-1;}
    return image;
}

const unsigned char* map_table(const std::string& dir,int offset,State size) {
    auto file=dir+"/w4_packet_radius_"+std::to_string(offset)+".bin";
    int fd=open(file.c_str(),O_RDONLY);
    if (fd<0 || lseek(fd,0,SEEK_END)!=size) throw std::runtime_error("Missing table "+file);
    void* p=mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);
    close(fd);
    if (p==MAP_FAILED) throw std::runtime_error("Cannot map "+file);
    return static_cast<const unsigned char*>(p);
}

void arcs_36(const std::string& dir,int v) {
    Order pi{0,2,1};int b=18-v;
    std::vector<Arc> arcs;
    std::map<int,Binary> binary;
    for (int w=6;w<=18;++w) for (int s=0;s<36;++s) {
        Arc arc{109-linear(w)-linear(36-w)};
        if (arc.budget<0) continue;
        bool possible=true;
        for (int i=0;i<3;++i) {
            auto& [a,c]=arc.parts[i];
            for (int j=0;j<12;++j) {
                if ((12*i+j+36-s)%36<w) a|=1<<j;
                if ((12*pi[i]+j+b+36-s)%36<w) c|=1<<j;
            }
            possible &= __builtin_popcount(unsigned(a))==__builtin_popcount(unsigned(c));
        }
        if (!possible) continue;
        arcs.push_back(arc);
        for (auto masks:arc.parts) for (int a:masks) binary.try_emplace(a,a);
    }
    if (arcs.size()>6) throw std::logic_error("Arc signature too long");
    Census census(12);
    auto ordinary=map_table(dir,0,census.total), cut=map_table(dir,6-v,census.total);
    int maximum=v==3 ? 16 : (v==4 ? 18 : 20);
    int moving_min=62-maximum-23;
    std::array<std::set<Key>,3> signatures;
    for (State state=0;state<census.total;++state) {
        if (cut[state]<16 && ordinary[state]<moving_min) continue;
        auto inverse=census.decode(state);
        Order u(12);
        for (int j=0;j<12;++j) u[inverse[j]]=j;
        for (int site=0;site<3;++site) {
            Key key{};
            key[0]=site ? ordinary[state] : cut[state];
            if (key[0]<(site ? moving_min : 16)) continue;
            for (size_t j=0;j<arcs.size();++j) {
                auto [a,c]=arcs[j].parts[site];
                if (a==0 || a==4095) continue;
                const auto& source=binary.at(a); const auto& target=binary.at(c);
                int best=std::min(source.distances[mask_image(inverse,c)],target.distances[mask_image(u,a)]);
                if (best>=2) {
                    for (int next:target.neighbors) best=std::min(best,1+source.distances[mask_image(inverse,next)]);
                    for (int next:source.neighbors) best=std::min(best,1+target.distances[mask_image(u,next)]);
                }
                key[j+1]=best;
            }
            signatures[site].insert(key);
        }
    }
    for (auto& a:signatures[0]) for (auto& c:signatures[1]) for (auto& d:signatures[2]) {
        if (a[0]+c[0]+d[0]<=61) continue;
        bool ok=false;
        for (size_t j=0;j<arcs.size();++j) ok|=a[j+1]+c[j+1]+d[j+1]<=arcs[j].budget;
        if (!ok) throw std::logic_error("Uncovered arc profiles");
    }
    std::printf("Verified all arc profiles at 36 sites and deviation %d (%zu, %zu, %zu)\n",
                v,signatures[0].size(),signatures[1].size(),signatures[2].size());
}

int main(int argc,char** argv) {
    quarter_cases(3,1,2,20,300);
    quarter_cases(4,2,3,140,586);
    sixty_sites();
    if (argc==2) for (int v:{3,4,5}) arcs_36(argv[1],v);
}
