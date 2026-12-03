// Verify the three-rank circulation theorem. Compile as C++17.
// Arguments: the local price file from verify_four_grid build, then the 26-site words.
#include "four_grid_local.hpp"
#include <bitset>
#include <map>
#include <set>
#include <unordered_set>

using namespace four_grid;
using Bits = std::uint64_t;
constexpr unsigned window_mask = (1u<<12)-1;

int count(Bits word) { return __builtin_popcountll(word); }
bool triple(Bits x) { return (x & (x>>1) & (x>>2)) != 0; }
Bits low_bits(int length) { return (Bits(1)<<length)-1; }
Bits rotate_word(Bits x,int by,int n) {
    return by==0 ? x : (x>>by) | ((x&low_bits(by))<<(n-by));
}

// On a line return which triples occur and whether opposite triples can be
// removed successively, allowing any number of intervening equal triples.
std::array<bool,3> local_properties(unsigned x) {
    bool one=triple(x), zero=triple(window_mask^x);
    bool good=one && zero;
    for (int first : {0,1}) if (!good && (first?one:zero)) {
        int prev=-1, run=0;
        for (int i=0; i<12; ++i) if (int(x>>i&1)!=first) {
            run=prev>=0 && (i-prev-1)%3==0 ? run+1 : 1;
            good |= run>=3;
            prev=i;
        }
    }
    return {one,zero,good};
}
struct Preparations {
    std::array<std::array<int,3>,4096> cost{};
    Preparations() {
        // The only local radii used are zero through four. Search actual
        // nonwrapping turns on twelve distinct labels from the identity.
        std::unordered_map<Code,int> distance;
        std::vector<Order> frontier{identity(12)};
        distance[hex_order(frontier.front())]=0;
        for (int length=1; length<=4; ++length) {
            std::vector<Order> next;
            for (const auto& p : frontier) for (int j=0; j<=8; ++j) for (int by : {1,3}) {
                auto y=p;
                std::rotate(y.begin()+j,y.begin()+j+by,y.begin()+j+4);
                if (distance.emplace(hex_order(y),length).second) next.push_back(std::move(y));
            }
            frontier.swap(next);
        }
        std::array<std::array<Order,2>,4096> sites;
        for (int x=0; x<4096; ++x) for (int i=0; i<12; ++i) sites[x][x>>i&1].push_back(i);
        for (int x=0; x<4096; ++x) {
            auto& c=cost[x];
            c.fill(5);
            for (int y=0; y<4096; ++y) if (sites[x][0].size()==sites[y][0].size()) {
                auto property=local_properties(y);
                if (!property[0] && !property[1]) continue;
                Order action(12);
                for (int b : {0,1}) for (size_t i=0; i<sites[x][b].size(); ++i)
                    action[sites[y][b][i]]=sites[x][b][i];
                auto it=distance.find(hex_order(action));
                if (it==distance.end()) continue;
                for (int j=0; j<3; ++j) if (property[j]) c[j]=std::min(c[j],it->second);
            }
        }
        for (int x=0; x<4096; ++x) {
            int reflected=0;
            for (int i=0; i<12; ++i) reflected=2*reflected+((x>>i)&1);
            if (cost[x]!=cost[reflected])
                throw std::runtime_error("Local reflection changed a preparation cost");
        }
    }
    void density(int budget,int denominator) const {
        // A positive-weight directed cycle would have too many ones.
        Order best(2048,0);
        for (int step=0; step<=2048; ++step) {
            auto next=best;
            for (int x=0; x<4096; ++x) if (!triple(x) && cost[x][2]>budget)
                next[x&2047]=std::max(next[x&2047],best[x>>1]+denominator*(x&1)-1);
            if (next==best) { std::cout<<"Preparation "<<budget<<" density at most 1/"<<denominator<<'\n'; return; }
            best.swap(next);
        }
        throw std::runtime_error("Positive density cycle");
    }
};

Order canonical(const Order& x) {
    int n=int(x.size());
    Order best=x;
    for (int j=1; j<n; ++j) {
        Order current(n);
        for (int i=0; i<n; ++i) current[i]=(x[(i+j)%n]+n-j)%n;
        best=std::min(best,current);
    }
    return best;
}
std::set<Order> read_words(const char* path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open the 26-site words");
    std::set<Order> known;
    int n,length;
    while (file>>n>>length) {
        if (n!=26 || length>56 || length<0) throw std::runtime_error("Invalid word header");
        Order source(n);
        for (int& x : source) file>>x;
        auto state=source;
        for (int j=0; j<length; ++j) {
            int move;
            if (!(file>>move) || !move || std::abs(move)>n) throw std::runtime_error("Invalid turn");
            int s=std::abs(move)-1, by=move>0?1:3;
            std::array<int,4> old;
            for (int h=0; h<4; ++h) old[h]=state[(s+h)%n];
            for (int h=0; h<4; ++h) state[(s+h)%n]=old[(h+by)%4];
        }
        if (state!=identity(n)) throw std::runtime_error("Wrong circulation endpoint");
        for (const auto& p : {source,inverse(source)}) {
            known.insert(canonical(p));
            Order mirrored(n);
            for (int i=0; i<n; ++i) mirrored[i]=n-1-p[n-1-i];
            known.insert(canonical(mirrored));
        }
    }
    return known;
}

struct Finite {
    const SmallCharts& small;
    const Preparations& prep;
    const std::set<Order>& words;
    int n,k,budget,p,q;
    Bits all;
    struct Bound { int width,low,high; Bits mask; };
    std::vector<Bound> bounds;
    long long surviving=0, individual=0;
    Finite(int width,int shift,int limit,const SmallCharts& s,const Preparations& pr,
           const std::set<Order>& known) : small(s),prep(pr),words(known),n(width),k(shift),
           budget(limit),p(0),q(0),all(low_bits(width)) {}
    bool close_chart(const Order& x,int e) const {
        // Cyclic intervals invariant under R_{-e} x. Join all available
        // two-part words by (192), at every cut and split of the offset.
        using Row=std::vector<int>;
        std::vector<std::vector<Row>> table(n+1,std::vector<Row>(n));
        for (int h=1; h<=n; ++h) for (int a=0; a<n; ++a) {
            Order local;
            for (int i=0; i<h; ++i) {
                int v=(x[(a+i)%n]-a-e+2*n)%n;
                if (v>=h) break;
                local.push_back(v);
            }
            if (int(local.size())!=h) continue;
            auto& row=table[h][a];
            row.assign(h+1,infinity);
            if (h<=12) {
                auto it=small.by_size[h].find(hex_order(local));
                if (it!=small.by_size[h].end())
                    for (int j=0; j<=h; ++j) row[j]=it->second[j];
            }
            for (int u=1; u<h; ++u) {
                int v=h-u;
                auto& left=table[u][a];
                auto& right=table[v][(a+u)%n];
                if (left.empty() || right.empty()) continue;
                for (int j=0; j<=u; ++j) for (int b=0; b<=v; ++b)
                    row[j+b]=std::min(row[j+b],left[j]+right[b]+toll(u-j,b)+toll(v-b,j));
            }
            if (h%12==0) {
                bool fixed=true;
                for (int i=0; i<h; ++i) fixed &= local[i]/12==i/12;
                if (fixed) row[h/2]=std::min(row[h/2],3*parity(local));
            }
        }
        int cap=(n*n/4+4)/3;
        for (auto& row : table[n]) if (!row.empty() && row[e]+e*(n-e)<=3*cap) return true;
        return false;
    }
    bool global_erasures(Bits x) const {
        for (int first : {0,1}) {
            Bits a=first?x:(all^x);
            if (!(a&rotate_word(a,1,n)&rotate_word(a,2,n))) continue;
            Bits b=all^a;
            if (count(b)<3) continue;
            int prev=-1,run=0;
            for (int j=0; j<2*n; ++j) if (b>>(j%n)&1) {
                run=prev>=0 && (j-prev-1)%3==0 ? run+1 : 1;
                if (run>=3) return true;
                prev=j;
            }
        }
        return false;
    }
    void finish(Bits x,int head,int start) {
        if (count(x)!=p) return;
        for (int j=0; j<11; ++j) {
            head=(2*head+int(x>>j&1))&window_mask;
            if (head<start || prep.cost[head][2]<=budget || (head&7)==7) return;
        }
        for (int j=0; j<n; ++j) {
            Bits t=rotate_word(x,j,n);
            if (count(t&low_bits(q))<k) return;
            if ((t&window_mask)==(x&window_mask) && t<x) return;
        }
        if (global_erasures(x)) return;
        for (int j=0; j<n; ++j) {
            Bits t=rotate_word(x,j,n), rest=t>>12;
            if ((prep.cost[t&window_mask][0]<=budget && triple(rest^(all>>12))) ||
                (prep.cost[t&window_mask][1]<=budget && triple(rest))) return;
        }
        ++surviving;
        Order sites[2],image(n);
        for (int i=0; i<n; ++i) sites[x>>i&1].push_back(i);
        for (int b : {0,1}) {
            int m=int(sites[b].size());
            for (int j=0; j<m; ++j)
                image[sites[b][j]]=sites[b][(j+(b?k:-k)+m)%m];
        }
        for (int e : {q,p,n/2,n-n/2,q-1,q+1,p-1,p+1}) if (close_chart(image,e)) return;
        ++individual;
        if (!words.count(canonical(image))) throw std::runtime_error("Uncovered finite circulation");
    }
    void append(int length,Bits x,int head,int start) {
        if (length==n) { finish(x,head,start); return; }
        for (int bit : {0,1}) {
            int next=(2*head+bit)&window_mask;
            if (next<start || prep.cost[next][2]<=budget || (next&7)==7) continue;
            Bits word=x | (Bits(bit)<<length);
            bool feasible=true;
            for (auto bound : bounds) if (bound.width<=length+1) {
                int v=count((word>>(length+1-bound.width))&bound.mask);
                if (v<bound.low || v>bound.high) { feasible=false; break; }
            }
            if (feasible) append(length+1,word,next,start);
        }
    }
    void enumerate() {
        for (p=1; p<n; ++p) {
            q=n-p;
            if (n*k>=p*q) continue;
            Order lower(n+1),upper(n+1);
            for (int j=0; j<=n; ++j) lower[j]=std::max(0,j-q);
            for (int h=1; h<=2*n; ++h) {
                int r=h*q%n, count=h*k-(h*q/n)*p;
                for (int j=0; j<=n; ++j) lower[j]=std::max(lower[j],count-std::max(0,r-j));
            }
            bounds.clear();
            for (int j=1; j<=n; ++j) {
                upper[j]=p-lower[n-j];
                if (lower[j]>std::max(0,j-q) || upper[j]<std::min(j,p))
                    bounds.push_back({j,lower[j],upper[j],low_bits(j)});
            }
            for (int start=0; start<4096; ++start) {
                if (prep.cost[start][2]<=budget || triple(start)) continue;
                Bits initial=0;
                for (int i=0; i<12; ++i) initial |= Bits(start>>i&1)<<(11-i);
                bool good=true;
                for (auto bound : bounds) for (int j=0; j+bound.width<=12; ++j) {
                    int v=count((initial>>j)&bound.mask);
                    if (v<bound.low || v>bound.high) good=false;
                }
                if (good) append(12,initial,start,start);
            }
        }
        std::cout<<"n "<<n<<" k "<<k<<" retained "<<surviving
                 <<" literal endpoints "<<individual<<std::endl;
    }
};

int main(int argc,char** argv) try {
    if (argc!=3) throw std::runtime_error("Use LOCAL_PRICES CIRCULATION_WORDS");
    SmallCharts small;
    small.read(argv[1]);
    auto words=read_words(argv[2]);
    Preparations prep;
    prep.density(3,4);
    prep.density(4,6);
    for (auto pars : {Order{25,6,1},Order{26,6,2},Order{37,9,2},Order{49,12,2}})
        Finite(pars[0],pars[1],pars[2],small,prep,words).enumerate();
} catch (const std::exception& e) { std::cerr<<e.what()<<std::endl; return 1; }
