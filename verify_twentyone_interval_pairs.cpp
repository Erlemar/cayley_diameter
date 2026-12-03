// Certify the parity-sharp 21-site bound when nine consecutive ranks occupy nine consecutive sites.
// Run after verify_shortened_grid_profiles. Arguments and table-generation commands are in twentyone_certificate.txt.
#define WRAPPED4_ARC_LIBRARY
#include "verify_twentyone_arcs.cpp"
#include <fcntl.h>
#include <set>
#include <sstream>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {
using Byte = unsigned char;
using Board = std::array<Byte,n>;
using Cost = std::array<Byte,13>;
constexpr int a=9, b=12;
using Witnesses = std::map<std::array<State,3>,Row>;

void require(bool test, const std::string& message) {
    if (!test) throw std::runtime_error(message);
}

// Encode the two relative orders with the same split-mask indexing as the BFS.
// Each half contains at most six entries, so three bits per relative rank suffice.
std::vector<int> half_ranks(const SmallOrders& half) {
    std::vector<int> ranks(1u << (3*half.orders.front().size()));
    for (int r=0; r<half.size; ++r) {
        int key=0;
        for (int v : half.orders[r]) key=8*key+v;
        ranks[key]=r;
    }
    return ranks;
}

struct Child {
    Census graph;
    std::vector<int> low, high;
    std::array<const Byte*,7> radius{};
    std::vector<Bits> stored;
    std::vector<Cost> small_profiles;

    Child(int width, const std::string& directory)
        : graph(width), low(half_ranks(graph.low)), high(half_ranks(graph.high)) {
        for (int d=0; d<=width/2; ++d) {
            if (width<12) {
                stored.push_back(graph.explore(d));
                radius[d]=stored.back().data();
                continue;
            }
            auto file=directory+"/w4_packet_radius_"+std::to_string(d)+".bin";
            const int fd=open(file.c_str(),O_RDONLY);
            struct stat st{};
            require(fd>=0 && fstat(fd,&st)==0 && st.st_size==graph.total,"Missing or incomplete "+file);
            void* mapping=mmap(nullptr,graph.total,PROT_READ,MAP_PRIVATE,fd,0);
            close(fd);
            require(mapping!=MAP_FAILED,"Mapping failed for "+file);
            radius[d]=static_cast<const Byte*>(mapping);
        }
        if (width==a) {
            small_profiles.resize(graph.total);
            for (State s=0; s<graph.total; ++s) small_profiles[s]=raw(s);
        }
    }
    ~Child() {
        if (graph.n==b) for (auto data : radius)
            if (data) munmap(const_cast<Byte*>(data),graph.total);
    }
    Child(const Child&)=delete;
    Child& operator=(const Child&)=delete;

    State encode(const Byte* p) const {
        int lo=0, hi=0, mask=0;
        for (int k=0; k<graph.n; ++k) {
            if (p[k]<graph.split) { lo=8*lo+p[k]; mask|=1<<k; }
            else hi=8*hi+p[k]-graph.split;
        }
        return State(graph.mask_index[mask])*graph.chunk + low[lo]*graph.high.size + high[hi];
    }
    Cost raw(State s) const {
        State inv=graph.inverse(s);
        Cost row{};
        for (int j=0; j<=graph.n; ++j)
            row[j]=(j<=graph.n/2 ? radius[j][inv] : radius[graph.n-j][s]);
        return row;
    }
    Cost profile(const Byte* p) const {
        State s=encode(p);
        return small_profiles.empty() ? raw(s) : small_profiles[s];
    }
};

Board inverse_board(const Board& x) {
    Board inv{};
    for (int i=0; i<n; ++i) inv[x[i]]=i;
    return inv;
}

Board move(const Board& x, int start, int shift) {
    Board y=x;
    for (int k=0; k<4; ++k) y[(start+k)%n]=x[(start+(k+shift)%4)%n];
    return y;
}

template<class Representative>
std::set<Board> verified_physical_words(const char* file,int budget,Representative representative) {
    std::ifstream in(file);
    require(bool(in),"Missing physical sorting words");
    std::set<Board> boards;
    for (std::string line; std::getline(in,line); ) {
        if (line.empty()) continue;
        std::istringstream row(line);
        Board x{};
        int used = 0;
        for (auto& entry : x) {
            int v;
            require(bool(row>>v) && 0<=v && v<n && !(used&(1<<v)),"Invalid labeled board");
            entry = v;
            used |= 1<<v;
        }
        int length;
        require(bool(row>>length) && length>=0 && length<=budget && length%2==budget%2,"Invalid word length");
        Board end = x;
        for (int j = 0; j < length; ++j) {
            int gen;
            require(bool(row>>gen) && gen && -n<=gen && gen<=n,"Invalid physical turn");
            end = move(end,std::abs(gen)-1,gen>0 ? 1 : 3);
        }
        std::string extra;
        require(!(row>>extra) && std::is_sorted(end.begin(),end.end()),"Unsorted endpoint or trailing input");
        require(representative(x)==x && boards.insert(x).second,"Invalid word representative");
    }
    return boards;
}

template<class Prices>
bool certified_interval_mask(const Prices& prices, const Board& x, int cap, int origins=n, bool test_ten=true) {
    int mask = 0;
    for (int i = 0; i < 9; ++i) mask |= 1 << x[i];
    for (int t = 0; t < origins; ++t) {
        int ten = mask | (1 << x[(t+9)%n]);
        if (prices[0][cap&1][rotate_right(mask,t)] <= cap ||
            (test_ten && prices[1][cap&1][rotate_right(ten,t)] <= cap)) return true;
        mask = ten ^ (1 << x[t]);
    }
    return false;
}

// destination[m][k] is the final slot of the token now in slot k when the
// parent path gathers mask m to [0,9). Carrying all tokens preserves internal orders exactly.
struct Gather {
    Bits distance;
    std::vector<Board> destination;
    Row masks;
    explicit Gather(int width=a) : distance(count,255), destination(count), masks{(1<<width)-1} {
        int root=masks.front();
        distance[root]=0;
        std::iota(destination[root].begin(),destination[root].end(),0);
        for (std::size_t head=0; head<masks.size(); ++head) {
            int m=masks[head];
            for (int at=0; at<n; ++at) {
                int r=rotate_right(m,at), four=r&15;
                for (int shift : {1,3}) {
                    int turned=shift==1 ? (four>>1)|((four&1)<<3) : ((four<<1)&15)|(four>>3);
                    int next=rotate_right(r^four^turned,(n-at)%n);
                    if (distance[next]!=255) continue;
                    distance[next]=distance[m]+1;
                    destination[next]=move(destination[m],at,shift);
                    masks.push_back(next);
                }
            }
        }
        require((width==9 && masks.size()==293930) || (width==10 && masks.size()==352716),
                "Incomplete binary gathering tree");
        for (int m : masks) {
            int image=0;
            for (int k=0; k<n; ++k) if (m&(1<<k)) image|=1<<destination[m][k];
            require(image==root,"Incorrect transported binary mask");
        }
    }
};

using Crossings = std::array<std::array<int,a+1>,n>;
struct Charts {
    Child left, right;
    Gather gather;
    Crossings crossing{};
    std::array<Bits,2> odd_bounds;

    Charts(const Prices& prices, const char* dir) : left(a,dir), right(b,dir) {
        for (int e=0; e<n; ++e)
            for (int i=std::max(0,e-b); i<=std::min(a,e); ++i)
                crossing[e][i]=rectangle(a-i,e-i)+rectangle(i,b-e+i);
        for (int k=0; k<2; ++k) odd_bounds[k]=mask_bounds(prices,k+a,1);
    }
    template<class First,class Second>
    bool direct(const First& u, const Second& v, int e, int budget) const {
        for (int i=std::max(0,e-b); i<=std::min(a,e); ++i)
            if (u[i]+v[e-i]+crossing[e][i]<=budget) return true;
        return false;
    }
    bool alternative(const Board& x, int budget, bool test_odd_masks=true) const {
        auto pos=inverse_board(x);
        std::array<int,n> masks{};
        int mask=0;
        for (int i=0; i<a; ++i) mask|=1<<pos[i];
        for (int j=0; j<n; ++j) {
            masks[j]=mask;
            int ten=mask|(1<<pos[(j+a)%n]);
            if (test_odd_masks && budget%2 && (odd_bounds[0][rotate_right(mask,j)]<=budget
                             || odd_bounds[1][rotate_right(ten,j)]<=budget)) return true;
            mask=ten^(1<<pos[j]);
        }
        for (int d=0; d<=9; ++d) for (int j=0; j<n; ++j) for (int t=0; t<n; ++t) {
            int m=rotate_right(masks[j],t);
            if (gather.distance[m]!=d) continue;
            Board local{};
            for (int k=0; k<n; ++k) {
                int slot=gather.destination[m][k], rank=(x[(k+t)%n]+n-j)%n;
                local[slot]=rank-(slot>=a ? a : 0);
            }
            if (direct(left.profile(local.data()),right.profile(local.data()+a),(j+n-t)%n,budget-d))
                return true;
        }
        return false;
    }
    bool either_direction(const Board& x, int budget) const {
        return alternative(x,budget) || alternative(inverse_board(x),budget);
    }
    bool one_turn(const Board& x) const {
        for (const Board& base : {x,inverse_board(x)})
            for (int at=0; at<n; ++at) for (int shift : {1,3})
                if (either_direction(move(base,at,shift),36)) return true;
        return false;
    }
};

// For each of the 6 offsets and 8 maximal left rows, one bit records whether
// every legal cut could cost at least 39. Retain the union, then use the actual rows.
struct Entry { std::array<Byte,b> order{}; State id; };
using Groups = std::map<Cost,std::vector<Entry>>;
void insert(Groups& groups, const Child& child, State state, const Cost& row, bool lexicographic) {
    Order order=child.graph.decode(state);
    Entry item{};
    std::copy(order.begin(),order.end(),item.order.begin());
    item.id=lexicographic ? State(rank_order(order)) : state;
    groups[row].push_back(item);
}
Groups select_right(const Charts& charts, const Prices& prices) {
    using Mask=std::uint64_t;
    std::array<std::array<Mask,256>,b+1> accepts{};
    Mask parity[2]{};
    int index=0;
    for (int e=5; e<=10; ++e) for (const auto& upper : prices[a]) {
        Mask bit=Mask(1)<<index++;
        parity[1^(upper[0]%2)]|=bit;
        for (int j=0; j<=b; ++j) {
            int i=e-j;
            int need=(i<0 || i>a) ? 0 : 39-upper[i]-charts.crossing[e][i];
            for (int v=std::max(0,need); v<256; ++v) accepts[j][v]|=bit;
        }
    }
    require(index==48,"Unexpected number of parity/offset filters");
    Groups result;
    const auto& child=charts.right;
    std::size_t retained=0;
    for (State inv=0; inv<child.graph.total; ++inv) {
        Mask possible=accepts[6][child.radius[6][inv]];
        for (int j=5; j>=0 && possible; --j) possible &= accepts[j][child.radius[j][inv]];
        if (!possible || !(possible &= parity[child.radius[0][inv]%2])) continue;
        State s=child.graph.inverse(inv);
        for (int j=7; j<=10 && possible; ++j) possible &= accepts[j][child.radius[b-j][s]];
        if (!possible) continue;
        insert(result,child,s,child.raw(s),false);
        ++retained;
    }
    require(retained==37185 && result.size()==1512,"Unexpected twelve-label profile counts");
    return result;
}

Witnesses read_words(const char* path, std::size_t length=37, std::size_t expected=3) {
    std::ifstream in(path);
    require(bool(in),"Cannot open word bank");
    Witnesses bank;
    std::string line;
    while (std::getline(in,line)) {
        std::istringstream row(line);
        std::array<State,3> key{};
        require(bool(row>>key[0]>>key[1]>>key[2]),"Invalid word identifier");
        Row word;
        int g;
        while (row>>g) {
            require(g!=0 && std::abs(g)<=n,"Invalid physical generator");
            word.push_back(g);
        }
        require(row.eof() && word.size()==length && bank.emplace(key,word).second,"Invalid word row");
    }
    require(bank.size()==expected,"Incomplete word bank");
    return bank;
}
void replay(Witnesses& bank, const std::array<State,3>& key, Board board) {
    const auto it=bank.find(key);
    require(it!=bank.end(),"Uncovered labeled permutation");
    for (int g : it->second) board=move(board,std::abs(g)-1,g>0 ? 1 : 3);
    for (int k=0; k<n; ++k) require(board[k]==k,"Physical word missed its endpoint");
    bank.erase(it);
}

void verify_pairs(const Charts& charts, const Prices& prices, Witnesses& bank) {
    auto upper=terminal_prices(prices,a);
    for (int e=0; e<n; ++e) {
        require(upper[0][e]<=38,"Incomplete even terminal bound");
        require(upper[1][e]<=((std::min(e,n-e)<5) ? 37 : 39),"Incomplete odd terminal bound");
    }
    Groups left;
    for (State s=0; s<charts.left.graph.total; ++s)
        insert(left,charts.left,s,charts.left.small_profiles[s],true);
    require(left.size()==5251,"Unexpected nine-label profile count");
    auto right=select_right(charts,prices);
    const std::array<int,6> expected{8,459,36,11316,4839173,5831078};
    const std::array<int,6> extra{0,0,0,0,144,2475};
    for (int e=5; e<=10; ++e) {
        int initial=0, after_chart=0, after_turn=0;
        for (const auto& [u,reds] : left) {
            bool already_covered=true;
            for (const auto& v : prices[b])
                if ((u[0]+v[0])%2 && !charts.direct(u,v,e,37)) { already_covered=false; break; }
            if (already_covered) continue;
            for (const auto& [v,blues] : right) {
                if ((u[0]+v[0])%2==0 || charts.direct(u,v,e,37)) continue;
                for (const auto& red : reds) for (const auto& blue : blues) {
                    Board x{};
                    for (int k=0; k<a; ++k) x[k]=(red.order[k]+e)%n;
                    for (int k=0; k<b; ++k) x[k+a]=(blue.order[k]+a+e)%n;
                    ++initial;
                    if (charts.either_direction(x,37)) continue;
                    ++after_chart;
                    if (charts.one_turn(x)) continue;
                    ++after_turn;
                    replay(bank,{State(e),red.id,blue.id},x);
                }
            }
        }
        require(initial==expected[e-5] && after_chart==extra[e-5] && after_turn==(e==10 ? 3 : 0),
                "Incomplete interval-pair count at offset "+std::to_string(e));
        std::cout<<"offset "<<e<<"  first cut "<<initial<<"  second cut "<<after_chart
                 <<"  one-turn residual "<<after_turn<<"  uncovered 0"<<std::endl;
    }
    require(bank.empty(),"Unused exceptional words");
}

void measure_gathering(const Charts& charts, const Prices& prices) {
    Bits nearest(count,255);
    std::array<int,22> histogram{};
    std::array<std::array<int,2>,2> retained{};
    auto original=terminal_prices(prices,a);
    for (int m : charts.gather.masks) {
        int old[2]{255,255}, improved[2]{255,255};
        for (int t=0; t<n; ++t) {
            int r=charts.gather.distance[rotate_right(m,t)];
            nearest[m]=std::min<int>(nearest[m],r);
            for (int p=0; p<2; ++p) {
                int sign=(p+r)%2, terminal=original[sign][(n-t)%n];
                old[p]=std::min(old[p],r+terminal);
                improved[p]=std::min(improved[p],r+std::min(terminal,38-sign));
            }
        }
        ++histogram.at(nearest[m]);
        for (int p=0; p<2; ++p) {
            retained[p][0]+=old[p]>38+p;
            retained[p][1]+=improved[p]>38+p;
        }
    }
    std::cout<<"Nine-site masks by distance to a nearest arc:";
    for (int v : histogram) if (v) std::cout<<" "<<v;
    std::cout<<std::endl;
    for (int p=0; p<2; ++p)
        std::cout<<"Masks exceeding "<<38+p<<": "<<retained[p][0]<<" -> "<<retained[p][1]<<std::endl;
    for (int multiplier : {2,4,5,8,10}) {
        int best=255;
        for (int m : charts.gather.masks) {
            int image=0;
            for (int bits=m; bits; bits&=bits-1)
                image|=1<<((__builtin_ctz(unsigned(bits))*multiplier)%n);
            best=std::min(best,nearest[m]+nearest[image]);
        }
        std::cout<<"Two-sided gathering for multiplication by "<<multiplier<<": "<<best<<std::endl;
    }
}
} // namespace

#ifndef WRAPPED4_INTERVAL_LIBRARY
int main(int argc, char** argv) {
    if (argc!=4) throw std::invalid_argument("Pass the profile text, twelve-site table directory, and word bank");
    auto prices=read_profiles(argv[1]);
    auto bank=read_words(argv[3]);
    Charts charts(prices,argv[2]);
    verify_pairs(charts,prices,bank);
    measure_gathering(charts,prices);
    return 0;
}
#endif
