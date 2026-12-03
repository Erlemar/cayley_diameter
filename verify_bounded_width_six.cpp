// Join literal complementary depths to the six selected sources of an ordinary chart.
#define WRAPPED4_DEPTH_LIBRARY
#include "verify_stable_depth_bounds.cpp"
#include "bounded_gather_prices.hpp"
#include <sstream>

namespace {
constexpr int width=6;
using Six=std::array<int,width>;

// Each abstract digit has at most two literal realizations in depths 0,...,6.
// Maximize the price over exactly those realizations before enumerating long words.
void bounded_subwords(wrapped4_depth::DepthPrices& prices,const char* line) {
    constexpr int length=7;
    BoundedGatherPrices physical(prices,line);
    std::array<std::vector<unsigned char>,length+1> upper;
    std::array<int,length> depths{};
    std::array<int,length+1> best{};
    for (int k=1;k<=length;++k) upper[k].resize(prices.radix[k]);
    auto visit=[&](auto&& self,int size,int code)->void {
        if (size==length) return;
        for (int d=0;d<=width;++d) {
            depths[size]=d;
            int next=5*code+(d<2 ? d : 2+d%3);
            best[size+1]=physical.extend(depths.data(),best.data(),size+1);
            auto& cost=upper[size+1][next];
            cost=std::max<int>(cost,best[size+1]);
            self(self,size+1,next);
        }
    };
    visit(visit,0,0);
    for (int k=1;k<=length;++k) for (int code=0;code<prices.radix[k];++code)
        prices.prices[k][code]=std::min(prices.prices[k][code],upper[k][code]);
}
struct RankOrder {
    Six order{},inverse{},earlier_smaller{};
    int inversions=0;
};

class WidthSix {
    const int n, cap, rectangle, threshold;
    const wrapped4_depth::DepthPrices& prices;
    BoundedGatherPrices physical;
    std::vector<RankOrder> orders;
    std::array<int,32> depths{},prefix{},suffix{};
    std::uint64_t patterns=0,nodes=0,complements=0,by_sum=0,by_order=0,ordinary=0,remaining=0;

    static int remove_rank(unsigned& mask,int rank=0) {
        unsigned bits=mask;
        for (int j=0;j<rank;++j) bits&=bits-1;
        if (!bits) throw std::runtime_error("Removal depth exceeds available sites");
        int site=__builtin_ctz(bits);
        mask^=1u<<site;
        return site;
    }

    void join(int length,int excess) {
        ++complements;
        unsigned targets=((1u<<n)-2), sources=targets;
        int minimum_source=0, area=0;
        std::vector<int> unselected;
        for (int i=0;i<length;++i) {
            int x=remove_rank(targets,depths[i]);
            unselected.push_back(x);
            area+=depths[i];
            minimum_source=std::max(x,minimum_source+1);
            if (minimum_source>=n) return;
            sources^=1u<<minimum_source;
        }
        Six selected_targets{},maximum_sources{};
        for (int i=0;i<width;++i) {
            selected_targets[i]=remove_rank(targets);
            maximum_sources[i]=remove_rank(sources);
        }
        int need=3*(cap+1)-12-excess-area;
        if (std::accumulate(maximum_sources.begin(),maximum_sources.end(),0)<need) return;
        ++by_sum;
        bool found_order=false;
        for (const auto& p:orders) {
            Six limit{},selected{};
            int ceiling=n,sum=0;
            for (int i=width-1;i>=0;--i) {
                ceiling=std::min({ceiling-1,maximum_sources[i],selected_targets[p.inverse[i]]});
                limit[i]=ceiling;
                sum+=ceiling;
            }
            int largest=sum-width*(width-1)/2+p.inversions;
            if (ceiling<1 || largest<need) continue;
            found_order=true;
            auto assign=[&](auto&& self,int i,int upper,int slack,int selected_area)->void {
                if (i<0) {
                    if (area+selected_area>rectangle-6) return;
                    ++ordinary;
                    Six selected_depths{};
                    std::array<int,width+1> best{};
                    for (int j=0;j<width;++j) {
                        selected_depths[j]=selected[p.order[j]]-p.earlier_smaller[j];
                        best[j+1]=physical.extend(selected_depths.data(),best.data(),j+1);
                    }
                    if (area+selected_area+best[width]+excess<3*(cap+1)) return;
                    ++remaining;
                    std::vector<int> board(n,-1);
                    board[0]=width;
                    for (int j=0;j<width;++j) board[selected[p.order[j]]]=(selected_targets[j]+width)%n;
                    int j=0;
                    for (int x=1;x<n;++x) if (board[x]<0) board[x]=(unselected[j++]+width)%n;
                    std::cout<<"Remaining";
                    for (int x:board) std::cout<<' '<<x;
                    std::cout<<'\n';
                    return;
                }
                for (int x=std::min(upper-1,limit[i]);x>=i+1 && limit[i]-x<=slack;--x) {
                    int loss=limit[i]-x;
                    selected[i]=x;
                    self(self,i-1,x,slack-loss,selected_area-loss);
                }
            };
            assign(assign,width-1,n,largest-need,largest);
        }
        by_order+=found_order;
    }

    void realize(const std::string& word,int j) {
        ++nodes;
        if (prefix[j]+suffix[j]<threshold) return;
        if (j==int(word.size())) {
            join(j,prefix[j]);
            return;
        }
        for (int d=0;d<=width;++d) {
            if ((d<2 ? d : 2+d%3)!=word[j]-'0') continue;
            depths[j]=d;
            prefix[j+1]=physical.extend(depths.data(),prefix.data(),j+1);
            realize(word,j+1);
        }
    }

public:
    WidthSix(int size,const wrapped4_depth::DepthPrices& p,const char* line)
        : n(size),cap((size*size/4+4)/3),rectangle(width*(size-width)),
          threshold(3*(cap+1)-(rectangle-6)-12),prices(p),physical(p,line) {
        Six values{0,1,2,3,4,5};
        do {
            RankOrder order;
            order.order=values;
            for (int j=0;j<width;++j) {
                order.inverse[values[j]]=j;
                for (int i=0;i<j;++i) order.earlier_smaller[j]+=values[i]<values[j];
                order.inversions+=j-order.earlier_smaller[j];
            }
            orders.push_back(order);
        } while (std::next_permutation(values.begin(),values.end()));
    }

    bool run(std::istream& input) {
        std::string word;
        int quoted;
        while (input>>quoted>>word) {
            const int size=word.size();
            if (size!=n-width-1 || quoted<threshold) throw std::runtime_error("Invalid depth pattern");
            ++patterns;
            suffix[size]=0;
            for (int i=size-1;i>=0;--i) {
                int code=0, upper=250;
                for (int k=1;k<=std::min(8,size-i);++k) {
                    int d=word[i+k-1]-'0';
                    if (d<0 || d>4) throw std::runtime_error("Invalid depth symbol");
                    code=5*code+d;
                    upper=std::min(upper,suffix[i+k]+prices.prices[k][code]);
                }
                suffix[i]=upper;
            }
            if (suffix[0]!=quoted) throw std::runtime_error("Abstract suffix bound disagrees");
            realize(word,0);
        }
        if (!input.eof()) throw std::runtime_error("Incomplete depth patterns");
        std::cout<<"Width six "<<n<<" threshold "<<threshold<<" patterns "<<patterns
                 <<" prefixes "<<nodes<<" complementary "<<complements
                 <<" sum "<<by_sum<<" order "<<by_order<<" ordinary "<<ordinary
                 <<" remaining "<<remaining<<'\n';
        return !remaining && patterns>0;
    }
};

// A different origin can give a cheaper partition of the same physical board.
class Recut {
    const int n,cap;
    BoundedGatherPrices physical;

    int cost(const std::vector<int>& requests,unsigned available) {
        int size=0,area=0;
        std::array<int,32> ds{},best{};
        for (int x:requests) {
            unsigned bit=1u<<x;
            if (!(available&bit)) throw std::logic_error("Repeated request");
            ds[size]=__builtin_popcount(available&(bit-1));
            area+=ds[size++];
            available^=bit;
            best[size]=physical.extend(ds.data(),best.data(),size);
        }
        return area+best[size];
    }

    bool at_origins(const std::vector<int>& p) {
        const unsigned full=(1u<<n)-1;
        std::vector<int> v(n),inverse(n);
        for (int o=0;o<n;++o) {
            int b=(p[o]-o+n)%n;
            unsigned positive=0,ties=0;
            for (int i=0;i<n;++i) {
                v[i]=(p[(i+o)%n]-p[o]+n)%n;
                inverse[v[i]]=i;
                if (v[i]>i) positive|=1u<<i;
                if (v[i]==i && i) ties|=1u<<i;
            }
            int need=b-__builtin_popcount(positive);
            if (need<0 || need>__builtin_popcount(ties)) continue;
            for (unsigned more=ties;;more=(more-1)&ties) {
                if (__builtin_popcount(more)==need) {
                    unsigned selected=positive|more;
                    std::vector<int> sources,targets;
                    for (int i=1;i<n;++i) {
                        if (selected&(1u<<inverse[i])) sources.push_back(inverse[i]);
                        if (!(selected&(1u<<i))) targets.push_back(v[i]);
                    }
                    if (cost(sources,full)+cost(targets,full^1u)<3*(cap+1)) return true;
                }
                if (!more) break;
            }
        }
        return false;
    }
public:
    Recut(int size,const wrapped4_depth::DepthPrices& prices,const char* line)
        :n(size),cap((size*size/4+4)/3),physical(prices,line) {}

    bool run(std::istream& input) {
        std::string line;
        std::uint64_t count=0,missed=0;
        while (std::getline(input,line)) {
            std::istringstream fields(line);
            std::string tag;
            fields>>tag;
            if (tag=="Width") continue;
            if (tag!="Remaining") throw std::runtime_error("Unknown candidate record");
            std::vector<int> p(n),inverse(n);
            unsigned seen=0;
            for (int i=0;i<n;++i) {
                int x;
                if (!(fields>>x) || x<0 || x>=n || (seen&(1u<<x)))
                    throw std::runtime_error("Incomplete board");
                seen|=1u<<x;
                p[i]=x;
                inverse[x]=i;
            }
            if (fields>>tag) throw std::runtime_error("Extra board entries");
            ++count;
            if (at_origins(p) || at_origins(inverse)) continue;
            auto reflect=[&](const std::vector<int>& board) {
                std::vector<int> other(n);
                for (int i=0;i<n;++i) other[i]=(n-board[(n-i)%n])%n;
                return other;
            };
            if (at_origins(reflect(p)) || at_origins(reflect(inverse))) continue;
            ++missed;
            std::cout<<"Unpriced";
            for (int x:p) std::cout<<' '<<x;
            std::cout<<'\n';
        }
        if (!input.eof()) throw std::runtime_error("Cut search input interrupted");
        std::cout<<"Alternate origins "<<n<<" boards "<<count<<" remaining "<<missed<<'\n';
        return !missed;
    }
};
}

int main(int argc,char** argv) {
    if (argc==7 && (std::string(argv[1])=="--bounded" || std::string(argv[1])=="--bounded-words")) {
        int n=std::stoi(argv[2]);
        if (n<22 || n>25) return 2;
        wrapped4_depth::DepthPrices prices(argv[3],argv[4],argv[5]);
        bounded_subwords(prices,argv[6]);
        if (std::string(argv[1])=="--bounded-words") {
            int length=n-width-1,cap=(n*n/4+4)/3;
            int minimum=3*(cap+1)-(width*(n-width)-6)-12;
            std::string word(length,'0');
            wrapped4_depth::History start;
            start.fill(250);start.back()=0;
            wrapped4_depth::high_words(prices,0,minimum,word,0,0,start,wrapped4_depth::suffix_bounds(prices,0,length));
            return 0;
        }
        WidthSix job(n,prices,argv[6]);
        return job.run(std::cin)?0:1;
    }
    if (argc==7 && std::string(argv[1])=="--recut") {
        int n=std::stoi(argv[2]);
        if (n<22 || n>25) return 2;
        wrapped4_depth::DepthPrices prices(argv[3],argv[4],argv[5]);
        Recut search(n,prices,argv[6]);
        return search.run(std::cin) ? 0 : 1;
    }
    if (argc!=6) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n=std::stoi(argv[1]);
    if (n<22 || n>25) return 2;
    wrapped4_depth::DepthPrices prices(argv[2],argv[3],argv[4]);
    WidthSix search(n,prices,argv[5]);
    return search.run(std::cin) ? 0 : 1;
}
