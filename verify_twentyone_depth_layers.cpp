// Recover a complete 21-site board from the two absolute removal-depth lists of its canonical chart.
#define WRAPPED4_DEPTH_LIBRARY
#include "verify_stable_depth_bounds.cpp"
#include "bounded_gather_prices.hpp"
#include "twentyone_signed_window_screen.hpp"
#include <climits>
#include <fstream>
#include <stdexcept>
#include <string>

bool covered_sharp_board(const int*, int);

namespace {
constexpr int sites = 21;
using List = std::array<unsigned char, sites>;
using Coordinates = std::array<std::uint64_t, 3>;
constexpr std::uint64_t high_bits = 0x8080808080808080ULL;
struct Unselected {
    Coordinates limits{high_bits,high_bits,high_bits};
};
void put(Coordinates& coordinates, int j, int value) {
    coordinates[j/8] |= std::uint64_t(value) << (8*(j%8));
}
int get(const Coordinates& coordinates, int j) {
    return int((coordinates[j/8] >> (8*(j%8))) & 127);
}
struct RowCounts {
    std::uint64_t pairs = 0, ordinary = 0, travel = 0, charts = 0, unpriced = 0;
};

// Index large groups of complementary lists by their coordinate inequalities.
// All reported raw counts still include every pair in the original group.
class CoordinateIndex {
    static constexpr int positions=20,limits=22;
    std::size_t blocks;
    std::array<std::array<int,limits>,positions> count{};
    std::vector<std::uint64_t> bits;

    std::size_t offset(int position,int bound) const {return (position*limits+bound)*blocks;}
public:
    explicit CoordinateIndex(const std::vector<Unselected>& entries)
        :blocks((entries.size()+63)/64),bits(positions*limits*blocks) {
        for (std::size_t z=0;z<entries.size();++z) for (int i=0;i<positions;++i) {
            int b=get(entries[z].limits,i);
            ++count[i][b];
            bits[offset(i,b)+z/64]|=std::uint64_t{1}<<(z%64);
        }
        for (int i=0;i<positions;++i) for (int b=limits-2;b>=0;--b) {
            count[i][b]+=count[i][b+1];
            auto start=offset(i,b);
            for (std::size_t z=0;z<blocks;++z) bits[start+z]|=bits[start+blocks+z];
        }
    }

    template<class Visit>
    void visit(const Coordinates& wanted,Visit match) const {
        // Intersect the three sparsest masks and check the remaining coordinates
        // on each individual entry. Empty individual coordinates terminate now.
        std::array<int,3> sizes{INT_MAX,INT_MAX,INT_MAX};
        std::array<std::size_t,3> where{};
        for (int i=0;i<positions;++i) {
            int bound=get(wanted,i),size=count[i][bound];
            if (!size) return;
            if (size>=sizes[2]) continue;
            auto start=offset(i,bound);
            for (int j=0;j<3;++j) if (size<sizes[j]) {
                std::swap(size,sizes[j]);std::swap(start,where[j]);
            }
        }
        for (std::size_t z=0;z<blocks;++z) {
            auto choices=bits[where[0]+z]&bits[where[1]+z]&bits[where[2]+z];
            for (;choices;choices&=choices-1) match(64*z+__builtin_ctzll(choices));
        }
    }
};

class DepthJoin {
    struct PrefixNode {
        std::array<int,5> child{};
        int suffix=0, min_area=111, max_area=-1;
    };
    int width, odd_area, maximum_area, required_excess, selected_sign;
    const wrapped4_depth::DepthPrices* prices;
    BoundedGatherPrices* local;
    std::array<int, 22> depths{}, prefix_cost{}, suffix_cost{}, removed{};
    std::array<int, 9> powers{1};
    int threshold = 0;
    std::array<std::uint64_t, 2> retained{};
    const SignedWindowScreen& odd;
    const SignedWindowScreen& even;
    std::array<std::array<std::vector<Unselected>, 45>, 111> unselected;
    std::array<std::array<std::unique_ptr<CoordinateIndex>,45>,111> index;
    std::array<std::array<int, sites>, sites> distance{};
    std::array<RowCounts, 2> counts{};
    std::array<std::array<int,111>,111> companion{};

    void price(const List& sources, int area, int used, int allowance) {
        List remaining{};
        int size = 0;
        for (int i = 1; i < sites; ++i) if (!(used & (1<<i))) remaining[size++] = i;
        Coordinates wanted{};
        for (int j=0;j<width;++j) put(wanted,j,sources[j]);
        for (int j=0;j<size;++j) put(wanted,width+j,sites-remaining[j]);
        for (int sign : {0, 1}) {
            if (selected_sign>=0 && sign!=selected_sign) continue;
            int other_area = (sign ? odd_area : maximum_area)-area;
            if (other_area < 0) continue;
            auto& row = counts[sign];
            for (int cost = std::max(0, required_excess-allowance); cost < 45; ++cost) {
              const auto& group = unselected[other_area][cost];
              row.pairs += group.size();
              auto examine=[&](std::size_t z) {
                // Each byte starts with a high bit and holds one site index.
                // Subtracting another index cannot borrow from the next byte.
                const auto& limits=group[z].limits;
                auto comparison=(limits[0]-wanted[0]) & (limits[1]-wanted[1]) & (limits[2]-wanted[2]);
                if ((comparison & high_bits)!=high_bits) return;
                ++row.ordinary;
                std::array<int, sites> board{};
                board[0] = width;
                int sum = distance[0][width];
                auto assign = [&](int i, int j) {
                    board[i] = (j+width)%sites;
                    sum += distance[i][board[i]];
                };
                for (int j = 0; j < width; ++j) assign(sources[j],get(limits,j));
                for (int j = 0; j < size; ++j) assign(remaining[j],sites-get(limits,width+j));
                if (sum < (sign ? 124 : 135) || sum > (sign ? 183 : 179)) return;
                ++row.travel;
                const auto& screen = sign ? odd : even;
                if (!screen.all(board)) return;
                std::array<int, sites> inverse{};
                for (int i = 0; i < sites; ++i) inverse[board[i]] = i;
                if (!screen.all(inverse)) return;
                ++row.charts;
                if (!covered_sharp_board(board.data(), sign ? 37 : 38)) {
                    ++row.unpriced;
                    std::cout << "Unpriced";
                    for (int x : board) std::cout << ' ' << x;
                    std::cout << '\n';
                }
              };
              if (index[other_area][cost]) index[other_area][cost]->visit(wanted,examine);
              else for (std::size_t z=0;z<group.size();++z) examine(z);
            }
        }
    }

    // Leftward lists are reflected into the rightward comparison convention of (544).
    int next_price(const List& list, int end) const {
        int code = 0, mask = 0, guards = 2, best = 250;
        for (int k = 1; k <= std::min(end, 8); ++k) {
            int i = end-k;
            guards = std::min(guards, depths[i]);
            code += (depths[i]%3)*powers[k-1];
            if (k >= 2) mask |= int(list[i] < list[i+1]) << (k-2);
            int claims = 0;
            if (guards == 2) for (int t = 0; t < std::min(k-1, 2); ++t) {
                int a = std::min(list[end-t-1], list[end-t-2]);
                int b = std::max(list[end-t-1], list[end-t-2]);
                int between = ((1<<b)-1) ^ ((1<<(a+1))-1);
                if (!(between & ~removed[i])) claims |= 1<<t;
            }
            best = std::min(best, prefix_cost[i]+prices->concrete(k,code,mask,guards,claims));
        }
        return best;
    }

    void complete(int guard,int area,int allowance,const List& list,int used) {
        ++retained[guard];
        if (guard) {
            price(list,area,used,allowance);
            return;
        }
        Unselected entry;
        for (int v=0;v<20-width;++v) put(entry.limits,width+v,sites-list[v]);
        int size=0;
        for (int i=1;i<sites;++i) if (!(used&(1<<i))) put(entry.limits,size++,i);
        unselected[area][allowance].push_back(entry);
    }

    void realize(const std::string& word, int guard, int j, int available,
                 int area, List& list, int used) {
        if (area > maximum_area || (prices && prefix_cost[j]+suffix_cost[j] < threshold)) return;
        if (j == int(word.size())) {
            complete(guard,area,prices?prefix_cost[j]:threshold,list,used);
            return;
        }
        int depth = 0;
        for (int choices = available; choices; choices &= choices-1, ++depth) {
            if ((depth < 2 ? depth : 2+depth%3) != word[j]-'0') continue;
            int i = __builtin_ctz(static_cast<unsigned>(choices));
            // The other list's increasing physical sites bound this entry.
            // Earlier layer censuses retain their original pre-join counts.
            if (odd_area >= 77 && i > j+1+(guard ? 20-width : width)) continue;
            list[j] = i;
            if (prices) {
                depths[j] = depth;
                removed[j+1] = used | (1<<i);
                prefix_cost[j+1] = local ? local->extend(depths.data(),prefix_cost.data(),j+1)
                                         : next_price(list,j+1);
            }
            realize(word, guard, j+1, available^(1<<i), area+depth, list, used|(1<<i));
        }
    }

    void insert_prefix(std::vector<PrefixNode>& tree,const std::string& word,int guard) const {
        int lo[22]{},hi[22]{},length=int(word.size());
        const int maximum=guard?sites-width:width;
        for(int j=length-1;j>=0;--j) {
            const int digit=word[j]-'0';
            int small=100,large=-1;
            for(int d=guard;d<=std::min(maximum,20+guard-j-1);++d)
                if((d<2?d:2+d%3)==digit) {small=std::min(small,d);large=d;}
            if(large<0)return;
            lo[j]=lo[j+1]+small;hi[j]=hi[j+1]+large;
        }
        int node=0;
        for(int j=0;j<=length;++j) {
            tree[node].suffix=std::max(tree[node].suffix,suffix_cost[j]);
            tree[node].min_area=std::min(tree[node].min_area,lo[j]);
            tree[node].max_area=std::max(tree[node].max_area,hi[j]);
            if(j==length)break;
            int digit=word[j]-'0',next=tree[node].child[digit];
            if(!next) {
                next=int(tree.size());tree[node].child[digit]=next;tree.emplace_back();
            }
            node=next;
        }
    }

    void realize_tree(const std::vector<PrefixNode>& tree,int node,int guard,int length,int j,
                      int available,int area,List& list,int used) {
        const auto& current=tree[node];
        int max_cost=prefix_cost[j]+current.suffix,low=area+current.min_area;
        if(low>maximum_area || max_cost<threshold)return;
        if(guard && max_cost+companion[low][std::min(maximum_area,area+current.max_area)]<required_excess)return;
        if(j==length) {
            complete(guard,area,prefix_cost[j],list,used);
            return;
        }
        // Earlier requests lie before the current opposite bound. This leaves
        // at most width (complement) or sites-width (guarded) smaller free sites, (847).
        int bound=guard?sites-width:width;
        int last=j+1+(guard?20-width:width),depth=0;
        for(int bits=available;bits && depth<=bound;bits&=bits-1,++depth) {
            int site=__builtin_ctz(unsigned(bits));
            if(site>last)break;
            int next=current.child[depth<2?depth:2+depth%3];
            if(!next)continue;
            list[j]=site;depths[j]=depth;
            prefix_cost[j+1]=local->extend(depths.data(),prefix_cost.data(),j+1);
            realize_tree(tree,next,guard,length,j+1,available^(1<<site),area+depth,list,used|(1<<site));
        }
    }

    void build_companion_bounds() {
        std::array<int,111> best{};best.fill(-250);
        for(int guarded=0;guarded<=maximum_area;++guarded)
            for(int sign:{0,1}) {
                if(selected_sign>=0 && selected_sign!=sign)continue;
                int a=(sign?odd_area:maximum_area)-guarded;
                if(a<0)continue;
                for(int c=0;c<45;++c)if(!unselected[a][c].empty())best[guarded]=std::max(best[guarded],c);
            }
        for(int lo=0;lo<=maximum_area;++lo) {
            int high=-250;
            for(int hi=lo;hi<=maximum_area;++hi)companion[lo][hi]=high=std::max(high,best[hi]);
        }
    }

public:
    DepthJoin(int b, int odd_distance, const wrapped4_depth::DepthPrices* physical,
              const SignedWindowScreen& o, const SignedWindowScreen& e, int sign,
              BoundedGatherPrices* bounded)
        : width(b), odd_area(odd_distance), maximum_area(odd_distance+3),
          required_excess(117-odd_distance), selected_sign(sign), prices(physical), local(bounded), odd(o), even(e) {
        for (int k = 1; k <= 8; ++k) powers[k] = 3*powers[k-1];
        for (int i = 0; i < sites; ++i)
            for (int j = 0; j < sites; ++j)
                distance[i][j] = std::min(std::abs(i-j), sites-std::abs(i-j));
    }

    void read(const char* filename, int guard, int minimum,bool shared_prefixes=false) {
        threshold = minimum;
        std::ifstream input(filename);
        int allowance;
        std::string word;
        List list{};
        std::vector<PrefixNode> tree(1);
        while (input >> allowance >> word) {
            if (int(word.size()) != (guard ? width : 20-width) || allowance < threshold)
                throw std::runtime_error("Invalid extremal depth pattern");
            if (prices) {
                std::vector<int> suffix;
                suffix_cost[word.size()] = 0;
                for (int i = int(word.size())-1; i >= 0; --i) {
                    int digit = word[i]-'0';
                    if (digit < guard || digit > 4) throw std::runtime_error("Invalid depth digit");
                    int sample = digit < 2 ? digit : digit == 4 ? 2 : digit+1;
                    suffix.insert(suffix.begin(),sample);
                    suffix_cost[i] = prices->individual(suffix);
                }
                if (allowance != suffix_cost[0]) throw std::runtime_error("Incorrect abstract allowance");
            }
            if(shared_prefixes)insert_prefix(tree,word,guard);
            else realize(word, guard, 0, (1<<sites)-(guard ? 1 : 2), 0, list, 0);
        }
        if(shared_prefixes) {
            if(guard)build_companion_bounds();
            realize_tree(tree,0,guard,guard?width:20-width,0,(1<<sites)-(guard?1:2),0,list,0);
        }
        std::cout << "Retained lists guard " << guard << " width " << width << " count " << retained[guard] << std::endl;
        if (!input.eof()) throw std::runtime_error("Incomplete depth patterns");
        if (!guard && local) for (int a=0;a<=maximum_area;++a) for (int c=0;c<45;++c)
            if (unselected[a][c].size()>=256) index[a][c]=std::make_unique<CoordinateIndex>(unselected[a][c]);
    }

    bool report() const {
        for (int sign : {0, 1}) {
            if (selected_sign>=0 && sign!=selected_sign) continue;
            const auto& row = counts[sign];
            std::cout << "Depth layer " << (sign ? odd_area : maximum_area) << " width " << width
                      << " raw " << row.pairs << " ordinary " << row.ordinary << " travel " << row.travel
                      << " charts " << row.charts << " open " << row.unpriced << '\n';
        }
        return !counts[0].unpriced && !counts[1].unpriced;
    }
};
}

int main(int argc, char** argv) {
    bool shared_prefixes=argc==14 && std::string(argv[13])=="--shared-prefixes";
    if (argc != 5 && (argc<11 || (argc>13 && !shared_prefixes))) return 2;
    int b = std::stoi(argv[2]);
    int odd_area = argc >= 11 ? std::stoi(argv[5]) : 71;
    int sign = argc >= 12 ? std::stoi(argv[11]) : -1;
    if (sign < -1 || sign > 1) return 2;
    if (b < 1 || b >= 20 || odd_area < 71 || odd_area > 99 || odd_area%2 != 1) return 2;
    std::unique_ptr<wrapped4_depth::DepthPrices> prices;
    if (argc >= 11) prices = std::make_unique<wrapped4_depth::DepthPrices>(argv[6],argv[7],argv[8]);
    std::unique_ptr<BoundedGatherPrices> local;
    if (argc>=13) local=std::make_unique<BoundedGatherPrices>(*prices,argv[12]);
    SignedWindowScreen odd(argv[1],37), even(argv[1],38);
    DepthJoin job(b,odd_area,prices.get(),odd,even,sign,local.get());
    job.read(argv[3],0,argc >= 11 ? std::stoi(argv[9]) : 28,shared_prefixes);
    job.read(argv[4],1,argc >= 11 ? std::stoi(argv[10]) : 18,shared_prefixes);
    return job.report() ? 0 : 1;
}
