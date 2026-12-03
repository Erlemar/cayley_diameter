// Generate the two-panel prices for one bin of width 9, 10 or 11.
// Build with C++17. Pass the bin width and an output filename.
#include "two_cut_census.hpp"
#include <array>
#include <fstream>

namespace {
using Triple = std::array<int,3>;
using Costs = std::array<unsigned char,6>;
using Matrix = std::array<int,36>;

int lex_rank(const Order& order) {
    int remaining=(1<<order.size())-1, radix=int(order.size()), rank=0;
    for (int label : order) {
        int bit=1<<label;
        rank=rank*radix+__builtin_popcount(unsigned(remaining&(bit-1)));
        remaining^=bit;
        --radix;
    }
    return rank;
}

std::vector<unsigned char> line_distances(int width) {
    Census census(width);
    auto distances=census.explore(0);
    std::vector<unsigned char> result(census.total);
    State state=0;
    for (int mask : census.masks) {
        Order left,right,order(width);
        for (int i=0; i<width; ++i) ((mask&(1<<i)) ? left : right).push_back(i);
        for (const auto& lo : census.low.orders) {
            for (std::size_t i=0; i<left.size(); ++i) order[left[i]]=lo[i];
            for (const auto& hi : census.high.orders) {
                for (std::size_t i=0; i<right.size(); ++i) order[right[i]]=census.split+hi[i];
                result[lex_rank(order)]=distances[state++];
            }
        }
    }
    if (state!=census.total) throw std::logic_error("Incomplete line census");
    return result;
}

struct Bin {
    int width, blanks;
    std::array<int,12> factorial{1};
    std::vector<Triple> orders;
    std::vector<Order> blank_orders;
    std::vector<std::vector<int>> rotated;
    std::vector<unsigned char> distances;

    explicit Bin(int w) : width(w), blanks(w-3), rotated(blanks+1), distances(line_distances(w)) {
        for (int i=1; i<=width; ++i) factorial[i]=i*factorial[i-1];
        Triple t{0,1,2};
        do { orders.push_back(t); } while (std::next_permutation(t.begin(),t.end()));
        Order b(blanks);
        std::iota(b.begin(),b.end(),0);
        do {
            blank_orders.push_back(b);
            for (int e=0; e<=blanks; ++e) {
                Order p=b;
                std::rotate(p.begin(),p.begin()+e,p.end());
                rotated[e].push_back(lex_rank(p));
            }
        } while (std::next_permutation(b.begin(),b.end()));
    }

    // The blank labels have the specified order. Insert the three marks
    // together at each gap and look up all six possible internal orders.
    std::vector<Costs> layouts(const Triple& marks) const {
        int mask=(1<<marks[0])|(1<<marks[1])|(1<<marks[2]);
        Order fixed;
        for (int i=0; i<width; ++i) if (!(mask&(1<<i))) fixed.push_back(i);
        std::vector<Costs> result(blank_orders.size()*(blanks+1));
        for (std::size_t i=0; i<blank_orders.size(); ++i) {
            int remaining=((1<<width)-1)^mask;
            std::array<int,9> prefix{}, suffix{}, digits{}, suffix_set{};
            for (int j=0; j<blanks; ++j) {
                int label=fixed[blank_orders[i][j]], bit=1<<label;
                suffix_set[j]=remaining;
                digits[j]=__builtin_popcount(unsigned(remaining&(bit-1)));
                int extra=__builtin_popcount(unsigned(mask&(bit-1)));
                prefix[j+1]=prefix[j]+factorial[width-j-1]*(digits[j]+extra);
                remaining^=bit;
            }
            for (int j=blanks-1; j>=0; --j)
                suffix[j]=suffix[j+1]+factorial[blanks-j-1]*digits[j];
            for (int gap=0; gap<=blanks; ++gap) {
                Triple smaller{};
                for (int k=0; k<3; ++k)
                    smaller[k]=__builtin_popcount(unsigned(suffix_set[gap]&((1<<marks[k])-1)));
                for (int s=0; s<6; ++s) {
                    const auto& ord=orders[s];
                    int rank=prefix[gap]+suffix[gap];
                    for (int k=0; k<3; ++k) {
                        int digit=smaller[ord[k]];
                        for (int j=k+1; j<3; ++j) digit+=ord[j]<ord[k];
                        rank+=factorial[width-gap-k-1]*digit;
                    }
                    result[i*(blanks+1)+gap][s]=distances.at(rank);
                }
            }
        }
        return result;
    }

    Matrix price(const std::vector<Costs>& costs,int e,Matrix* witness) const {
        // Lengths from wrapped4_runs.rectangle for the two blank packets.
        static const int rectangles[3][9]={{0,5,4,3,4,5,0},{0,2,4,4,4,4,2,0},{0,5,4,5,6,5,4,5,0}};
        int other=blanks-e, rectangle=rectangles[width-9][e];
        Matrix answer;
        answer.fill(99);
        for (std::size_t i=0; i<blank_orders.size(); ++i) {
            Costs front,back,front_slot{},back_slot{};
            front.fill(99);
            back.fill(99);
            for (int slot=0; slot<6; ++slot) {
                const auto& slots=orders[slot];
                int m=int(std::find(slots.begin(),slots.end(),0)-slots.begin());
                int l=int(std::find(slots.begin(),slots.end(),1)-slots.begin()), h=3-m-l;
                int gap=e*(l<m)+other*(h<m);
                auto row=l<h ? i : std::size_t(rotated[e][i]);
                const auto& ds=costs[row*(blanks+1)+gap];
                int left=e*(m<l)+other*(h<m)+rectangle*(h<l);
                int right=e*(l<m)+other*(m<h)+rectangle*(l<h);
                for (int s=0; s<6; ++s) {
                    if (left+ds[s]<front[s]) {front[s]=left+ds[s]; front_slot[s]=slot;}
                    if (right+ds[s]<back[s]) {back[s]=right+ds[s]; back_slot[s]=slot;}
                }
            }
            for (int s=0; s<6; ++s) for (int t=0; t<6; ++t) {
                int value=front[s]+back[t];
                if (value>=answer[6*s+t]) continue;
                answer[6*s+t]=value;
                if (witness) (*witness)[6*s+t]=36*int(i)+6*front_slot[s]+back_slot[t];
            }
        }
        return answer;
    }
};
}

int main(int argc,char** argv) {
    if (argc!=3 && argc!=5) return 2;
    int width=std::stoi(argv[1]);
    if (width<9 || width>11) return 2;
    Bin bin(width);
    std::ofstream out(argv[2]);
    std::ofstream witnesses;
    if (argc==5) {
        witnesses.open(argv[3]);
        std::ofstream lex(argv[4],std::ios::binary);
        lex.write(reinterpret_cast<const char*>(bin.distances.data()),bin.distances.size());
        if (!lex || !witnesses) throw std::runtime_error("Failed to open replay tables");
    }
    for (int a=0; a<width; ++a) for (int b=a+1; b<width; ++b) for (int c=b+1; c<width; ++c) {
        auto costs=bin.layouts({a,b,c});
        for (int e=0; e<=bin.blanks; ++e) {
            out<<a<<' '<<b<<' '<<c<<' '<<e;
            Matrix witness;
            auto prices=bin.price(costs,e,argc==5 ? &witness : nullptr);
            for (int v : prices) out<<' '<<v;
            out<<'\n';
            if (argc==5) {
                witnesses<<a<<' '<<b<<' '<<c<<' '<<e;
                for (int value : witness) witnesses<<' '<<value;
                witnesses<<'\n';
            }
        }
    }
    if (!out) throw std::runtime_error("Failed to write price table");
    if (argc==5 && !witnesses) throw std::runtime_error("Failed to write replay table");
}
