// Seven odd cycles, at most three fixed sites and total circular travel at least 144.
#define WRAPPED4_TRAVEL_LIBRARY
#include "verify_twentyone_circular_travel.cpp"

namespace odd_cycle_travel {
using Count = std::uint64_t;
constexpr int radius = 39;
constexpr int minimum_travel = 144;
int bit(int i) { return 1 << i; }
int first(int mask) { return __builtin_ctz(unsigned(mask)); }
int size(int mask) { return __builtin_popcount(unsigned(mask)); }
int distance(int i, int j) { return std::min(std::abs(i-j), n-std::abs(i-j)); }

struct LongCycle {
    int sites, length, loss;
    std::array<int,7> order{};
};

struct Census {
    const travel::MaskPrices& prices;
    const Charts& charts;
    Board board{};
    std::vector<signed char> triangle_loss;
    std::vector<LongCycle> cycles;
    std::vector<int> long_lengths;
    int fixed;
    std::array<Count,4> totals{};

    Census(const travel::MaskPrices& prices_, const Charts& charts_, int f, std::vector<int> lengths)
        : prices(prices_), charts(charts_), triangle_loss(1<<n), long_lengths(std::move(lengths)), fixed(f) {
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) for (int k=j+1; k<n; ++k)
            triangle_loss[bit(i)|bit(j)|bit(k)] = n-distance(i,j)-distance(j,k)-distance(k,i);
    }

    void certify() {
        ++totals[0];
        if (certified_interval_mask(prices,board,radius)) { ++totals[1]; return; }
        if (certified_interval_mask(prices,inverse_board(board),radius)) { ++totals[2]; return; }
        require(travel::cover(board,radius,prices,charts,false)!=travel::Method::open,
                "Uncovered seven-odd-cycle board");
        ++totals[3];
    }

    // At the least remaining site the cycle is either a singleton or an oriented triple.
    void complete(int free, int singletons, int budget) {
        if (!free) {
            if (!singletons) certify();
            return;
        }
        int i=first(free);
        free ^= bit(i);
        if (singletons) {
            board[i]=i;
            complete(free,singletons-1,budget);
        }
        if (size(free)<singletons+2) return;
        for (int a=free; a; a&=a-1) {
            int j=first(a);
            for (int b=a&(a-1); b; b&=b-1) {
                int k=first(b), loss=triangle_loss[bit(i)|bit(j)|bit(k)];
                if (loss>budget) continue;
                int rest=free^bit(j)^bit(k);
                board[i]=j; board[j]=k; board[k]=i;
                complete(rest,singletons,budget-loss);
                board[i]=k; board[k]=j; board[j]=i;
                complete(rest,singletons,budget-loss);
            }
        }
    }

    void place_long(int index, int free, int budget, int previous) {
        if (index==int(long_lengths.size())) { complete(free,fixed,budget); return; }
        for (const auto& c : cycles) {
            if (c.length!=long_lengths[index] || c.loss>budget || (free&c.sites)!=c.sites) continue;
            if (index && long_lengths[index]==long_lengths[index-1] && c.sites<=previous) continue;
            for (int i=0; i<c.length; ++i) board[c.order[i]]=c.order[(i+1)%c.length];
            place_long(index+1,free^c.sites,budget-c.loss,c.sites);
        }
    }

    void catalogue(int available, int mask, int needed, int length, int budget) {
        if (needed) {
            for (int m=available; size(m)>=needed; m&=m-1)
                catalogue(m&(m-1),mask|bit(first(m)),needed-1,length,budget);
            return;
        }
        LongCycle c{mask,length,0};
        int k=0;
        for (int m=mask; m; m&=m-1) c.order[k++]=first(m);
        // Fix the first site to remove cyclic repetitions. Retain both orientations.
        do {
            int travel=0;
            for (int i=0; i<length; ++i) travel+=distance(c.order[i],c.order[(i+1)%length]);
            c.loss=n*(length/2)-travel;
            if (c.loss<=budget) cycles.push_back(c);
        } while (std::next_permutation(c.order.begin()+1,c.order.begin()+length));
    }

    void run(int even) {
        int free=bit(n)-1, base, orbit;
        if (even==4) {
            const std::array<int,4> tour{0,10,20,9};
            for (int i=0; i<4; ++i) {
                board[tour[i]]=tour[(i+1)%4];
                free^=bit(tour[i]);
            }
            base=39; orbit=42;
        } else {
            board[0]=even; board[even]=0;
            free^=bit(0)|bit(even);
            base=2*even; orbit=21;
        }
        int long_sites=std::accumulate(long_lengths.begin(),long_lengths.end(),0);
        int triples=7-fixed-int(long_lengths.size());
        require(fixed>=0 && fixed<=3 && triples>=0 && fixed+3*triples+long_sites==size(free),
                "These cycles do not fill the 21 sites");
        int budget=base+n*triples-minimum_travel;
        for (int len : long_lengths) budget+=n*(len/2);
        require(budget>=0,"Travel cannot reach the minimum");
        for (int len : {5,7})
            if (std::find(long_lengths.begin(),long_lengths.end(),len)!=long_lengths.end())
                catalogue(free,0,len,len,budget);
        place_long(0,free,budget,0);
        require(totals[0]==totals[1]+totals[2]+totals[3],"Inconsistent terminal counts");
        std::cout<<"orientation counts";
        for (auto v : totals) std::cout<<' '<<v;
        std::cout<<" labeled "<<orbit*totals[0]<<std::endl;
    }
};
}

int main(int argc, char** argv) {
    require(argc==6,"Supply profiles, 12-site tables, even case (4, 9 or 10), fixed count and long lengths (0, 5, 7 or 55)");
    int even=std::stoi(argv[3]), fixed=std::stoi(argv[4]);
    require(even==4 || even==9 || even==10,"Use 4 for a four-cycle or the edge length 9 or 10 for a swap");
    std::string code=argv[5];
    require(code=="0" || code=="5" || code=="7" || code=="55","Invalid odd cycles");
    std::vector<int> lengths;
    if (code!="0") for (char digit : code) lengths.push_back(digit-'0');
    auto prices=short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]),argv[2]);
    odd_cycle_travel::Census(prices,charts,fixed,lengths).run(even);
}
