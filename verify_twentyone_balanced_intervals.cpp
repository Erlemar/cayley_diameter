// Certify the ten-plus-eleven interval bound, using the nine-plus-twelve theorem (482).
// Pass shortened_grid_profiles.txt and the directory of the seven twelve-site distance tables.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"

namespace balanced {
constexpr int first=10, second=11;
struct Checks {
    Charts nine;
    Child ten, eleven;
    Gather gathering;
    std::array<std::array<Bits,2>,2> uniform;
    std::array<std::array<int,first+1>,n> rectangle_cost{};

    Checks(const Prices& prices, const char* directory)
        : nine(prices,directory), ten(first,directory), eleven(second,directory), gathering(first) {
        for (int w=0; w<2; ++w) {
            uniform[0][w]=mask_bounds(prices,9+w,0);
            uniform[1][w]=nine.odd_bounds[w];
        }
        for (int e=0; e<n; ++e) for (int i=std::max(0,e-second); i<=std::min(first,e); ++i)
            rectangle_cost[e][i]=rectangle(first-i,e-i)+rectangle(i,second-e+i);
    }

    template<class Left,class Right>
    bool direct(const Left& u, const Right& v, int e, int budget) const {
        for (int i=std::max(0,e-second); i<=std::min(first,e); ++i)
            if (u[i]+v[e-i]+rectangle_cost[e][i]<=budget) return true;
        return false;
    }

    bool alternative(const Board& x, int budget) const {
        auto sites=inverse_board(x);
        int mask=0;
        for (int i=0; i<9; ++i) mask|=1<<sites[i];
        std::array<std::array<int,n>,2> masks{};
        for (int j=0; j<n; ++j) {
            int extended=mask|(1<<sites[(j+9)%n]);
            masks[0][j]=mask;
            masks[1][j]=extended;
            if (uniform[budget%2][0][rotate_right(mask,j)]<=budget ||
                uniform[budget%2][1][rotate_right(extended,j)]<=budget) return true;
            // A nonempty proper circular subset is an interval exactly when it has two boundaries.
            if (budget>=38-budget%2 && __builtin_popcount(unsigned(mask^rotate_right(mask,1)))==2)
                return true;
            mask=extended^(1<<sites[j]);
        }
        for (int d=0; d<=9; ++d) for (int w=0; w<2; ++w) {
            const auto& tree=w==0 ? nine.gather : gathering;
            for (int j=0; j<n; ++j) for (int t=0; t<n; ++t) {
                int m=rotate_right(masks[w][j],t);
                if (tree.distance[m]!=d) continue;
                Board local{};
                for (int k=0; k<n; ++k) {
                    int q=tree.destination[m][k];
                    local[q]=(x[(k+t)%n]+n-j)%n-(q>=9+w ? 9+w : 0);
                }
                int e=(j+n-t)%n;
                if (w==0) {
                    if (nine.direct(nine.left.profile(local.data()),nine.right.profile(local.data()+9),e,budget-d))
                        return true;
                } else if (direct(ten.profile(local.data()),eleven.profile(local.data()+first),e,budget-d))
                    return true;
            }
        }
        return false;
    }

    Groups candidates(const Child& child, const std::vector<Row>& other_maxima) const {
        // For each parity, a mask bit stands for a fixed offset and a maximal row on the other side.
        // Intersect the per-coordinate tests before decoding any candidate order.
        using Mask=std::uint64_t;
        std::array<std::array<std::array<Mask,256>,12>,2> passes{};
        int index=0, width=child.graph.n;
        for (int e=4; e<=10; ++e) for (const auto& other : other_maxima) {
            require(index<64,"Too many filter rows");
            Mask bit=Mask(1)<<index++;
            for (int p=0; p<2; ++p) for (int k=0; k<=width; ++k) {
                int i=width==first ? k : e-k, j=e-i;
                int need=0;
                if (i>=0 && i<=first && j>=0 && j<=second) {
                    int total_parity=(p+other[0])%2;
                    need=39-total_parity-other[e-k]-rectangle_cost[e][i];
                }
                for (int v=std::max(0,need); v<256; ++v) passes[p][k][v]|=bit;
            }
        }
        Groups groups;
        unsigned retained=0;
        for (State inv=0; inv<child.graph.total; ++inv) {
            const auto& tests=passes[child.radius[0][inv]%2];
            Mask possible=tests[5][child.radius[5][inv]];
            for (int j=4; j>=0 && possible; --j) possible &= tests[j][child.radius[j][inv]];
            if (!possible) continue;
            State s=child.graph.inverse(inv);
            for (int j=6; j<=width && possible; ++j) possible &= tests[j][child.radius[width-j][s]];
            if (!possible) continue;
            insert(groups,child,s,child.raw(s),false);
            ++retained;
        }
        require(retained==(width==first ? 101119u : 488800u) &&
                groups.size()==(width==first ? 783u : 3692u),"Incorrect candidate profile totals");
        return groups;
    }
};

void verify(const Checks& charts, const Prices& prices) {
    auto uniform=terminal_prices(prices,first);
    for (int e=0; e<n; ++e) for (int p=0; p<2; ++p)
        if (std::min(e,n-e)<4) require(uniform[p][e]<=38-p,"Incomplete endpoint offset");
    auto reds=charts.candidates(charts.ten,prices[second]);
    auto blues=charts.candidates(charts.eleven,prices[first]);
    const std::array<int,7> even{0,0,0,78,120,12,140619};
    const std::array<int,7> odd{8,281,241,135935,328157,280307,109443935};
    for (int e=4; e<=10; ++e) {
        std::array<int,2> initial{}, after_chart{};
        for (const auto& [u,left] : reds) {
            bool needed=false;
            for (const auto& row : prices[second])
                if (!charts.direct(u,row,e,38-(u[0]+row[0])%2)) { needed=true; break; }
            if (!needed) continue;
            for (const auto& [v,right] : blues) {
                int p=(u[0]+v[0])%2;
                if (charts.direct(u,v,e,38-p)) continue;
                for (const auto& red : left) for (const auto& blue : right) {
                    Board x{};
                    for (int k=0; k<first; ++k) x[k]=(red.order[k]+e)%n;
                    for (int k=0; k<second; ++k) x[k+first]=(blue.order[k]+first+e)%n;
                    ++initial[p];
                    if (charts.alternative(x,38-p) || charts.alternative(inverse_board(x),38-p)) continue;
                    ++after_chart[p];
                    require(p==1 && charts.nine.one_turn(x),"Uncovered balanced interval pair");
                }
            }
        }
        require(initial[0]==even[e-4] && initial[1]==odd[e-4] && after_chart[0]==0 &&
                after_chart[1]==(e==10 ? 34 : 0),"Incorrect balanced cut counts");
        std::cout<<"offset "<<e<<"  first cut "<<initial[0]<<" "<<initial[1]
                 <<"  second cut "<<after_chart[0]<<" "<<after_chart[1]<<"  uncovered 0"<<std::endl;
    }
}
} // namespace balanced

#ifndef WRAPPED4_BALANCED_LIBRARY
int main(int argc, char** argv) {
    if (argc!=3) throw std::invalid_argument("Pass the profile text and twelve-site table directory");
    auto prices=read_profiles(argv[1]);
    balanced::Checks charts(prices,argv[2]);
    balanced::verify(charts,prices);
    return 0;
}
#endif
