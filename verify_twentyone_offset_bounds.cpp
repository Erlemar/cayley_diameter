// Certify the offset-by-offset nine-plus-twelve upper bounds. Run after the two interval verifiers.
#define WRAPPED4_BALANCED_LIBRARY
#include "verify_twentyone_balanced_intervals.cpp"

namespace offsets {
constexpr std::array<int,9> even{34,34,34,34,36,36,36,36,36};
constexpr std::array<int,9> odd{35,35,35,35,35,35,35,37,37};

bool covered_before(int e, int parity) {
    return parity==1 && (e<2 || e>=7);
}
int budget(int e, int parity) { return parity ? odd[e] : even[e]; }

Groups select(const balanced::Checks& checks, const Prices& prices, int begin, int end) {
    using Mask=std::uint64_t;
    std::array<std::array<std::array<Mask,256>,b+1>,2> accepts{};
    int index=0;
    for (int e=begin; e<=end; ++e) for (const auto& u : prices[a]) {
        require(index<64,"Too many offset tests");
        Mask bit=Mask(1)<<index++;
        for (int parity=0; parity<2; ++parity) {
            int p=(u[0]+parity)%2;
            if (covered_before(e,p)) continue;
            for (int j=0; j<=end; ++j) {
                int i=e-j;
                int need=i<0 ? 0 : budget(e,p)+1-u[i]-checks.nine.crossing[e][i];
                for (int t=std::max(0,need); t<256; ++t) accepts[parity][j][t]|=bit;
            }
        }
    }
    Groups groups;
    const auto& child=checks.nine.right;
    for (State inv=0; inv<child.graph.total; ++inv) {
        const auto& test=accepts[child.radius[0][inv]%2];
        Mask bits=test[0][child.radius[0][inv]];
        for (int j=1; j<=std::min(6,end) && bits; ++j) bits &= test[j][child.radius[j][inv]];
        if (!bits) continue;
        State s=child.graph.inverse(inv);
        for (int j=7; j<=end && bits; ++j) bits &= test[j][child.radius[b-j][s]];
        if (bits) insert(groups,child,s,child.raw(s),false);
    }
    return groups;
}

bool try_chart(const balanced::Checks& checks, const Board& x, int limit) {
    return checks.alternative(x,limit) || checks.alternative(inverse_board(x),limit);
}
bool one_extra(const balanced::Checks& checks, const Board& x, int limit) {
    for (const Board& y : {x,inverse_board(x)}) for (int at=0; at<n; ++at)
        for (int shift : {1,3}) if (try_chart(checks,move(y,at,shift),limit-1)) return true;
    return false;
}
Board site_or_rank_turn(const Board& x, int at, int kind) {
    if (kind<2) return move(x,at,kind==0 ? 1 : 3);
    Board next=x;
    for (auto& rank : next) {
        int k=(rank+n-at)%n;
        if (k<4) rank=(at+(k+(kind==2 ? 1 : 3))%4)%n;
    }
    return next;
}
bool two_extra(const balanced::Checks& checks, const Board& x, int limit) {
    for (int at=0; at<n; ++at) for (int g=0; g<4; ++g) {
        Board first=site_or_rank_turn(x,at,g);
        for (int next=0; next<n; ++next) for (int h=0; h<4; ++h)
            if (try_chart(checks,site_or_rank_turn(first,next,h),limit-2)) return true;
    }
    return false;
}

void verify(const balanced::Checks& checks, const Prices& prices, Witnesses& bank) {
    const auto original=terminal_prices(prices,a);
    require(original[1][0]<=35 && original[1][1]<=35,"Original small offset bound failed");
    const std::array<int,9> first_even{88,9,2529,712314,9,2054,195059,66835,21343872};
    const std::array<int,9> first_odd{0,0,8,10837,2408,205805,33759361,0,0};
    const std::array<int,9> after_nine{0,0,0,2,0,0,707,0,27515};
    const std::array<int,9> after_one{0,0,0,0,0,0,5,0,22};
    Groups left;
    for (State s=0; s<checks.nine.left.graph.total; ++s)
        insert(left,checks.nine.left,s,checks.nine.left.small_profiles[s],true);
    for (auto [begin,end] : {std::pair<int,int>{0,4},{5,7},{8,8}}) {
        auto right=select(checks,prices,begin,end);
        for (int e=begin; e<=end; ++e) {
            std::array<int,2> initial{};
            int nine_failed=0, charts_failed=0, one_failed=0, two_failed=0;
            for (const auto& [u,reds] : left) {
                bool needed=false;
                for (const auto& ub : prices[b]) {
                    int p=(u[0]+ub[0])%2;
                    if (!covered_before(e,p) && !checks.nine.direct(u,ub,e,budget(e,p))) { needed=true; break; }
                }
                if (!needed) continue;
                for (const auto& [v,blues] : right) {
                    int p=(u[0]+v[0])%2, limit=budget(e,p);
                    if (covered_before(e,p) || checks.nine.direct(u,v,e,limit)) continue;
                    for (const auto& red : reds) for (const auto& blue : blues) {
                        Board x{};
                        for (int k=0; k<a; ++k) x[k]=(red.order[k]+e)%n;
                        for (int k=0; k<b; ++k) x[k+a]=(blue.order[k]+a+e)%n;
                        ++initial[p];
                        if (checks.nine.either_direction(x,limit)) continue;
                        ++nine_failed;
                        if (try_chart(checks,x,limit)) continue;
                        ++charts_failed;
                        if (one_extra(checks,x,limit)) continue;
                        ++one_failed;
                        if (two_extra(checks,x,limit)) continue;
                        ++two_failed;
                        require(limit==36,"Incorrect cost for physical word");
                        replay(bank,{State(e),red.id,blue.id},x);
                    }
                }
            }
            require(initial[0]==first_even[e] && initial[1]==first_odd[e] && nine_failed==after_nine[e]
                    && one_failed==after_one[e] && two_failed==(e==8 ? 3 : 0),"Offset census mismatch");
            std::cout<<"offset "<<e<<"  first "<<initial[0]<<" "<<initial[1]
                     <<"  nine-site "<<nine_failed<<"  both widths "<<charts_failed
                     <<"  one turn "<<one_failed<<"  two turns "<<two_failed<<"  uncovered 0"<<std::endl;
        }
    }
    require(bank.empty(),"Unused offset words");
}

void verify_mask_counts(const balanced::Checks& checks, const Prices& prices) {
    auto previous=terminal_prices(prices,a), fresh=previous;
    for (int e=0; e<n; ++e) for (int p=0; p<2; ++p) {
        int s=std::min(e,n-e);
        fresh[p][e]=std::min(fresh[p][e],s<9 ? budget(s,p) : 38-p);
    }
    std::array<std::array<int,2>,2> counts{};
    for (int m : checks.nine.gather.masks) {
        int before[2]{255,255}, after[2]{255,255};
        for (int t=0; t<n; ++t) {
            int d=checks.nine.gather.distance[rotate_right(m,t)], e=(n-t)%n;
            for (int p=0; p<2; ++p) {
                before[p]=std::min(before[p],d+previous[(p+d)%2][e]);
                after[p]=std::min(after[p],d+fresh[(p+d)%2][e]);
            }
        }
        for (int p=0; p<2; ++p) {
            counts[p][0]+=before[p]>38+p;
            counts[p][1]+=after[p]>38+p;
        }
    }
    for (int p=0; p<2; ++p)
        std::cout<<"Nine-label masks beyond "<<38+p<<": "<<counts[p][0]<<" -> "<<counts[p][1]<<std::endl;
}
} // namespace offsets

#ifndef WRAPPED4_OFFSET_LIBRARY
int main(int argc, char** argv) {
    if (argc!=4) throw std::invalid_argument("Pass the profile text, twelve-site table directory, and offset word bank");
    auto prices=read_profiles(argv[1]);
    auto bank=read_words(argv[3],36);
    balanced::Checks charts(prices,argv[2]);
    offsets::verify(charts,prices,bank);
    offsets::verify_mask_counts(charts,prices);
    return 0;
}
#endif
