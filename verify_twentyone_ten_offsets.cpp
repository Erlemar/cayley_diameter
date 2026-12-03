// Offset-specific maxima on ten and eleven sites of the 21-circle.
#define WRAPPED4_OFFSET_LIBRARY
#include "verify_twentyone_offset_bounds.cpp"

namespace ten_offsets {
constexpr int width=10;
constexpr std::array<int,9> even{34,34,34,34,36,36,36,36,36};
constexpr std::array<int,9> odd{35,35,35,35,35,35,35,37,37};
int limit(int e,int sign) { return sign ? odd[e] : even[e]; }

void add_proved_terminals(balanced::Checks& checks, const Prices& prices) {
    // Use the earlier nine-plus-twelve offset theorem and the uniform ten-plus-eleven theorem.
    for (int side=0; side<2; ++side) {
        auto table=terminal_prices(prices,9+side);
        const auto& gather=side ? checks.gathering : checks.nine.gather;
        for (int e=0; e<n; ++e) for (int p=0; p<2; ++p) {
            int s=std::min(e,n-e);
            table[p][e]=std::min(table[p][e],side==0 && s<9 ? offsets::budget(s,p) : 38-p);
        }
        for (int p=0; p<2; ++p) for (int m : gather.masks) for (int t=0; t<n; ++t) {
            int d=gather.distance[rotate_right(m,t)];
            auto& price=checks.uniform[p][side][m];
            price=std::min<int>(price,d+table[(p+d)%2][(n-t)%n]);
        }
    }
}

Groups candidates(const balanced::Checks& checks,const Child& child,const std::vector<Row>& other,int e) {
    using Mask=std::uint64_t;
    require(other.size()<=64,"Too many maximal profiles");
    std::array<std::array<std::array<Mask,256>,12>,2> tests{};
    int w=child.graph.n;
    for (size_t j=0; j<other.size(); ++j) for (int sign=0; sign<2; ++sign) {
        int p=(sign+other[j][0])%2;
        for (int k=0; k<=e; ++k) {
            int i=w==width ? k : e-k;
            int need=limit(e,p)+1-other[j][e-k]-checks.rectangle_cost[e][i];
            for (int v=std::max(0,need); v<256; ++v) tests[sign][k][v]|=Mask(1)<<j;
        }
    }
    Groups groups;
    for (State inv=0; inv<child.graph.total; ++inv) {
        const auto& table=tests[child.radius[0][inv]%2];
        Mask live=table[0][child.radius[0][inv]];
        for (int k=1; k<=std::min(w/2,e) && live; ++k) live&=table[k][child.radius[k][inv]];
        if (!live) continue;
        State state=child.graph.inverse(inv);
        for (int k=w/2+1; k<=e && live; ++k) live&=table[k][child.radius[w-k][state]];
        if (live) insert(groups,child,state,child.raw(state),false);
    }
    return groups;
}

void verify(balanced::Checks& checks, const Prices& prices, Witnesses& bank, int first, int last) {
    add_proved_terminals(checks,prices);
    const std::array<unsigned,9> expected_even{0,3075740,873184,21707,2384,47388,40366,14365529,189882511};
    const std::array<unsigned,9> expected_odd{0,94472,18420,106,218107,3830522,4769962,135935,328157};
    for (int e=first; e<=last; ++e) {
        auto reds=candidates(checks,checks.ten,prices[11],e);
        auto blues=candidates(checks,checks.eleven,prices[10],e);
        std::array<std::uint64_t,2> initial{};
        int post_chart=0, post_one=0, post_two=0;
        for (const auto& [u,left] : reds) for (const auto& [v,right] : blues) {
            int p=(u[0]+v[0])%2, cap=limit(e,p);
            if (checks.direct(u,v,e,cap)) continue;
            initial[p]+=std::uint64_t(left.size())*right.size();
            for (const auto& a : left) for (const auto& b : right) {
                Board x{};
                for (int i=0; i<10; ++i) x[i]=(a.order[i]+e)%n;
                for (int i=0; i<11; ++i) x[i+10]=(b.order[i]+10+e)%n;
                if (offsets::try_chart(checks,x,cap)) continue;
                ++post_chart;
                if (offsets::one_extra(checks,x,cap)) continue;
                ++post_one;
                if (offsets::two_extra(checks,x,cap)) continue;
                ++post_two;
                require(e==8 && cap==36,"Unexpected residual class");
                replay(bank,{State(e),a.id,b.id},x);
            }
        }
        std::cout<<"offset "<<e<<"  direct "<<initial[0]<<' '<<initial[1]<<"  alternative "<<post_chart
                 <<"  one turn "<<post_one<<"  two turns "<<post_two<<std::endl;
        require(initial[0]==expected_even[e] && initial[1]==expected_odd[e] &&
                post_chart==(e==6 ? 21 : (e==8 ? 1696 : 0)) && post_one==(e==8 ? 43 : 0) &&
                post_two==(e==8 ? 12 : 0),"Incorrect ten-site census");
    }
    if (last==8) require(bank.empty(),"Unused ten-site words");
}
} // namespace ten_offsets

int main(int argc,char** argv) {
    if (argc!=4 && argc!=6) throw std::invalid_argument("Pass the profile text, distance directory and word bank, optionally first and last offsets");
    int first=argc==6 ? std::stoi(argv[4]) : 0;
    int last=argc==6 ? std::stoi(argv[5]) : 8;
    require(0<=first && first<=last && last<=8,"Invalid range");
    auto prices=read_profiles(argv[1]);
    auto bank=read_words(argv[3],36,12);
    balanced::Checks checks(prices,argv[2]);
    ten_offsets::verify(checks,prices,bank,first,last);
}
