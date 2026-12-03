// Verify the worst band cost and equality of every maximal history after one period.
#include "stable_order_rules.hpp"
#include <array>

namespace {
using History=std::array<int,8>;
using States=std::vector<std::vector<History>>;

bool dominates(const History& upper,const History& lower) {
    for (std::size_t i=0;i<upper.size();++i) if (upper[i]<lower[i]) return false;
    return true;
}
void keep_maximal(std::vector<History>& group,const History& next) {
    for (const auto& old:group) if (dominates(old,next)) return;
    group.erase(std::remove_if(group.begin(),group.end(),
            [&](const History& old){return dominates(next,old);}),group.end());
    group.push_back(next);
}
int expected(int s) {
    constexpr int initial[]{0,14,14,14,14,14,14,16,26,28,28,28,28,
                            30,32,38,40,42,42,42,44,46,50,52,54,56};
    constexpr int period[]{56,58,60,62,64,66,68,70,70};
    return s<26 ? initial[s] : period[(s-26)%9]+16*((s-26)/9);
}
}

int main(int argc,char** argv) {
    if (argc!=3) {
        std::cerr<<"Usage: verify_order_rate RESIDUE_TABLE ORDER_RULES\n";
        return 2;
    }
    wrapped4_stable::ResidueBounds prior(argv[1]);
    wrapped4_stable::OrderRules rates(prior,argv[2]);
    if (rates.width!=8) throw std::runtime_error("expected at most eight labels per batch");
    const int suffixes=rates.powers[7];
    States states(2*suffixes),checkpoint;
    states[0].push_back({10000,10000,10000,10000,10000,10000,10000,0});
    for (int length=1;length<=47;++length) {
        States next(2*suffixes);
        for (int suffix=0;suffix<suffixes;++suffix) for (int bit=0;bit<2;++bit) {
            const auto& group=states[2*suffix+bit];
            if (group.empty()) continue;
            for (int r=0;r<3;++r) for (int new_bit=0;new_bit<2;++new_bit) {
                const int word=3*suffix+r, mask=2*bit+new_bit;
                auto& destination=next[2*(word%suffixes)+new_bit];
                History price{};
                for (int k=1;k<=8;++k) price[8-k]=rates.costs[k][word%rates.powers[k]][mask];
                for (const auto& old:group) {
                    History v;
                    std::copy(old.begin()+1,old.end(),v.begin());
                    v.back()=10000;
                    for (int j=0;j<8;++j) v.back()=std::min(v.back(),old[j]+price[j]);
                    keep_maximal(destination,v);
                }
            }
        }
        states=std::move(next);
        int maximum=0;
        for (auto& group:states) {
            std::sort(group.begin(),group.end());
            for (const auto& v:group) maximum=std::max(maximum,v.back());
        }
        if (maximum!=expected(length)) throw std::runtime_error("wrong band bound");
        if (length==38) {
            checkpoint=states;
            for (auto& group:checkpoint) for (auto& v:group) for (int& x:v) x+=16;
        }
    }
    if (checkpoint!=states) throw std::runtime_error("period failed");
    std::size_t count=0;
    for (const auto& group:states) count+=group.size();
    std::cout<<"Verified lengths 38 and 47, increment 16, "<<states.size()
             <<" suffix states and "<<count<<" maximal histories\n";
}
