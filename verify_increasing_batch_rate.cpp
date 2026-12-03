// Three-phase stable gathering with increasing subwords of up to eight requests.
// Inputs are the two-guard run-neighbors table from verify_stable_placement_paths
// and the output of wrapped4_increasing_batches.py.
#define WRAPPED4_STABLE_RATE_LIBRARY
#include "verify_stable_plateau_rate.cpp"

namespace {
using Increasing = std::array<std::vector<int>,width+1>;
using RunRow = std::array<std::array<int,width>,16>;
using Runs = std::array<std::vector<RunRow>,width>;

Runs read_runs(const wrapped4_stable::OrderRules& rules, const char* path) {
    std::ifstream stream(path);
    Runs table;
    for (int k=1; k<width; ++k) {
        table[k].resize(rules.powers[k]);
        for (int r=0; r<rules.powers[k]; ++r) for (int key=0; key<16; ++key) {
            int sum=0;
            for (int t=r; t; t/=3) sum+=t%3;
            for (int run=0; run<k; ++run) {
                int size,code,mask,tail,price;
                if (!(stream>>size>>code>>mask>>tail>>price) || size!=k || code!=r
                    || mask!=key || tail!=run || price<0 || price>rules.costs[k][r][key/4]
                    || (price && (price-2*sum)%6))
                    throw std::runtime_error("invalid run-conditioned price");
                table[k][r][key][run]=price;
            }
        }
    }
    std::string extra;
    if (stream>>extra) throw std::runtime_error("unexpected run-conditioned record");
    return table;
}

Increasing read_increasing(const wrapped4_stable::OrderRules& rules, const char* path) {
    std::ifstream stream(path);
    Increasing table;
    for (int k=1; k<=width; ++k) {
        for (int r=0; r<rules.powers[k]; ++r) {
            int size, code, price, sum=0;
            for (int t=r; t; t/=3) sum+=t%3;
            if (!(stream>>size>>code>>price) || size!=k || code!=r || price<0
                || (price-2*sum)%6) throw std::runtime_error("invalid increasing batch price");
            table[k].push_back(price);
        }
    }
    std::string extra;
    if (stream>>extra) throw std::runtime_error("unexpected increasing batch record");
    return table;
}

void verify_increasing_rate(const wrapped4_stable::OrderRules& rules,
                            const Runs& runs, const Increasing& increasing,
                            bool count_descending) {
    const int marked_descent=2*width-1;
    const int types=marked_descent+int(count_descending);
    const int kinds=count_descending ? 4 : 3;
    const int last_length=count_descending ? 48 : 42;
    const int suffixes=rules.powers[width-1];
    std::vector<std::array<std::array<History,width>,16>> prices(3*suffixes);
    for (int word=0; word<3*suffixes; ++word) for (int phase=0; phase<3; ++phase) {
        int t=word, code=0;
        for (int k=1; k<=width; ++k) {
            code+=((t%3+phase)%3)*rules.powers[k-1];
            t/=3;
            int slot=(phase+1)*width-k;
            for (int before=0; before<kinds; ++before) for (int last=0; last<kinds; ++last) {
                int order=2*(before==1 || before==2)+(last==1 || last==2);
                int claims=2*(before>=2)+(last>=2);
                for (int tail=0; tail<width; ++tail) {
                    int v=k<width ? runs[k][code][4*order+claims][std::min(tail,k-1)]
                                  : rules.costs[k][code][order];
                    if (tail+1>=k) v=std::min(v,increasing[k][code]);
                    prices[word][kinds*before+last][tail][slot]=v;
                }
            }
        }
    }
    History initial{};
    for (int phase=0; phase<3; ++phase) std::fill_n(initial.begin()+phase*width,width-1,1000);
    Groups layer(types*suffixes), earlier(types*suffixes);
    layer[0].push_back(initial);
    int intercept=0;
    for (int size=1; size<=last_length; ++size) {
        Groups next(types*suffixes);
        for (int g=0; g<int(layer.size()); ++g) {
            if (layer[g].empty()) continue;
            int suffix=g/types, state=g%types;
            int last_kind=state==marked_descent ? 3 : (state ? 2-state%2 : 0);
            for (int digit=0; digit<3; ++digit) for (int kind=0; kind<kinds; ++kind) {
                if (size==1 && kind!=0) continue;
                if (kind==2 && digit!=suffix%3) continue;
                if (kind==3 && digit!=(suffix%3+2)%3) continue;
                bool increasing_pair=kind==1 || kind==2;
                int previous_run=last_kind==3 ? 0 : (state+1)/2;
                int run=increasing_pair ? std::min(previous_run+1,width-1) : 0;
                int next_state=kind==3 ? marked_descent : (increasing_pair ? 2*(run-1)+kind : 0);
                int word=3*suffix+digit;
                auto& destination=next[types*(word%suffixes)+next_state];
                const auto& price=prices[word][kinds*last_kind+kind][run];
                int reward=increasing_pair && digit==suffix%3 ? 2+(kind==2) : int(kind==3);
                for (const auto& old:layer[g]) {
                    History h{};
                    for (int phase=0; phase<3; ++phase) {
                        int start=phase*width, best=10000;
                        for (int j=start; j<start+width; ++j)
                            best=std::min(best,old[j]+2*price[j]);
                        std::copy_n(old.begin()+start+1,width-1,h.begin()+start);
                        h[start+width-1]=best;
                    }
                    for (int j=0; j<width; ++j) h[j]+=reward;
                    retain(destination,h,3);
                }
            }
        }
        layer.swap(next);
        for (const auto& group:layer) for (const auto& h:group) {
            int score=h[width-1]+h[2*width-1]+h[3*width-1];
            intercept=std::max(intercept,score-6*size);
        }
        if (size<20 || size%2) continue;
        auto candidates=normalize(layer,3,6*size);
        bool enlarged=false;
        for (std::size_t g=0; g<earlier.size(); ++g) for (const auto& h:candidates[g]) {
            auto& group=earlier[g];
            if (std::any_of(group.begin(),group.end(),
                            [&](const History& a){return dominates(a,h,3);})) continue;
            enlarged=true;
            retain(group,h,3);
        }
        if (size<last_length && !enlarged) throw std::runtime_error("unexpected early closure");
        if (size==last_length && enlarged) throw std::runtime_error("final checkpoint was not covered");
    }
    std::size_t count=0;
    for (const auto& group:earlier) count+=group.size();
    if (intercept!=(count_descending ? 37 : 36) || count!=(count_descending ? 1583604 : 803559))
        throw std::runtime_error("certificate counts differ");
    std::cout<<count<<" normalized histories, intercept "<<intercept
             <<". All length-"<<last_length<<" histories were covered at even lengths 20 through "
             <<last_length-2<<".\n";
}
}

int main(int argc, char** argv) {
    bool descending=argc==4 && std::string(argv[3])=="descending";
    if (argc!=3 && !descending) {
        std::cerr<<"Usage: verify_increasing_batch_rate TWO_GUARD_RUN_NEIGHBORS INCREASING [descending]\n";
        return 2;
    }
    wrapped4_stable::ResidueBounds base("stable_residue_bounds.txt");
    wrapped4_stable::OrderRules rules(base,"stable_order_rules.txt");
    auto runs=read_runs(rules,argv[1]);
    verify_increasing_rate(rules,runs,read_increasing(rules,argv[2]),descending);
}
