// Stable batch allowances conditioned on the last two relative-order comparisons.
#pragma once
#include "stable_residue_bounds.hpp"
#include "two_cut_census.hpp"
#include <functional>
#include <sstream>
#include <unordered_map>

namespace wrapped4_stable {
struct OrderRule {
    std::string residues;
    int code;
    int mask;
    int excess;
};

struct OrderRules {
    const ResidueBounds& original;
    std::array<int,10> powers{1};
    std::vector<OrderRule> records;
    std::array<std::vector<std::array<int,4>>,10> costs;
    int width=7;
    static constexpr int unavailable=1000;

    OrderRules(const ResidueBounds& original,const std::string& filename):original(original) {
        for (int k=1;k<=9;++k) {
            powers[k]=3*powers[k-1];
            costs[k].resize(powers[k]);
            for (int code=0;code<powers[k];++code)
                costs[k][code].fill(k<=7 ? original.values[k][code] : unavailable);
        }
        std::ifstream input(filename);
        if (!input) throw std::runtime_error("missing order-rule table");
        std::string line;
        while (std::getline(input,line)) {
            if (line.empty() || line.front()=='#') continue;
            std::istringstream row(line);
            OrderRule rule{};
            std::string extra;
            if (!(row>>rule.residues>>rule.mask>>rule.excess) || (row>>extra))
                throw std::runtime_error("invalid order-rule record");
            int k=rule.residues.size(),sum=0;
            if (k<3 || k>9 || rule.mask< -1 || rule.mask>3 || rule.excess<0)
                throw std::runtime_error("invalid order-rule parameters");
            for (char c:rule.residues) {
                if (c<'0' || c>'2') throw std::runtime_error("invalid ternary digit");
                rule.code=3*rule.code+(c-'0');
                sum+=c-'0';
            }
            if ((rule.excess-2*sum)%6!=0) throw std::runtime_error("wrong order-rule parity");
            for (int mask=0;mask<4;++mask) if (rule.mask<0 || rule.mask==mask) {
                auto& value=costs[k][rule.code][mask];
                value=std::min(value,rule.excess);
            }
            width=std::max(width,k);
            records.push_back(rule);
        }
    }
};

// A split retains the given number of smaller marked ranks for the second batch.
struct BatchTree {
    int excess;
    int split;
};
struct OrderedPlacements {
    using Test=std::function<bool(const Order&,int)>;
    const OrderRules& rules;
    Test direct;
    std::unordered_map<std::uint64_t,BatchTree> memo;

    OrderedPlacements(const OrderRules& rules,Test test):rules(rules),direct(std::move(test)) {}

    static std::pair<Order,Order> split_order(const Order& order,int small) {
        Order high,low;
        for (int v:order) {
            if (v<small) low.push_back(v);
            else high.push_back(v-small);
        }
        return {high,low};
    }
    static int last_mask(const Order& order) {
        std::array<int,3> position{};
        for (int i=0;i<int(order.size());++i)
            if (order[i]<3) position[order[i]]=i;
        return 2*(position[2]>position[1])+(position[1]>position[0]);
    }
    static Order terminal_order(const Order& order,int code) {
        const int k=order.size();
        std::array<int,9> residue{},gaps{};
        for (int i=0;i<k;++i) { residue[i]=code%3;code/=3; }
        int following=0,size=k;
        for (int i=k-1;i>=0;--i) {
            int smaller=0;
            for (int j=i+1;j<k;++j) smaller+=order[j]<order[i];
            int suffix=(residue[order[i]]-smaller+3*k)%3;
            gaps[i]=(suffix-following+3)%3;
            following=suffix;
            size+=gaps[i];
        }
        Order result;
        int blank=0;
        for (int i=0;i<k;++i) {
            result.push_back(size-k+order[i]);
            for (int j=0;j<gaps[i];++j) result.push_back(blank++);
        }
        return result;
    }
    BatchTree certify(const Order& order,int code) {
        int k=order.size();
        std::uint64_t key=(std::uint64_t(k)<<56) |
                          (std::uint64_t(rank_order(order))<<20) | std::uint64_t(code);
        auto found=memo.find(key);
        if (found!=memo.end()) return found->second;
        BatchTree best{k<=7 ? rules.original.values[k][code] : OrderRules::unavailable,0};
        for (int small=1;small<k;++small) {
            auto [high,low]=split_order(order,small);
            int radix=rules.powers[small];
            int cost=certify(high,code/radix).excess+certify(low,code%radix).excess;
            if (cost<best.excess) best={cost,small};
        }
        if (best.excess>=6) {
            auto q=terminal_order(order,code);
            for (int trial=best.excess-6;trial>=0;trial-=6) {
                if (!direct(q,trial)) break;
                best={trial,0};
            }
        }
        memo.emplace(key,best);
        return best;
    }
    void expand(const Order& order,int code,std::vector<Batch>& leaves) {
        auto proof=certify(order,code);
        if (!proof.split) {
            leaves.push_back({int(order.size()),proof.excess});
            return;
        }
        auto [high,low]=split_order(order,proof.split);
        auto radix=rules.powers[proof.split];
        expand(high,code/radix,leaves);
        expand(low,code%radix,leaves);
    }
    void verify() {
        std::uint64_t checked=0;
        for (const auto& rule:rules.records) {
            Order order(rule.residues.size());
            std::iota(order.begin(),order.end(),0);
            do {
                if (rule.mask>=0 && rule.mask!=last_mask(order)) continue;
                if (certify(order,rule.code).excess>rule.excess)
                    throw std::runtime_error("unproved stable rule for "+rule.residues);
                ++checked;
            } while (std::next_permutation(order.begin(),order.end()));
            memo.clear();
        }
        std::cout<<"Certified "<<rules.records.size()<<" rules on "<<checked<<" marked orders\n";
    }
    std::vector<Batch> plan(const Order& source,const Order& wanted) {
        const int n=source.size(),total=wanted.size();
        std::vector<int> position(n),places,residue;
        for (int i=0;i<n;++i) position[source[i]]=i;
        std::vector<bool> removed(n);
        for (auto it=wanted.rbegin();it!=wanted.rend();++it) {
            int p=position[*it],after=0;
            for (int j=p+1;j<n;++j) after+=!removed[j];
            residue.push_back(after%3);
            places.push_back(p);
            removed[p]=true;
        }
        std::vector<std::int64_t> cost(total+1,std::numeric_limits<std::int64_t>::max());
        std::vector<Batch> last(total+1);
        cost[0]=0;
        for (int end=1;end<=total;++end) {
            int code=0,mask=0;
            if (end>=3) mask=2*(places[end-3]>places[end-2])+(places[end-2]>places[end-1]);
            for (int k=1;k<=std::min(end,rules.width);++k) {
                code+=residue[end-k]*rules.powers[k-1];
                int v=rules.costs[k][code][mask];
                if (v!=OrderRules::unavailable && cost[end-k]+v<cost[end]) {
                    cost[end]=cost[end-k]+v;
                    last[end]={k,v};
                }
            }
        }
        std::vector<int> ends;
        for (int end=total;end;end-=last[end].size) ends.push_back(end);
        std::reverse(ends.begin(),ends.end());
        std::vector<Batch> leaves;
        for (int end:ends) {
            int k=last[end].size,code=0;
            for (int i=end-k;i<end;++i) code=3*code+residue[i];
            if (k<=7 && rules.original.values[k][code]==last[end].excess) {
                leaves.push_back(last[end]);
                continue;
            }
            Order order(k);
            std::iota(order.begin(),order.end(),0);
            std::sort(order.begin(),order.end(),[&](int i,int j) {
                return places[end-1-i]<places[end-1-j];
            });
            if (certify(order,code).excess>last[end].excess)
                throw std::runtime_error("ordered batch failed");
            expand(order,code,leaves);
        }
        return leaves;
    }
};
} // namespace wrapped4_stable
