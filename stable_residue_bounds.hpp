// Conditional excesses for stable placements in order of removing labels at the right end.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace wrapped4_stable {
struct Batch {
    int size;
    int excess;
};

struct ResidueBounds {
    std::array<int,8> powers{1};
    std::array<std::vector<int>,8> values;

    explicit ResidueBounds(const std::string& file) {
        std::ifstream input(file);
        for (int k=1;k<=7;++k) {
            powers[k]=3*powers[k-1];
            values[k].resize(powers[k]);
            for (int code=0;code<powers[k];++code) {
                int& v=values[k][code];
                int sum=0;
                for (int x=code;x;x/=3) sum+=x%3;
                if (!(input>>v) || v<0 || v>(k==7?16:14) || (v-2*sum)%6!=0)
                    throw std::runtime_error("invalid stable residue bound");
            }
        }
        std::string extra;
        if (input>>extra) throw std::runtime_error("extra stable residue entries");
    }

    std::vector<Batch> plan(const std::vector<int>& source,const std::vector<int>& wanted) const {
        int n=source.size(), total=wanted.size();
        std::vector<int> position(n),residue;
        for (int i=0;i<n;++i) position[source[i]]=i;
        std::vector<bool> removed(n);
        for (auto it=wanted.rbegin();it!=wanted.rend();++it) {
            int i=position[*it], after=0;
            for (int j=i+1;j<n;++j) after+=!removed[j];
            residue.push_back(after%3);
            removed[i]=true;
        }
        std::vector<std::int64_t> cost(total+1,std::numeric_limits<std::int64_t>::max());
        std::vector<Batch> last(total+1);
        cost[0]=0;
        for (int end=1;end<=total;++end) {
            int code=0;
            for (int k=1;k<=std::min(7,end);++k) {
                code+=residue[end-k]*powers[k-1];
                int excess=values[k][code];
                if (cost[end-k]+excess<cost[end]) {
                    cost[end]=cost[end-k]+excess;
                    last[end]={k,excess};
                }
            }
        }
        std::vector<Batch> batches;
        for (int end=total;end;end-=last[end].size) batches.push_back(last[end]);
        std::reverse(batches.begin(),batches.end());
        return batches;
    }
};
} // namespace wrapped4_stable
