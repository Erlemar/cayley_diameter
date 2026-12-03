#pragma once
#include "twenty_projection.hpp"
namespace twenty {
constexpr int full_orders=40320;
constexpr std::size_t full_layouts=5079110400ULL;
struct FullMap {std::array<std::uint16_t,full_orders> to,from;};
struct ExactEight {
    const Geometry& geom;
    const std::vector<int>& masks;
    const std::vector<std::vector<Edge>>& edges;
    std::vector<FullMap> maps;
    std::vector<Eight> permutations;
    std::array<std::uint16_t,full_orders> inverse_order;
    explicit ExactEight(const Geometry& g):geom(g),masks(g.masks),edges(g.edges) {
        if(masks.size()*full_orders!=full_layouts)throw std::logic_error("Wrong ordered size");
        Eight p;std::iota(p.begin(),p.end(),0);
        do {
            Eight inv;for(int j=0;j<k;++j)inv[p[j]]=j;
            inverse_order[permutations.size()]=rank8(inv);permutations.push_back(p);
        }while(std::next_permutation(p.begin(),p.end()));
        maps.resize(g.reorder.size());
        for(std::size_t i=0;i<maps.size();++i){
            for(int r=0;r<full_orders;++r){
                for(int j=0;j<k;++j)p[j]=permutations[r][g.reorder[i][j]];
                int s=rank8(p);maps[i].to[r]=s;maps[i].from[s]=r;
            }
        }
    }
    std::size_t identify(const Eight& t)const{
        int bits=0;for(int x:t)bits|=1<<x;
        return std::size_t(geom.mask_id[bits])*full_orders+inverse_order[rank8(t)];
    }
    Eight positions(std::size_t id)const{
        Eight t;const auto& row=permutations[id%full_orders];const auto& sites=geom.sites[id/full_orders];
        for(int j=0;j<k;++j)t[row[j]]=sites[j];
        return t;
    }
    std::vector<PacketRoot> roots(const Transfers& transfers,int b)const{
        std::vector<PacketRoot> result;
        for(int sign:{1,-1}){
            if(!b&&sign<0)continue;int d=b*sign;
            for(int r=0;r<full_orders;++r){
                Eight t;for(int j=0;j<k;++j)t[permutations[r][j]]=mod(d+j);
                result.push_back({identify(t),transfers.plan[6+d][r].cost});
            }
        }
        return result;
    }
};
}
