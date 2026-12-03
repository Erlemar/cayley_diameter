// Exact twelve-site words for a consecutive batch of stable requests.
// The caller includes verify_stable_depth_bounds.cpp in library mode first.
#pragma once
#include "two_cut_census.hpp"
#include <array>
#include <cstdint>
#include <fstream>
#include <unordered_map>

class BoundedGatherPrices {
    const wrapped4_depth::DepthPrices& prices;
    Census line{12};
    std::vector<unsigned char> distance;
    std::array<std::unordered_map<std::uint64_t,unsigned char>,13> cache;

public:
    BoundedGatherPrices(const wrapped4_depth::DepthPrices& p,const char* line_table)
        : prices(p), distance(line.total) {
        std::ifstream input(line_table,std::ios::binary);
        if (!input.read(reinterpret_cast<char*>(distance.data()),distance.size()) || input.peek()!=EOF)
            throw std::runtime_error("Incomplete twelve-site line table");
    }

    int batch(const int* depths,int k) {
        std::uint64_t key=0;
        int span=0, area=0, guards=2, residues=0, comparisons=0;
        for (int i=0;i<k;++i) {
            int d=depths[i];
            if (d<0 || d>=32) throw std::runtime_error("Depth outside finite alphabet");
            key=32*key+d;
            span=std::max(span,i+1+d);
            area+=d;
            guards=std::min(guards,d);
            if (k<=8) {
                residues=3*residues+d%3;
                if (i) comparisons=2*comparisons+(depths[i-1]<=d);
            }
        }
        if (k>8 && span>12) return 250;
        auto& entries=cache.at(k);
        auto found=entries.find(key);
        if (found!=entries.end()) return found->second;
        std::uint64_t free=(std::uint64_t{1}<<span)-1;
        std::array<int,48> requested{};
        for (int i=0;i<k;++i) {
            auto choices=free;
            for (int j=0;j<depths[i];++j) choices&=choices-1;
            requested[i]=__builtin_ctzll(choices);
            free^=std::uint64_t{1}<<requested[i];
        }
        int best=250;
        if (k<=8) {
            int claims=0;
            for (int i=0;i<std::min(2,k-1);++i)
                if (std::abs(requested[k-i-1]-requested[k-i-2])==1) claims|=1<<i;
            best=prices.concrete(k,residues,comparisons,guards,claims);
        }
        if (span<=12) {
            int j=k;
            for (;free;free&=free-1) requested[j++]=__builtin_ctzll(free);
            for (int padding=0;padding<=12-span;++padding) {
                Order p(12);
                std::iota(p.begin(),p.end(),0);
                for (int i=0;i<span;++i) p[padding+i]=padding+requested[i];
                best=std::min(best,3*int(distance[line.encode(p)])-area);
            }
        }
        if (best<0 || best%2) throw std::runtime_error("Invalid physical gathering excess");
        entries.emplace(key,best);
        return best;
    }

    int extend(const int* depths,const int* previous,int end) {
        int best=250;
        for (int k=1;k<=std::min(12,end);++k)
            best=std::min(best,previous[end-k]+batch(depths+end-k,k));
        return best;
    }
};
