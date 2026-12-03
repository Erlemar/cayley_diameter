// For a normalized ten-site image set, retain all destination rotations passing its signed physical graph.
#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "twentyone_signed_window_screen.hpp"

struct TargetPhaseMasks {
    static constexpr int n=21,full=(1<<n)-1;
    std::array<std::unique_ptr<SignedWindowScreen>,2> graph;
    std::array<std::vector<int>,2> direct,inverse;
    static int rotate(int mask,int shift) {
        int s=(n+shift)%n;
        return int((std::uint64_t(mask)<<s)&full)|(mask>>(n-s));
    }
    TargetPhaseMasks(const std::string& path,bool even_only=false) {
        for (int sign=0;sign<=(even_only?0:1);++sign) {
            graph[sign]=std::make_unique<SignedWindowScreen>(path,38-sign);
            direct[sign].assign(1<<n,0);
            inverse[sign].assign(1<<n,0);
            for (const auto& v:graph[sign]->g.nodes) for (int t=0;t<n;++t) {
                int m=rotate(v.mask,-t);
                direct[sign][m]|=1<<t;
                inverse[sign][m]|=1<<((n-t)%n);
            }
        }
    }
};
