#pragma once

#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <map>

namespace eighteen {
constexpr int size = 18, marked = 6, child = 12;
constexpr int prefix_codes = 1889568, layout_codes = size*prefix_codes;
constexpr int layouts = 13366080;
using Byte = std::uint8_t;
using Six = std::array<Byte, marked>;
using Circle = std::array<Byte, size>;
using Ordinary = std::array<Byte, child>;
constexpr std::array<int,7> child_max{23,20,18,16,14,13,13};

inline int wrap(int v, int n=size) { return (v%n+n)%n; }
inline int key(const Six& t) {
    int z=0;
    for (int v : t) z=size*z+v;
    return z;
}
inline int relative(int v,int seam) { return v>=seam ? v-seam : v+size-seam; }
inline void turn(Circle& p,int move) {
    int i=std::abs(move)-1;
    std::array<int,4> sites{i,(i+1)%size,(i+2)%size,(i+3)%size};
    auto first=p[sites[0]],last=p[sites[3]];
    if(move>0) {
        for(int j=0;j<3;++j)p[sites[j]]=p[sites[j+1]];
        p[sites[3]]=first;
    } else {
        for(int j=3;j>0;--j)p[sites[j]]=p[sites[j-1]];
        p[sites[0]]=last;
    }
}
inline int translate(int move,int seam) {
    return (move>0 ? 1 : -1)*(1+wrap(std::abs(move)-1+seam));
}
inline Byte image_of_site(int v,int move) {
    int start=std::abs(move)-1, j=relative(v,start);
    return j>=4 ? v : (start+(j+(move>0 ? 3 : 1))%4)%size;
}

struct Route {
    // rank[v] is the index of label v in the gathered target complement.
    Circle rank{};
    std::int8_t shift=0, back=0;
    Byte cost=255;
};
static_assert(sizeof(Route)==21);

class Geometries {
public:
    SmallOrders orders{marked};
    std::vector<int> masks, mask_index=std::vector<int>(1<<size,-1);
    std::vector<std::int32_t> by_key=std::vector<std::int32_t>(layout_codes,-1);
    std::vector<Six> positions;

    Geometries() {
        positions.reserve(layouts);
        for(int mask=0;mask<(1<<size);++mask) {
            if(__builtin_popcount(unsigned(mask))!=marked) continue;
            mask_index[mask]=int(masks.size());
            masks.push_back(mask);
            Six sites{};
            int used=0;
            for(int i=0;i<size;++i)if(mask&(1<<i))sites[used++]=i;
            for(const auto& order:orders.orders) {
                Six t;
                for(int i=0;i<marked;++i)t[order[i]]=sites[i];
                by_key[key(t)]=std::int32_t(positions.size());
                positions.push_back(t);
            }
        }
        if(positions.size()!=layouts)throw std::logic_error("Incomplete geometry catalogue");
    }
};

inline Order transfer_action(int shift,const Order& order,int pad) {
    Order g(child);
    std::iota(g.begin(),g.end(),0);
    if(shift>=0) {
        for(int j=0;j<shift;++j)g[pad+j]=pad+marked+j;
        for(int j=0;j<marked;++j)g[pad+shift+j]=pad+order[j];
    } else {
        for(int j=0;j<marked;++j)g[pad+j]=pad-shift+order[j];
        for(int j=0;j<-shift;++j)g[pad+marked+j]=pad+j;
    }
    return g;
}
inline std::pair<int,int> best_transfer(const Census& graph,const Byte* linear,
                                        int shift,const Order& order) {
    std::pair<int,int> best{100,0};
    for(int pad=0;pad+marked+std::abs(shift)<=child;++pad)
        best=std::min(best,{int(linear[graph.encode(transfer_action(shift,order,pad))]),pad});
    return best;
}
inline std::string route_file(const std::string& dir,int offset) {
    return dir+"/w4_eighteen_routes_"+std::to_string(offset)+".bin";
}

inline void build_routes(const Geometries& geom,const Census& graph,const Byte* linear,
                         int offset,const std::string& directory) {
    struct Edge {int base, map, move;};
    std::vector<std::vector<Edge>> edges;
    std::map<Order,int> known;
    std::vector<std::array<std::uint16_t,720>> products;
    for(int mask:geom.masks) {
        Six old{};
        int count=0;
        for(int i=0;i<size;++i)if(mask&(1<<i))old[count++]=i;
        edges.emplace_back();
        for(int i=0;i<size;++i)for(int sign:{1,-1}) {
            int move=sign*(i+1),next_mask=0;
            Six sites;
            for(int j=0;j<marked;++j) {
                sites[j]=image_of_site(old[j],move);
                next_mask|=1<<sites[j];
            }
            Order a{0,1,2,3,4,5};
            std::sort(a.begin(),a.end(),[&](int u,int v){return sites[u]<sites[v];});
            if(next_mask==mask && std::is_sorted(a.begin(),a.end()))continue;
            auto [it,inserted]=known.emplace(a,int(products.size()));
            if(inserted) {
                products.emplace_back();
                for(int r=0;r<720;++r) {
                    Order next;
                    for(int j:a)next.push_back(geom.orders.orders[r][j]);
                    products.back()[r]=rank_order(next);
                }
            }
            edges.back().push_back({geom.mask_index[next_mask]*720,it->second,move});
        }
    }
    std::vector<Route> routes(layouts);
    std::array<std::vector<int>,64> bucket;
    for(int d=-offset;d<=offset;++d)if(std::abs(d)==offset) {
        for(const auto& order:geom.orders.orders) {
            auto [cost,pad]=best_transfer(graph,linear,d,order);
            Six t;
            for(int j=0;j<marked;++j)t[order[j]]=wrap(d+j);
            int id=geom.by_key[key(t)];
            if(cost>=routes[id].cost)continue;
            Route& r=routes[id];
            r.cost=cost; r.shift=d; r.back=0; r.rank.fill(255);
            for(int j=0;j<child;++j)r.rank[wrap(d+marked+j)]=j;
            bucket[cost].push_back(id);
        }
    }
    for(int level=0;level+1<int(bucket.size());++level) {
        for(int id:bucket[level]) {
            const Route& r=routes[id];
            if(r.cost!=level)continue;
            int order=id%720;
            for(const Edge& e:edges[id/720]) {
                int next=e.base+products[e.map][order];
                Route& s=routes[next];
                if(s.cost<=level+1)continue;
                s.cost=level+1;s.shift=r.shift;s.back=-e.move;s.rank=r.rank;
                // Rotate the label indices in the inverse target list forward with the marks.
                turn(s.rank,e.move);
                bucket[level+1].push_back(next);
            }
        }
        std::vector<int>().swap(bucket[level]);
    }
    int maximum=0;
    for(int i=0;i<layouts;++i) {
        const auto& r=routes[i];
        if(r.cost==255)throw std::logic_error("Incomplete weighted projection");
        maximum=std::max(maximum,int(r.cost));
        for(int v:geom.positions[i])if(r.rank[v]!=255)
            throw std::logic_error("Gathered target contains a marked ordinary label");
    }
    std::ofstream out(route_file(directory,offset),std::ios::binary);
    out.write(reinterpret_cast<const char*>(routes.data()),routes.size()*sizeof(Route));
    out.close();
    if(!out)throw std::runtime_error("Could not write route table");
    std::cout<<"Built "<<layouts<<" ordered routes for offset "<<offset<<", maximum cost "<<maximum<<std::endl;
}
}
