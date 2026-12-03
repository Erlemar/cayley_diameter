#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <vector>

struct PacketRoot {
    std::size_t id;
    int cost;
};
struct PacketRoutes {
    std::vector<std::uint8_t> cost;
    std::vector<std::int8_t> back;
};

// A state is an occupied-site mask and an order on its marked sites.
// Every edge permutes these orders bijectively, including repeated colors.
template<class Geometry>
PacketRoutes search_packet_layers(const Geometry& g, int orders, const std::vector<PacketRoot>& roots,
                                  int threads, bool verbose = true, bool keep_back = true) {
    using Front = std::vector<std::vector<std::uint16_t>>;
    const int nmask = int(g.masks.size()), chunks = (orders+63)/64;
    const std::size_t layouts = std::size_t(nmask)*orders;
    PacketRoutes result{std::vector<std::uint8_t>(layouts,255), std::vector<std::int8_t>(keep_back?layouts:0,0)};
    auto& cost = result.cost;
    auto& back = result.back;
    std::vector<std::vector<PacketRoot>> seeds(64);
    for(auto root:roots) {
        if(root.cost<0 || root.cost>=int(seeds.size())) throw std::logic_error("Invalid packet root");
        if(root.cost<cost.at(root.id)) {
            cost[root.id]=root.cost;
            seeds[root.cost].push_back(root);
        }
    }
    Front previous(nmask),next(nmask);
    std::vector<std::uint64_t> bits(std::size_t(chunks)*nmask,0);
    std::vector<int> reached(nmask,0);
    std::uint64_t total=0;
    for(int level=0;level<64;level++){
        for(auto [id,c]:seeds[level])if(cost[id]==level)next[id/orders].push_back(id%orders);
        if(level){
            std::atomic<int> cursor{0};
            std::vector<std::thread> jobs;
            for(int z=0;z<threads;++z)jobs.emplace_back([&]{
                for(;;){
                    int start=cursor.fetch_add(24);if(start>=nmask)break;
                    for(int h=start;h<std::min(start+24,nmask);++h){
                        const auto& edges=g.edges[h];auto& list=next[h];
                        int work=0;for(const auto& e:edges)work+=int(previous[e.other].size());
                        if(!work || reached[h]==orders)continue;
                        const std::size_t base=std::size_t(h)*orders;
                        if(work>5*(orders-reached[h])){
                            for(int r=0;r<orders;r++)if(cost[base+r]>level){
                                for(const auto& e:edges){
                                    int v=g.maps[e.product].to[r];
                                    if(!(bits[std::size_t(e.other)*chunks+v/64]&(std::uint64_t(1)<<(v%64))))continue;
                                    cost[base+r]=level;if(keep_back)back[base+r]=e.move;list.push_back(r);break;
                                }
                            }
                        }else{
                            for(const auto& e:edges){
                                const auto& from=g.maps[e.product].from;
                                for(int v:previous[e.other]){
                                    int r=from[v];if(cost[base+r]<=level)continue;
                                    cost[base+r]=level;if(keep_back)back[base+r]=e.move;list.push_back(r);
                                }
                            }
                        }
                    }
                }
            });
            for(auto& t:jobs)t.join();
        }
        std::uint64_t count=0;std::fill(bits.begin(),bits.end(),0);
        for(int h=0;h<nmask;++h){
            count+=next[h].size();reached[h]+=int(next[h].size());
            for(int v:next[h])bits[std::size_t(h)*chunks+v/64]|=std::uint64_t(1)<<(v%64);
            previous[h].clear();
        }
        previous.swap(next);total+=count;
        if (verbose) std::cout<<"Level "<<level<<" new "<<count<<" total "<<total<<std::endl;
        if(total==layouts)break;
    }
    if(total!=layouts)throw std::logic_error("Incomplete placement cover");
    return result;
}
