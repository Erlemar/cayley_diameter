// Joint two-part distances on ten sites, with a literal word for each sample quota.
#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <map>

int main(int argc,char** argv) {
    if(argc!=3) {
        std::cerr<<"Usage: verify_ten_block_products histogram.tsv sample-words.txt\n";
        return 2;
    }
    Census graph(10);
    graph.check_representation();
    std::array<std::vector<unsigned char>,5> distance;
    for(int j=0;j<5;++j) distance[j]=graph.explore(3+j);
    std::map<std::array<int,5>,std::uint64_t> counts;
    std::ofstream census(argv[1]),samples(argv[2]);
    if(!census || !samples) return 2;
    unsigned sample_count=0;
    for(State v=0;v<graph.total;++v) {
        std::array<int,5> cost;
        for(int j=0;j<5;++j) cost[j]=distance[j][v];
        ++counts[cost];
        if(v%157!=33 || sample_count==8 || cost[0]>7 || cost[1]>8 || cost[2]>9 ||
           cost[3]>8 || cost[4]>7) continue;
        // Distances are indexed by the inverse of the ordinary interval order.
        auto order=graph.decode(graph.inverse(v));
        for(int j=0;j<5;++j) {
            auto word=graph.recover(order,[&](State x){return distance[j][x];});
            if(word.first.size()+word.second.size()!=std::size_t(cost[j])) return 1;
            for(int x:order) samples<<char('0'+x);
            samples<<' '<<3+j<<" |";
            for(int g:word.first) samples<<' '<<g;
            samples<<" |";
            for(int g:word.second) samples<<' '<<g;
            samples<<'\n';
        }
        ++sample_count;
    }
    if(sample_count!=8) return 1;
    for(const auto& [cost,count]:counts) {
        for(int d:cost) census<<d<<' ';
        census<<count<<'\n';
    }
    return !census || !samples;
}
