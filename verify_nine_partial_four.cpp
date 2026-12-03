// Independent wrapped four-turn BFS and partial-placement radii at nine sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
constexpr int n=9, total=362880;
using Board=std::array<std::uint8_t,n>;
using Parities=std::array<int,2>;

int rank_order(const Board& x) {
    int rank=0, unused=(1<<n)-1;
    for (int i=0; i<n; ++i) {
        int bit=1<<x[i];
        rank=rank*(n-i)+__builtin_popcount(unsigned(unused & (bit-1)));
        unused^=bit;
    }
    return rank;
}
}

int main() {
    Board identity;
    std::iota(identity.begin(),identity.end(),0);
    std::vector<Board> boards;
    Board x=identity;
    do { boards.push_back(x); } while (std::next_permutation(x.begin(),x.end()));
    std::vector<int> distance(total,-1), queue{0};
    distance[0]=0;
    for (std::size_t h=0; h<queue.size(); ++h) {
        int v=queue[h];
        for (int start=0; start<n; ++start) for (int step : {1,3}) {
            Board y=boards[v];
            for (int i=0; i<4; ++i) y[(start+i)%n]=boards[v][(start+(i+step)%4)%n];
            int w=rank_order(y);
            if (distance[w]<0) {
                distance[w]=distance[v]+1;
                queue.push_back(w);
            }
        }
    }
    if (queue.size()!=total) throw std::runtime_error("Incomplete physical BFS");
    std::array<Parities,4> smallest;
    smallest.fill({99,99});
    std::array<int,4> count{};
    for (int mask=0; mask<(1<<n); ++mask) {
        int k=__builtin_popcount(unsigned(mask));
        if (k>3) continue;
        int slots=1;
        std::vector<int> fixed;
        for (int i=0; i<n; ++i) if (mask & (1<<i)) { fixed.push_back(i); slots*=n; }
        std::vector<Parities> radius(slots,{-1,-1});
        for (int v=0; v<total; ++v) {
            int code=0, d=distance[v];
            for (int i : fixed) code=n*code+boards[v][i];
            radius[code][d%2]=std::max(radius[code][d%2],d);
        }
        for (const auto& row : radius) if (row[0]>=0) {
            if (row[1]<0) throw std::runtime_error("Missing parity");
            ++count[k];
            for (int p : {0,1}) smallest[k][p]=std::min(smallest[k][p],row[p]);
        }
    }
    for (int k=0; k<=3; ++k)
        std::cout<<k<<" prescribed, "<<count[k]<<" fibers, even/odd minima "
                 <<smallest[k][0]<<'/'<<smallest[k][1]<<'\n';
    if (smallest[3]!=Parities{6,5} || count[3]!=42336)
        throw std::runtime_error("Incorrect six-free physical minimax");
}
