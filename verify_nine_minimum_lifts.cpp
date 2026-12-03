// Compare physical distance with the best four-turn distance among adjacent minima.
// Build with c++ -O3 -std=c++17 and run without arguments.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
constexpr int n = 9, count = 362880;
using Window = std::array<std::int8_t, n>;

struct Hash {
    std::size_t operator()(const Window& w) const {
        std::uint64_t value = 1469598103934665603ULL;
        for (auto entry : w) value = (value ^ std::uint8_t(entry))*1099511628211ULL;
        return value;
    }
};
int residue(int value) { return (value % n+n) % n; }
int evaluate(const Window& w, int site) {
    const int r = residue(site);
    return w[r]+site-r;
}
// Equality after shifting both domain and range by the same number of sites.
Window recut(const Window& w, int cut) {
    Window result;
    for (int i=0; i<n; ++i) result[i] = evaluate(w, i+cut)-cut;
    return result;
}
Window turn(const Window& w, int start, int shift) {
    Window next = w;
    for (int j=0; j<4; ++j) {
        const int site = start+j;
        next[site%n] = evaluate(w, start+(j+shift)%4) - (site-site%n);
    }
    return next;
}
int rank(const Window& p) {
    int result=0, remaining=(1<<n)-1;
    for (int i=0; i<n-1; ++i) {
        const int bit = 1<<p[i];
        result = (n-i)*result + __builtin_popcount(unsigned(remaining & (bit-1)));
        remaining ^= bit;
    }
    return result;
}
struct Half {
    Window lift, projection, offset;
    int length;
    bool representative;
};
std::vector<Half> halves(const Window& identity) {
    std::unordered_set<Window, Hash> seen{identity};
    std::vector<Window> layer{identity};
    std::vector<Half> result;
    constexpr int sizes[]{1,18,261,3429,37449};
    for (int d=0; d<=4; ++d) {
        if (int(layer.size())!=sizes[d]) throw std::runtime_error("affine layer count");
        std::vector<Window> next;
        for (const auto& w : layer) {
            Half h{w, {}, {}, d, true};
            for (int i=0; i<n; ++i) {
                h.projection[i]=residue(w[i]);
                h.offset[i]=w[i]-h.projection[i];
                if (recut(w, i)<w) h.representative=false;
            }
            result.push_back(h);
            if (d<4) for (int start=0; start<n; ++start) for (int shift : {1,3}) {
                auto z = turn(w,start,shift);
                if (seen.insert(z).second) next.push_back(z);
            }
        }
        layer.swap(next);
    }
    return result;
}
std::vector<int> orbit_representatives(Window p) {
    std::vector<int> representative(count);
    do {
        int best=rank(p);
        for (int cut=1; cut<n; ++cut) {
            Window z=recut(p,cut);
            for (auto& v:z) v=residue(v);
            best=std::min(best,rank(z));
        }
        representative[rank(p)]=best;
    } while (std::next_permutation(p.begin(),p.end()));
    return representative;
}
std::vector<int> physical_bfs(const Window& identity) {
    std::vector<int> distances(count,-1);
    std::vector<Window> queue{identity};
    distances[0]=0;
    for (std::size_t head=0; head<queue.size(); ++head) {
        const Window p=queue[head];
        int d=distances[rank(p)];
        for (int start=0; start<n; ++start) for (int shift : {1,3}) {
            Window z=p;
            for (int j=0; j<4; ++j) z[(start+j)%n]=p[(start+(j+shift)%4)%n];
            int r=rank(z);
            if (distances[r]>=0) continue;
            distances[r]=d+1;
            queue.push_back(z);
        }
    }
    if (queue.size()!=count) throw std::runtime_error("incomplete physical search");
    return distances;
}
} // namespace

int main() {
    Window identity;
    std::iota(identity.begin(),identity.end(),0);
    const auto words=halves(identity);
    const auto orbit=orbit_representatives(identity);
    const auto physical=physical_bfs(identity);
    std::vector<int> best(count,9);
    for (const auto& a:words) if (a.representative) for (const auto& b:words) {
        Window projection;
        int low=100, high=-100;
        for (int i=0; i<n; ++i) {
            const int r=b.projection[i];
            int displacement=a.lift[r]+b.offset[i]-i;
            low=std::min(low,displacement);
            high=std::max(high,displacement);
            projection[i]=a.projection[r];
        }
        if (high-low<=n) {
            int& value=best[orbit[rank(projection)]];
            value=std::min(value,a.length+b.length);
        }
    }
    std::array<int,10> hist{};
    int strict=0;
    for (int p=0; p<count; ++p) {
        int d=best[orbit[p]];
        if (d<physical[p]) throw std::runtime_error("physical lower bound");
        ++hist[d];
        strict+=d>physical[p];
    }
    constexpr std::array<int,10> expected{1,18,261,3123,27087,115551,152025,62748,2066,0};
    if (hist!=expected || strict!=12903) throw std::runtime_error("minimum-lift counts");
    for (int d=0; d<=8; ++d) std::cout<<d<<" "<<hist[d]<<"\n";
    std::cout<<"All "<<count<<" have a minimum lift within eight; "<<strict
             <<" have a strictly shorter physical geodesic.\n";
}
