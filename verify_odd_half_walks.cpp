// Count labeled permutations that pass every translated half-interval test.
#define WRAPPED4_SHORT_INTERVAL_LIBRARY
#include "verify_short_interval_extensions.cpp"
#include <atomic>
#include <cstdint>
#include <numeric>
#include <thread>

namespace odd_half {
using Count = std::int64_t;
using Wide = unsigned __int128;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
int bits(int value) { return __builtin_popcount(unsigned(value)); }
int rotate(int value, int k, int n) {
    return (value >> k) | ((value & ((1 << k) - 1)) << (n - k));
}
int sign_of(const std::vector<int>& list) {
    int sign = 1;
    for (std::size_t j = 0; j < list.size(); ++j)
        for (std::size_t i = 0; i < j; ++i) if (list[i] > list[j]) sign = -sign;
    return sign;
}
std::string decimal(Wide value) {
    if (!value) return "0";
    std::string result;
    while (value) {
        result.push_back(char('0' + value % 10));
        value /= 10;
    }
    std::reverse(result.begin(), result.end());
    return result;
}

struct Step { int next, sign, omitted; };
struct Graph {
    int n, h, full;
    std::vector<int> masks, index;
    std::vector<std::vector<Step>> forward, backward;
    std::size_t edge_count = 0;

    Graph(int size, const std::vector<unsigned char>& price, int budget)
        : n(size), h(n/2), full((1<<n)-1), index(full+1,-1) {
        for (int m = 0; m <= full; ++m) if (bits(m) == h && (price.empty() || price[m] > budget)) {
            index[m] = int(masks.size());
            masks.push_back(m);
        }
        forward.resize(masks.size());
        backward.resize(masks.size());
        for (int i = 0; i < int(masks.size()); ++i) {
            int m = masks[i];
            for (int absent = full ^ m; absent; absent &= absent-1) {
                int e = absent & -absent;
                int v = rotate(full ^ m ^ e, h, n), j = index[v];
                if (j < 0) continue;
                std::vector<int> sites;
                for (int k = 0; k < n; ++k) if (m & (1<<k)) sites.push_back(k);
                for (int k = 0; k < n; ++k) if (v & (1<<k)) sites.push_back((h+k)%n);
                sites.push_back(__builtin_ctz(unsigned(e)));
                int sign = sign_of(sites);
                forward[i].push_back({j,sign,e});
                backward[j].push_back({i,sign,e});
                ++edge_count;
            }
        }
    }
};

struct Paths { Count all = 0, signed_sum = 0; };
struct Layer {
    std::vector<Paths> paths;
    std::vector<int> active;
    explicit Layer(int count) : paths(count) {}
    void clear() {
        for (int i : active) paths[i] = {};
        active.clear();
    }
    void grow(const std::vector<std::vector<Step>>& steps, Layer& dest) const {
        dest.clear();
        for (int i : active) {
            auto p = paths[i];
            for (const auto& step : steps[i]) {
                auto& q = dest.paths[step.next];
                if (!q.all) dest.active.push_back(step.next);
                q.all += p.all;
                q.signed_sum += step.sign * p.signed_sum;
            }
        }
    }
};
struct Totals { Wide even = 0, odd = 0; };
Totals count_graph(const Graph& g, int threads) {
    std::atomic<int> next{0};
    std::vector<Totals> subtotals(threads);
    auto worker = [&](int id) {
        int k = int(g.masks.size());
        std::array<Layer,3> pool{Layer(k),Layer(k),Layer(k)};
        for (;;) {
            int root = next.fetch_add(1);
            if (root >= k) break;
            Layer *left = &pool[0], *right = &pool[1], *spare = &pool[2];
            for (auto* layer : {left,right}) {
                layer->clear();
                layer->active.push_back(root);
                layer->paths[root] = {1,1};
            }
            for (int t = 0; t < g.h; ++t) {
                left->grow(g.forward,*spare);
                std::swap(left,spare);
                right->grow(g.backward,*spare);
                std::swap(right,spare);
            }
            right->grow(g.backward,*spare);
            std::swap(right,spare);
            Count all = 0, signed_sum = 0;
            for (int j : left->active) {
                auto a = left->paths[j], b = right->paths[j];
                all += a.all * b.all;
                signed_sum += a.signed_sum * b.signed_sum;
            }
            require(all >= std::abs(signed_sum) && (all-signed_sum)%2 == 0, "Invalid parity trace");
            subtotals[id].even += (all+signed_sum)/2;
            subtotals[id].odd += (all-signed_sum)/2;
        }
    };
    std::vector<std::thread> team;
    for (int i = 1; i < threads; ++i) team.emplace_back(worker,i);
    worker(0);
    for (auto& t : team) t.join();
    Totals sum;
    for (auto v : subtotals) { sum.even += v.even; sum.odd += v.odd; }
    return sum;
}

// Independent verification with actual labeled permutations and a
// non-symmetric set of permitted masks. This checks both directed traces.
void check_small(int n) {
    int h = n/2, full = (1<<n)-1;
    std::vector<unsigned char> allowed(full+1);
    for (int m = 0; m <= full; ++m)
        allowed[m] = ((std::uint32_t(m+1)*2654435761u)>>28) != 0;
    Graph g(n,allowed,0);
    auto total = count_graph(g,1);
    std::vector<int> pos(n);
    std::iota(pos.begin(),pos.end(),0);
    Totals direct;
    do {
        bool pass = true;
        for (int i = 0; i < n && pass; ++i) {
            int m = 0;
            for (int k = 0; k < h; ++k) m |= 1 << pos[(i+k)%n];
            pass = allowed[rotate(m,i,n)];
        }
        if (pass) {
            if (sign_of(pos) == 1) ++direct.even;
            else ++direct.odd;
        }
    } while (std::next_permutation(pos.begin(),pos.end()));
    require(total.even == direct.even && total.odd == direct.odd, "Direct labeled check failed");
    std::cout << "Size " << n << " filtered even " << decimal(total.even)
              << " odd " << decimal(total.odd) << std::endl;
}
}

#ifndef WRAPPED4_HALF_WALK_LIBRARY
int main(int argc, char** argv) {
    using namespace odd_half;
    if (argc == 2 && std::string(argv[1]) == "--small") {
        for (int n : {3,5,7,9}) check_small(n);
        for (int n : {3,5,7,9,11}) {
            Graph g(n,{},0);
            auto sum = count_graph(g,1);
            Count fac = 1;
            for (int j = 2; j <= n; ++j) fac *= j;
            require(sum.even == Wide(fac/2) && sum.odd == Wide(fac/2), "Full-group count failed");
        }
        std::cout << "All unrestricted traces through eleven sites match n!/2 per sign." << std::endl;
        return 0;
    }
    if (argc != 3 || std::string(argv[1]) != "--21") {
        std::cerr << "Use --small or --21 workers\n";
        return 2;
    }
    int threads = std::stoi(argv[2]);
    require(1 <= threads && threads <= 64, "Worker count out of range");
    auto prices = short_intervals::after_four_crossings();
    Graph g(21,prices[1][1],39);
    std::cout << "Ten-site masks " << g.masks.size() << " directed transitions " << g.edge_count << std::endl;
    auto sum = count_graph(g,threads);
    std::cout << "All translated odd mask tests at 39: even permutations " << decimal(sum.even)
              << " odd permutations " << decimal(sum.odd) << std::endl;
    require(g.masks.size()==22765 && g.edge_count==142332 &&
            sum.even==326517714682406ULL && sum.odd==326517714682883ULL, "Unexpected 21-site trace");
}
#endif
