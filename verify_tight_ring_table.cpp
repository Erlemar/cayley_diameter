// Exact wrapped four-turn BFS split by the positions of the lower half of the labels.
// Report fixed-site-free maximizing charts with one or two relative through-sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Order = std::array<int, 12>;

int ordinal(const Order& p, int size) {
    unsigned used = 0;
    int id = 0;
    for (int i = 0; i < size; ++i) {
        unsigned bit = 1u << p[i];
        id = id * (size-i) + p[i] - __builtin_popcount(used & (bit-1));
        used |= bit;
    }
    return id;
}

// A generator permutes the lower labels among their new sites in an order
// depending only on the old site mask. The same holds for the upper labels.
struct Reorders {
    int size, count;
    std::vector<std::vector<uint16_t>> apply;

    explicit Reorders(int k) : size(k) {
        Order p{};
        std::iota(p.begin(), p.begin()+k, 0);
        std::vector<Order> orders;
        do { orders.push_back(p); } while (std::next_permutation(p.begin(), p.begin()+k));
        count = static_cast<int>(orders.size());
        apply.resize(count, std::vector<uint16_t>(count));
        for (int r = 0; r < count; ++r) {
            for (int i = 0; i < count; ++i) {
                Order q{};
                for (int j = 0; j < k; ++j) q[j] = orders[i][orders[r][j]];
                apply[r][i] = ordinal(q, k);
            }
        }
    }
};

struct Step { int base, low, high; };
struct Peak {
    uint64_t charts = 0;
    int distance = -1;
    Order witness{};
};

struct Circle {
    int n, k, block;
    Reorders lo, hi;
    std::vector<int> masks, mask_id;
    std::vector<std::vector<Step>> steps;
    std::vector<uint8_t> distance;
    std::map<std::pair<int,int>, Peak> results;

    explicit Circle(int size) : n(size), k(n/2), lo(k), hi(n-k), mask_id(1<<n,-1) {
        block = lo.count * hi.count;
        for (int m = 0; m < (1<<n); ++m) {
            if (__builtin_popcount(static_cast<unsigned>(m)) != k) continue;
            mask_id[m] = static_cast<int>(masks.size());
            masks.push_back(m);
        }
        steps.resize(masks.size());
        for (int mask : masks) {
            Order labels{};
            int low = 0, high = k;
            for (int i = 0; i < n; ++i) labels[i] = ((mask>>i)&1) ? low++ : high++;
            for (int i = 0; i < n; ++i) for (int shift : {1,3}) {
                Order q = labels;
                for (int t = 0; t < 4; ++t)
                    q[(i+t)%n] = labels[(i+(t+shift)%4)%n];
                steps[mask_id[mask]].push_back(decompose(q));
            }
        }
        distance.resize(block*masks.size(), 255);
    }

    Step decompose(const Order& p) const {
        int mask = 0, nlo = 0, nhi = 0;
        Order a{}, b{};
        for (int i = 0; i < n; ++i) {
            if (p[i] < k) {
                a[nlo++] = p[i];
                mask |= 1<<i;
            } else {
                b[nhi++] = p[i]-k;
            }
        }
        return {mask_id[mask]*block, ordinal(a,k), ordinal(b,n-k)};
    }

    int id(const Order& p) const {
        Step cell = decompose(p);
        return cell.base + cell.low*hi.count + cell.high;
    }

    void bfs() {
        Order identity{};
        std::iota(identity.begin(), identity.begin()+n, 0);
        distance[id(identity)] = 0;
        size_t seen = 1, frontier = 1;
        std::vector<int> active(hi.count);
        int depth = 0;
        while (seen < distance.size()) {
            const bool backwards = frontier*4 > distance.size()-seen;
            size_t added = 0;
            for (size_t m = 0; m < masks.size(); ++m) for (int low = 0; low < lo.count; ++low) {
                uint8_t* source = &distance[m*block+low*hi.count];
                int count = 0;
                int target = backwards ? 255 : depth;
                for (int h = 0; h < hi.count; ++h) if (source[h] == target) active[count++] = h;
                for (const Step& s : steps[m]) {
                    if (!count) break;
                    uint8_t* dest = &distance[s.base+lo.apply[s.low][low]*hi.count];
                    const auto& reorder = hi.apply[s.high];
                    if (backwards) {
                        int left = 0;
                        for (int i = 0; i < count; ++i) {
                            int h = active[i];
                            if (dest[reorder[h]] == depth) { source[h] = depth+1; ++added; }
                            else active[left++] = h;
                        }
                        count = left;
                    } else {
                        for (int i = 0; i < count; ++i) {
                            uint8_t& d = dest[reorder[active[i]]];
                            if (d == 255) { d = depth+1; ++added; }
                        }
                    }
                }
            }
            if (!added) throw std::runtime_error("Disconnected four-turn Cayley graph");
            frontier = added;
            seen += added;
            ++depth;
        }
        std::cout << "BFS " << n << " labeled boards " << seen << " diameter " << depth << std::endl;
    }

    void charts(Order& v, int i = 0, int used = 0, int up = 0, int down = 0, int b = 0) {
        if (up+down > (n%2 ? 1 : 2)) return;
        if (i == n) {
            int u = up+down;
            if (u == 0) return;
            if (2*b-n != up-down) throw std::runtime_error("Width identity");
            Order p{};
            for (int j = 0; j < n; ++j) p[j] = (v[j]+b)%n;
            int d = distance[id(p)];
            Peak& peak = results[{u,b}];
            ++peak.charts;
            if (d > peak.distance) { peak.distance = d; peak.witness = p; }
            return;
        }
        unsigned free = ((1u<<n)-1) & ~(static_cast<unsigned>(used) | (1u<<i));
        bool incoming_up = (used >> i) & 1;
        while (free) {
            unsigned bit = free & -free;
            int y = __builtin_ctz(bit);
            free ^= bit;
            v[i] = y;
            charts(v, i+1, used|bit, up+(incoming_up && y>i), down+(!incoming_up && y<i), b+(y>i));
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Supply circle sizes from 5 to 12.\n"; return 2; }
    for (int arg = 1; arg < argc; ++arg) {
        int n = std::stoi(argv[arg]);
        if (n < 5 || n > 12) throw std::invalid_argument("Circle size outside 5..12");
        Circle circle(n);
        circle.bfs();
        Order v{};
        circle.charts(v);
        for (const auto& [group, peak] : circle.results) {
            auto [u,b] = group;
            std::cout << n << ' ' << b << ' ' << u << ' ' << peak.charts << ' '
                      << 3*peak.distance-b*(n-b) << ' ' << peak.distance << ' ';
            for (int i = 0; i < n; ++i) std::cout << (i ? "," : "") << peak.witness[i];
            std::cout << std::endl;
        }
    }
}
