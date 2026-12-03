#pragma once
#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <functional>
#include <sstream>
#include <unordered_map>

// Finite charts for direct sums of orders of width at most four.
// A price is three times the word length minus the area of the offset rectangle.
namespace four_grid {
using Code = std::uint64_t;
using Price = std::array<short, 33>;
constexpr short infinity = 30000;
inline Order identity(int n) {
    Order result(n);
    std::iota(result.begin(), result.end(), 0);
    return result;
}
inline Order inverse(const Order& word) {
    Order result(word.size());
    for (int i = 0; i < int(word.size()); ++i) result[word[i]] = i;
    return result;
}
inline Code hex_order(const Order& word) {
    Code result = 0;
    for (int x : word) result = 16 * result + x;
    return result;
}
inline int parity(const Order& word) {
    int result = 0;
    for (int i = 0; i < int(word.size()); ++i)
        for (int j = 0; j < i; ++j) result ^= word[j] > word[i];
    return result;
}
inline int toll(int a, int b) {
    if (!a || !b) return 0;
    if (a == 1 && b == 1) return 14;
    return 2 * (a*b % 3) + 6 * (std::min(a, b) == 1 && a*b % 3 != 0);
}
inline Price empty_price() {
    Price p;
    p.fill(infinity);
    return p;
}
inline std::vector<Order> permutations(int n) {
    std::vector<Order> result;
    Order x = identity(n);
    do { result.push_back(x); } while (std::next_permutation(x.begin(), x.end()));
    return result;
}

struct SmallCharts {
    std::array<std::unordered_map<Code, Price>, 13> by_size;
    std::array<std::vector<int>, 8> padded;
    std::array<std::vector<Order>, 8> orders;
    SmallCharts() {
        Census host(8);
        const auto distances = host.explore(0);
        for (int n = 1; n <= 7; ++n) {
            orders[n] = permutations(n);
            for (const auto& p : orders[n]) {
                int longest = 0;
                for (int start = 0; start <= 8-n; ++start) {
                    Order extended = identity(8);
                    for (int i = 0; i < n; ++i) extended[start+i] = start + p[i];
                    longest = std::max<int>(longest, distances[host.encode(extended)]);
                }
                padded[n].push_back(longest);
            }
        }
    }
    // Sorting an arbitrary order y after a chosen front permutation t leaves
    // y[t[e:]+t[:e]] to be sorted on the back line.
    void add_padding(const Order& y, Price& result) const {
        const int n = int(y.size());
        for (int i = 0; i < int(orders[n].size()); ++i) {
            Order back;
            for (int x : orders[n][i]) back.push_back(y[x]);
            for (int e = 0; e <= n; ++e) {
                const int moves = padded[n][i] + padded[n][rank_order(back)];
                result[e] = std::min<int>(result[e], 3*moves - e*(n-e));
                std::rotate(back.begin(), back.begin()+1, back.end());
            }
        }
    }
    void build(const std::string& directory) {
        std::vector<Order> atoms;
        for (int n = 1; n <= 4; ++n) for (const auto& p : orders[n]) {
            int high = -1;
            bool split = false;
            for (int i = 0; i < n-1; ++i) {
                high = std::max(high, p[i]);
                split |= high == i;
            }
            if (!split) atoms.push_back(p);
        }
        for (int n = 1; n <= 12; ++n) {
            std::vector<Order> candidates;
            const auto append = [&](auto&& self, const Order& prefix) -> void {
                int offset = int(prefix.size());
                if (offset == n) { candidates.push_back(prefix); return; }
                for (const auto& block : atoms) if (offset+int(block.size()) <= n) {
                    Order joined = prefix;
                    for (int x : block) joined.push_back(offset+x);
                    self(self, joined);
                }
            };
            append(append, {});
            for (const auto& y : candidates) {
                auto& row = by_size[n][hex_order(y)];
                row = empty_price();
                if (n <= 7) add_padding(y, row);
            }
            if (n < 6) continue;
            Census census(n);
            std::vector<State> codes, inverses;
            for (const auto& y : candidates) {
                codes.push_back(census.encode(y));
                inverses.push_back(census.encode(inverse(y)));
            }
            for (int e = 0; e <= n/2; ++e) {
                std::vector<unsigned char> distance;
                if (n == 12) {
                    std::string path = directory + "/w4_packet_radius_" + std::to_string(e) + ".bin";
                    std::ifstream input(path, std::ios::binary);
                    distance.resize(census.total);
                    if (!input.read(reinterpret_cast<char*>(distance.data()), distance.size()))
                        throw std::runtime_error("Cannot read twelve-site table " + path);
                } else distance = census.explore(e);
                for (std::size_t i = 0; i < candidates.size(); ++i) {
                    auto& row = by_size[n].at(hex_order(candidates[i]));
                    auto add = [&](int offset, State id) {
                        row[offset] = std::min<int>(row[offset], 3*distance[id] - e*(n-e));
                    };
                    add(e, inverses[i]);
                    add(n-e, codes[i]);
                }
            }
        }
    }
    // A repair replaces source order a by b using local front and back moves.
    int repair(int n, int a, int b) const {
        int best = infinity;
        auto inv = inverse(orders[n][b]);
        for (int i = 0; i < int(orders[n].size()); ++i) {
            Order rear;
            for (int v : inv) rear.push_back(orders[n][a][orders[n][i][v]]);
            best = std::min(best, padded[n][i] + padded[n][rank_order(rear)]);
        }
        return 3 * best;
    }
    const Price& at(const Order& y) const { return by_size[y.size()].at(hex_order(y)); }
    void write(const std::string& path) const {
        std::ofstream file(path);
        for (int n = 1; n <= 12; ++n) for (const auto& item : by_size[n]) {
            file << n << ' ' << item.first;
            for (int i = 0; i <= n; ++i) file << ' ' << item.second[i];
            file << '\n';
        }
        if (!file) throw std::runtime_error("Cannot write local prices");
    }
    void read(const std::string& path) {
        std::ifstream file(path);
        int n;
        Code key;
        while (file >> n >> key) {
            if (n < 1 || n > 12) throw std::runtime_error("Bad local chart width");
            auto& p = by_size[n][key];
            p = empty_price();
            for (int i = 0; i <= n; ++i) if (!(file >> p[i])) throw std::runtime_error("Truncated price row");
        }
        if (by_size[12].size() != 38278) throw std::runtime_error("Incomplete local prices");
    }
};

struct Alphabet {
    std::array<Order, 34> order;
    std::array<int, 34> width{}, sign{}, inv{}, mirror{};
    std::array<int, 5> first{0, 1, 2, 4, 10};
    Alphabet() {
        for (int n = 1; n <= 4; ++n) {
            int index = first[n];
            for (const auto& x : permutations(n)) {
                order[index] = x;
                width[index] = n;
                sign[index] = parity(x);
                inv[index] = first[n] + rank_order(inverse(x));
                Order reflected;
                for (auto it = x.rbegin(); it != x.rend(); ++it) reflected.push_back(n-1-*it);
                mirror[index] = first[n] + rank_order(reflected);
                ++index;
            }
        }
    }
    Order expand(const Order& word) const {
        Order result;
        for (int index : word) {
            int start = int(result.size());
            for (int x : order[index]) result.push_back(start+x);
        }
        return result;
    }
    int sites(const Order& word) const {
        int n = 0;
        for (int index : word) n += width[index];
        return n;
    }
    int word_sign(const Order& word) const {
        int p = 0;
        for (int index : word) p ^= sign[index];
        return p;
    }
    static Code code(const Order& bins) {
        Code out = 0;
        for (int bin : bins) out = 24*out+bin-10;
        return out;
    }
    static Order decode(Code id, int k) {
        Order result(k);
        for (int i = k-1; i >= 0; --i) { result[i] = int(id%24)+10; id /= 24; }
        if (id) throw std::runtime_error("Oversize code");
        return result;
    }
};

struct Replacement { int left, right, cost; };

struct JoinedCharts {
    const SmallCharts& small;
    const Alphabet& alphabet;
    std::unordered_map<Code, Price> memo;
    std::array<std::vector<Replacement>, 34> repairs;
    JoinedCharts(const SmallCharts& s, const Alphabet& a) : small(s), alphabet(a) {
        for (int i = 1; i <= 33; ++i) {
            int n = a.width[i];
            for (const auto& replacement : s.orders[n]) {
                int j = rank_order(replacement);
                int cost = small.repair(n, i-a.first[n], j);
                int high = -1;
                for (int cut = 1; cut < n; ++cut) {
                    high = std::max(high, replacement[cut-1]);
                    if (high != cut-1) continue;
                    Order left(replacement.begin(), replacement.begin()+cut);
                    Order right(replacement.begin()+cut, replacement.end());
                    for (int& x : right) x -= cut;
                    repairs[i].push_back({a.first[cut]+rank_order(left),
                                          a.first[n-cut]+rank_order(right), cost});
                }
            }
        }
    }
    static void join(Price& result, int e, int n, int h, const Price& a, const Price& b, int extra = 0) {
        for (int j = 0; j <= n; ++j) {
            int lo = e < 0 ? 0 : std::max(0, e-j);
            int hi = e < 0 ? h : std::min(h, e-j);
            for (int k = lo; k <= hi; ++k) {
                int val = a[j]+b[k]+toll(n-j,k)+toll(h-k,j)+extra;
                result[j+k] = std::min<int>(val, result[j+k]);
            }
        }
    }
    const Price& lookup(const Order& word) {
        if (alphabet.sites(word) <= 12) return small.at(alphabet.expand(word));
        Code key = 1;
        for (int index : word) key = 34*key+index;
        auto it = memo.find(key);
        if (it == memo.end()) {
            auto row = calculate(word, -1);
            it = memo.emplace(key, row).first;
        }
        return it->second;
    }
    Price calculate(const Order& word, int offset) {
        Price result = empty_price();
        auto try_cut = [&](const Order& left, const Order& right, int cost) {
            auto& p = lookup(left);
            auto& q = lookup(right);
            join(result, offset, alphabet.sites(left), alphabet.sites(right), p, q, cost);
        };
        for (int cut = 1; cut < int(word.size()); ++cut)
            try_cut({word.begin(), word.begin()+cut}, {word.begin()+cut, word.end()}, 0);
        for (int i = 0; i < int(word.size()); ++i) for (auto split : repairs[word[i]]) {
            Order left(word.begin(), word.begin()+i+1), right(word.begin()+i, word.end());
            left.back() = split.left;
            right.front() = split.right;
            try_cut(left, right, split.cost);
        }
        return result;
    }
};
} // namespace four_grid
