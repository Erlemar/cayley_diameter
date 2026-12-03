#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace uniform_bridge {

constexpr int largest = 163;
constexpr int window = 18;

inline int binary_allowance(int p, int a) {
    constexpr int single[] = {11, 13, 12};
    constexpr int combined[] = {36, 38, 37, 38, 40, 39, 37, 39, 38};
    if (!p || !a) return 0;
    return std::min({p + single[p % 3], a + single[a % 3],
                     (p + a + combined[3 * (p % 3) + a % 3]) / 3});
}

inline int toll(int a, int b) {
    if (!a || !b) return 0;
    if (a == 1 && b == 1) return 14;
    return 2 * (a * b % 3) + 6 * (std::min(a, b) == 1 && a * b % 3 != 0);
}

struct Part {
    int p, a, cost;
};

inline Part join(Part left, Part right) {
    return {left.p + right.p, left.a + right.a,
            left.cost + right.cost + toll(left.p, right.a) + toll(left.a, right.p)};
}

inline int suffix(int x, int width) { return x & ((1 << width) - 1); }

class Prices {
    std::array<std::vector<int>, window + 1> local, literal;
    std::array<std::array<int, largest + 1>, largest + 1> universal{};
    std::vector<int> count;

    void load(std::istream& input) {
        int records = 0;
        std::string line;
        while (std::getline(input, line)) {
            std::istringstream row(line);
            std::string bits, order;
            int pad[2], split;
            if (!(row >> bits >> order >> pad[0] >> pad[1] >> split))
                throw std::runtime_error("Incomplete joint bridge");
            int width = int(bits.size()), p = std::count(bits.begin(), bits.end(), '1');
            int a = width - p, code = std::stoi(bits, nullptr, 2);
            assert(width >= 1 && width <= 12 && literal[width][code] == 10000);
            std::vector<int> pi, turns;
            if (order != "-") {
                for (char ch : order) pi.push_back(ch <= '9' ? ch - '0' : ch - 'a' + 10);
            }
            auto sorted = pi;
            std::sort(sorted.begin(), sorted.end());
            assert(int(sorted.size()) == p);
            for (int i = 0; i < p; ++i) assert(sorted[i] == i);
            int move;
            while (row >> move) turns.push_back(move);
            assert(split >= 0 && split <= int(turns.size()));
            for (int side : {0, 1}) {
                std::array<int, 12> state;
                std::iota(state.begin(), state.end(), 0);
                int h = pad[side], zero = 0, one = 0;
                assert(h >= 0 && h + width <= 12);
                for (int i = 0; i < width; ++i) {
                    state[h + i] = h + (bits[i] == '0' ? zero++ + side * p :
                                        pi[one++] + (1 - side) * a);
                }
                for (int j = side ? split : 0; j < (side ? int(turns.size()) : split); ++j) {
                    int start = std::abs(turns[j]) - 1;
                    assert(start >= 0 && start <= 8);
                    auto first = state.begin() + start;
                    std::rotate(first, first + (turns[j] > 0 ? 1 : 3), first + 4);
                }
                for (int j = 0; j < 12; ++j) assert(state[j] == j);
            }
            literal[width][code] = 3 * int(turns.size()) - p * a;
            ++records;
        }
        if (records != 8190) throw std::runtime_error("Expected 8,190 distinct bridge records");
    }

    // Cutting just after the i-th zero allows any number of ones on that side.
    // Cutting after a given number of ones gives the second bound.
    void split_by_count(int p, int a) {
        int& best = universal[p][a];
        for (int i = 1; i <= a / 2; ++i) {
            int worst = 0;
            for (int j = 0; j <= p; ++j)
                worst = std::max(worst, join(any(j, i), any(p - j, a - i)).cost);
            best = std::min(best, worst);
        }
        for (int j = 1; j <= p / 2; ++j) {
            int worst = 0;
            for (int i = 0; i <= a; ++i)
                worst = std::max(worst, join(any(j, i), any(p - j, a - i)).cost);
            best = std::min(best, worst);
        }
    }

    void local_bounds() {
        local[0][0] = 0;
        for (int w = 1; w <= window; ++w) for (int x = 0; x < (1 << w); ++x) {
            int p = count[x], a = w - p;
            int best = std::min(literal[w][x], universal[p][a]);
            for (int pos = 0; pos + 3 <= w; ++pos) {
                if (((x >> pos) & 7) == 0) {
                    int rest = ((x >> (pos + 3)) << pos) | suffix(x, pos);
                    best = std::min(best, local[w - 3][rest]);
                }
            }
            for (int k = 1; k < w; ++k)
                best = std::min(best, join(part(k, x >> (w - k)),
                                           part(w - k, suffix(x, w - k))).cost);
            local[w][x] = best;
        }
    }

    bool prefixes_fit(int p, int a, int used_p, int used_a, int x, int limit) const {
        int k = used_p + used_a;
        if (k && join(part(k, x), any(p - used_p, a - used_a)).cost <= limit)
            return true;
        if (k == window || k == p + a) return false;
        return (used_p == p || prefixes_fit(p, a, used_p + 1, used_a, 2 * x + 1, limit))
            && (used_a == a || prefixes_fit(p, a, used_p, used_a + 1, 2 * x, limit));
    }

    void initialize() {
        std::array<std::array<int, 13>, 13> worst{};
        for (int w = 1; w <= 12; ++w) for (int x = 0; x < (1 << w); ++x) {
            int p = count[x], a = w - p;
            worst[p][a] = std::max(worst[p][a], literal[w][x]);
        }
        for (int w = 1; w <= largest; ++w) for (int p = 0; p <= w; ++p) {
            int a = w - p, &best = universal[p][a];
            best = 2 * binary_allowance(p, a);
            if (w <= 12) best = std::min(best, worst[p][a]);
            if (a > 2 * (p + 1)) best = std::min(best, universal[p][a - 3]);
            split_by_count(p, a);
            // Every realized excess has residue 2pa mod 6.
            best -= ((best - 2 * p * a) % 6 + 6) % 6;
        }
        local_bounds();
        for (int w = 1; w <= 83; ++w) {
            std::vector<int> maxima(w + 1);
            if (w <= window) for (int x = 0; x < (1 << w); ++x)
                maxima[count[x]] = std::max(maxima[count[x]], local[w][x]);
            for (int p = 0; p <= w; ++p) {
                int a = w - p, &best = universal[p][a];
                split_by_count(p, a);
                if (w <= window) best = std::min(best, maxima[p]);
                else while (best >= 6 && prefixes_fit(p, a, 0, 0, 0, best - 6)) best -= 6;
            }
        }
        local_bounds();
    }

public:
    explicit Prices(std::istream& input) : count(1 << window) {
        for (int x = 0; x < (1 << window); ++x) count[x] = __builtin_popcount(unsigned(x));
        for (int w = 0; w <= window; ++w) {
            literal[w].assign(1 << w, 10000);
            local[w].resize(1 << w);
        }
        load(input);
        initialize();
    }

    Part any(int p, int a) const { return {p, a, universal[p][a]}; }
    Part part(int w, int code) const { return {count[code], w - count[code], local[w][code]}; }

    int complete(const std::string& v) const {
        int n = int(v.size());
        std::vector<std::vector<Part>> dp(n + 1, std::vector<Part>(n + 1));
        for (int w = 1; w <= n; ++w) for (int i = 0; i + w <= n; ++i) {
            int j = i + w;
            if (w <= window) dp[i][j] = part(w, std::stoi(v.substr(i, w), nullptr, 2));
            else {
                Part best = any(dp[i][j - 1].p + int(v[j - 1] == '1'),
                                dp[i][j - 1].a + int(v[j - 1] == '0'));
                for (int k = i + 1; k < j; ++k)
                    best.cost = std::min(best.cost, join(dp[i][k], dp[k][j]).cost);
                dp[i][j] = best;
            }
        }
        return dp[0][n].cost;
    }
};
}
