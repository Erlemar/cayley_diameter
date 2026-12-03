// Two-part linear charts for direct sums of the orders (g,0,1,...,g-1).
#pragma once
#include "uniform_bridge_prices.hpp"
#include <zlib.h>

namespace one_spare {

using Mask = std::uint64_t;
using Profile = std::vector<int>;
using Charts = std::vector<std::vector<Profile>>;
constexpr int max_size = 40, bank_width = 12;
constexpr int infinity = 10000;
inline int population(Mask x) { return __builtin_popcountll(x); }
inline Mask low_bits(int k) { return (Mask(1) << k) - 1; }
inline Mask rotate(Mask x, int width, int start) {
    return (x >> start) | ((x & low_bits(start)) << (width - start));
}

inline Charts replay_intervals(const char* path) {
    Charts prices(bank_width + 1);
    for (int w = 1; w <= bank_width; ++w)
        prices[w].assign(1 << (w - 1), Profile(w + 1, infinity));
    gzFile file = gzopen(path, "rb");
    if (!file) throw std::runtime_error("Missing interval word bank");
    char buffer[512];
    int records = 0;
    while (gzgets(file, buffer, sizeof(buffer))) {
        std::istringstream row(buffer);
        int w, mask, offset, front_pad, back_pad, split;
        if (!(row >> w >> mask >> offset >> front_pad >> back_pad >> split) ||
            w < 1 || w > bank_width || offset < 0 || offset > w ||
            mask < 0 || mask >= (1 << (w - 1)))
            throw std::runtime_error("Invalid interval word header");
        Profile turns;
        int g;
        while (row >> g) turns.push_back(g);
        assert(split >= 0 && split <= int(turns.size()));
        Profile y;
        int start = 0;
        for (int i = 1; i <= w; ++i) if (i == w || (mask & (1 << (i - 1)))) {
            y.push_back(i - 1);
            for (int j = start; j + 1 < i; ++j) y.push_back(j);
            start = i;
        }
        auto apply = [&](int pad, int first, int end) {
            std::array<int, bank_width> state;
            std::iota(state.begin(), state.end(), 0);
            assert(pad >= 0 && pad + w <= bank_width);
            for (int j = 0; j < w; ++j) state[pad + j] = pad + y[j];
            for (int t = first; t < end; ++t) {
                int pos = std::abs(turns[t]) - 1;
                assert(pos >= 0 && pos + 4 <= bank_width);
                auto at = state.begin() + pos;
                std::rotate(at, at + (turns[t] > 0 ? 1 : 3), at + 4);
            }
            for (int j = 0; j < bank_width; ++j) {
                if (j >= pad && j < pad + w) y[j - pad] = state[j] - pad;
                else assert(state[j] == j);
            }
        };
        apply(front_pad, 0, split);
        std::rotate(y.begin(), y.begin() + offset, y.end());
        apply(back_pad, split, int(turns.size()));
        for (int j = 0; j < w; ++j) assert(y[j] == j);
        int& price = prices[w][mask][offset];
        assert(price == infinity);
        price = 3 * int(turns.size()) - offset * (w - offset);
        ++records;
    }
    if (gzclose(file) != Z_OK || records != 49152)
        throw std::runtime_error("Incomplete interval certificates");
    return prices;
}

struct Profiles {
    const uniform_bridge::Prices& paired;
    const int exact_width;
    Charts known, universal{max_size + 1};
    std::vector<std::vector<std::vector<Profile>>> worst;
    std::array<std::array<int, max_size + 1>, max_size + 1> toll{};

    int join_at(const Profile& a, const Profile& b, int e) const {
        int l = int(a.size()) - 1, r = int(b.size()) - 1, best = infinity;
        for (int i = std::max(0, e-r); i <= std::min(l, e); ++i) {
            int j = e - i;
            best = std::min(best, a[i] + b[j] + toll[l-i][j] + toll[i][r-j]);
        }
        return best;
    }
    void join(Profile& result, const Profile& a, const Profile& b) const {
        int l = int(a.size()) - 1, r = int(b.size()) - 1;
        for (int i = 0; i <= l; ++i) for (int j = 0; j <= r; ++j)
            result[i+j] = std::min(result[i+j], a[i]+b[j]+toll[l-i][j]+toll[i][r-j]);
    }
    static void minimize(Profile& a, const Profile& b) {
        for (size_t j = 0; j < a.size(); ++j) a[j] = std::min(a[j], b[j]);
    }
    static void maximize(Profile& a, const Profile& b) {
        for (size_t j = 0; j < a.size(); ++j) a[j] = std::max(a[j], b[j]);
    }
    // A componentwise larger vector is at least as difficult at every offset.
    static bool dominates(const Profile& a, const Profile& b) {
        for (size_t i = 0; i < a.size(); ++i) if (a[i] < b[i]) return false;
        return true;
    }
    static void add_worst(std::vector<Profile>& group, const Profile& profile) {
        for (const auto& p : group) if (dominates(p, profile)) return;
        group.erase(std::remove_if(group.begin(), group.end(),
            [&](const Profile& p) { return dominates(profile, p); }), group.end());
        group.push_back(profile);
    }
    Profiles(const uniform_bridge::Prices& bridge, const Charts& literal, int width)
        : paired(bridge), exact_width(width), known(width + 1), worst(width + 1) {
        if (width < bank_width || width > uniform_bridge::window + 2)
            throw std::runtime_error("Unsupported exact interval width");
        for (int i = 0; i <= max_size; ++i) for (int j = 0; j <= max_size; ++j)
            toll[i][j] = uniform_bridge::toll(i, j);
        for (int w = 1; w <= max_size; ++w) {
            universal[w].resize(w+1);
            for (int q = 1; q <= w; ++q) {
                int p = w - q;
                auto& v = universal[w][q];
                v.assign(w + 1, infinity);
                if (q == 1 || q == w) for (int e = 0; e <= w; ++e) {
                    int d = (e - int(q == 1) + w) % w;
                    v[e] = d*(w-d) + toll[d][w-d] - e*(w-e);
                }
                if (p && q > 1) v[q] = std::min(v[q], paired.any(p, q-1).cost - p);
                if (w <= bank_width) {
                    Profile maximum(w+1, -infinity);
                    for (int m = 0; m < (1 << (w-1)); ++m)
                        if (1 + population(m) == q) maximize(maximum, literal[w][m]);
                    minimize(v, maximum);
                }
                for (int h = 1; 2*h <= q; ++h) {
                    Profile maximum(w+1, -infinity);
                    for (int l = h; l <= p+h; ++l) {
                        Profile candidate(w+1, infinity);
                        join(candidate, universal[l][h], universal[w-l][q-h]);
                        maximize(maximum, candidate);
                    }
                    minimize(v, maximum);
                }
            }
            if (w > exact_width) continue;
            known[w].resize(1 << (w-1));
            worst[w].resize(w+1);
            for (int m = 1; m < (1 << w); m += 2) {
                int q = population(m), p = w-q;
                auto& v = known[w][m/2];
                v = universal[w][q];
                if (w <= bank_width) minimize(v, literal[w][m/2]);
                int bits = 0;
                for (int i = 1; i < w; ++i) bits = 2*bits + int(!(m & (1 << i)));
                int core_width = w-1;
                int joint = paired.any(p,q-1).cost;
                if (core_width <= uniform_bridge::window) {
                    joint = paired.part(core_width,bits).cost;
                } else {
                    for (int left = 1; left < core_width; ++left) {
                        int right = core_width-left;
                        auto a = paired.part(left,bits >> right);
                        auto b = paired.part(right,uniform_bridge::suffix(bits,right));
                        joint = std::min(joint,uniform_bridge::join(a,b).cost);
                    }
                }
                v[q] = std::min(v[q], joint - p);
                for (int l = 1; l < w; ++l) if (m & (1 << l))
                    join(v, known[l][(m & low_bits(l))/2], known[w-l][(m >> l)/2]);
                add_worst(worst[w][q], v);
            }
            for (int q = 1; q <= w; ++q) {
                Profile maximum(w+1, -infinity);
                for (const auto& v : worst[w][q]) maximize(maximum, v);
                universal[w][q] = maximum;
            }
        }
    }
};
}  // namespace one_spare
