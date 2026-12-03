// Count distinct even one-turn neighbors by independent source and target translations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

namespace {
constexpr int maximum = 21;
using Board = std::array<unsigned char, maximum>;
struct ArrayHash {
    size_t operator()(const Board &key) const {
        uint64_t v = 14695981039346656037ull;
        for (unsigned char x : key)
            v = (v ^ x) * 1099511628211ull;
        return v;
    }
};
struct Cell {
    unsigned char period, sides;
};
struct Census {
    int n, all, start_mask = 0;
    Board p{};
    std::array<int, maximum> options{};
    std::unordered_map<Board, Cell, ArrayHash> coverage;
    explicit Census(int size) : n(size), all((1 << n) - 1) {}
    int norm(int i) const {
        return (i + n) % n;
    }
    int rotate(int mask, int t) const {
        return ((unsigned(mask) << t) & all) | (mask >> (n - t));
    }
    void insert(const Board &v, int side) {
        // Circular successive differences determine a permutation up to a target translation.
        Board diff{}, key{};
        for (int i = 0; i < n; ++i)
            diff[i] = norm(v[(i + 1) % n] - v[i]);
        int best = 0, period = n;
        for (int s = 1; s < n; ++s) {
            int j = 0;
            while (j < n && diff[(s + j) % n] == diff[(best + j) % n])
                ++j;
            if (j == n)
                period = std::gcd(period, s - best);
            else if (diff[(s + j) % n] < diff[(best + j) % n])
                best = s;
        }
        for (int i = 0; i < n; ++i)
            key[i] = diff[(best + i) % n];
        auto result = coverage.emplace(key, Cell{static_cast<unsigned char>(period), 0});
        auto &cell = result.first->second;
        if (period != cell.period)
            throw std::logic_error("unequal orbit sizes");
        cell.sides |= side;
    }
    void visit() {
        for (int t = 1; t < n; ++t) {
            int j = 0;
            while (j < n && norm(p[(j + t) % n] - t) == p[j])
                ++j;
            if (j == n)
                break;
            if (norm(p[(j + t) % n] - t) < p[j])
                return;
        }
        int sign = 0, used = 0;
        for (int i = 0; i < n; ++i) {
            sign ^= __builtin_popcount(unsigned(used >> (p[i] + 1))) % 2;
            used |= 1 << p[i];
        }
        if (!sign) {
            insert(p, 3);
            return;
        }
        for (int t = 0; t < n; ++t)
            for (int orientation : {1, 3}) {
                Board q = p, inverse{};
                for (int j = 0; j < 4; ++j)
                    q[(t + j) % n] = p[(t + (j + orientation) % 4) % n];
                for (int i = 0; i < n; ++i)
                    inverse[q[i]] = i;
                insert(q, 1);
                insert(inverse, 2);
            }
    }
    void fill(int ranks, int free, int support) {
        if (!ranks) {
            if (support == start_mask)
                visit();
            return;
        }
        int least = n + 1, rank = -1, sites = 0;
        for (int list = ranks; list; list &= list - 1) {
            int i = __builtin_ctz(unsigned(list)), bits = options[i] & free,
                count = __builtin_popcount(unsigned(bits));
            if (!count)
                return;
            if (count < least) {
                rank = i;
                least = count;
                sites = bits;
            }
        }
        for (int list = sites; list; list &= list - 1) {
            int x = __builtin_ctz(unsigned(list));
            p[rank] = x;
            fill(ranks ^ (1 << rank), free ^ (1 << x), support | (1 << norm(x - rank)));
        }
    }
    void run(int max_width) {
        for (int mask = 1; mask <= all; ++mask) {
            if (__builtin_popcount(unsigned(mask)) > max_width)
                continue;
            bool minimal = true;
            for (int s = 1; s < n && minimal; ++s)
                minimal = rotate(mask, s) >= mask;
            if (!minimal)
                continue;
            for (int i = 0; i < n; ++i)
                options[i] = rotate(mask, i);
            start_mask = mask;
            fill(all, all, 0);
        }
        uint64_t right = 0, left = 0, both = 0, overlap = 0;
        for (const auto &item : coverage) {
            auto [period, sides] = item.second;
            uint64_t weight = n * period;
            right += (sides & 1) ? weight : 0;
            left += (sides & 2) ? weight : 0;
            both += weight;
            overlap += (sides == 3) ? weight : 0;
        }
        if (right != left || 2 * right - overlap != both)
            throw std::logic_error("inversion or inclusion-exclusion");
        std::cout << "Diagonal neighbors " << n << " width " << max_width << " orbits " << coverage.size()
                  << " right " << right << " intersection " << overlap << " either " << both << std::endl;
    }
};
} // namespace
int main(int argc, char **argv) {
    if (argc != 3)
        return 2;
    int n = std::atoi(argv[1]), s = std::atoi(argv[2]);
    if ((n != 9 && n != 21) || s < 1 || s > 3)
        return 2;
    Census census(n);
    census.run(s);
}
