// Count gaps between qualifying rotation axes of a circular-footrule ball.
// A gap of length d has both end axes in the ball and all intermediate axes outside.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
using Pair = std::array<std::uint64_t, 2>;

int circular(int x, int n) {
    x = std::abs(x) % n;
    return std::min(x, n - x);
}

// The least-frequent nonzero step is fixed at site zero. Fill the other sites
// in source order. Appending a target contributes one inversion per larger
// previously used target. The used mask and remaining counts suffice.
class Realizations {
    int n;
    std::vector<int> steps, left;
    std::vector<unsigned> unit;
    std::unordered_map<std::uint64_t, Pair> memo;

    Pair count(int row, unsigned used, unsigned code) {
        if (row == n) return {1, 0};
        auto key = (std::uint64_t(used) << n) | code;
        auto saved = memo.find(key);
        if (saved != memo.end()) return saved->second;
        Pair totals{};
        for (unsigned j = 0; j < steps.size(); ++j) {
            int target = (row + steps[j]) % n;
            unsigned bit = 1u << target;
            if (!left[j] || (used & bit)) continue;
            --left[j];
            auto more = count(row + 1, used | bit, code - unit[j]);
            ++left[j];
            int flip = __builtin_popcount(used >> (target + 1)) & 1;
            totals[flip] += more[0];
            totals[1 - flip] += more[1];
        }
        memo.emplace(key, totals);
        return totals;
    }

public:
    explicit Realizations(int sites) : n(sites) {}

    Pair run(const std::vector<int>& histogram) {
        int first = -1;
        unsigned range = 1;
        for (int x = 0; x < n; ++x) {
            if (!histogram[x]) continue;
            if (x && (first < 0 || histogram[x] < left[first])) first = int(steps.size());
            steps.push_back(x);
            left.push_back(histogram[x]);
            unit.push_back(range);
            range *= unsigned(1 + histogram[x]);
        }
        assert(first >= 0 && range <= (1u << n));
        int multiplicity = left[first]--;
        auto totals = count(1, 1u << steps[first], range - 1 - unit[first]);
        for (auto& v : totals) {
            auto scaled = static_cast<unsigned __int128>(n) * v;
            if (scaled % multiplicity || scaled / multiplicity > std::numeric_limits<std::uint64_t>::max())
                throw std::overflow_error("Invalid labeled orbit count");
            v = static_cast<std::uint64_t>(scaled / multiplicity);
        }
        return totals;
    }
};

struct Part {
    int size = 0;
    std::array<int, 11> freq{};
    std::array<int, 7> forward{}, reverse{};
};

void make_parts(std::vector<std::vector<Part>>& pool, Part& part, int sum,
                int least, int n, int max_gap) {
    pool[sum].push_back(part);
    if (part.size == n) return;
    for (int a = least; a <= n / 2 && sum + a < int(pool.size()); ++a) {
        ++part.size;
        ++part.freq[a];
        for (int j = 1; j <= max_gap; ++j) {
            part.forward[j] += circular(a - j, n) - a - j;
            part.reverse[j] += circular(a + j, n) - a - j;
        }
        make_parts(pool, part, sum + a, a, n, max_gap);
        for (int j = 1; j <= max_gap; ++j) {
            part.forward[j] -= circular(a - j, n) - a - j;
            part.reverse[j] -= circular(a + j, n) - a - j;
        }
        --part.freq[a];
        --part.size;
    }
}
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int n = std::stoi(argv[1]), radius = std::stoi(argv[2]);
    if (n < 5 || n > 21 || n % 2 == 0 || radius < 0 || 3 * (2 * radius / n) >= n) return 2;
    int max_gap = 2 * radius / n;
    std::vector<std::vector<Part>> pool(radius + 1);
    Part part;
    make_parts(pool, part, 0, 1, n, max_gap);
    std::vector<Pair> gaps(max_gap + 1);
    std::vector<std::uint64_t> types(max_gap + 1);
    std::uint64_t tested = 0;
    for (int travel = 0; travel <= radius; ++travel) {
        for (int positive = 0; positive <= travel; ++positive) {
            int negative = travel - positive;
            if ((positive - negative) % n) continue;
            for (auto const& p : pool[positive]) {
                for (auto const& q : pool[negative]) {
                    if (p.size + q.size > n) continue;
                    ++tested;
                    for (int j = 1; j <= max_gap; ++j) {
                        int cost = travel + n * j + p.forward[j] + q.reverse[j];
                        if (cost > radius) continue;
                        if (j > 1) {
                            std::vector<int> histogram(n);
                            histogram[0] = n - p.size - q.size;
                            for (int a = 1; a <= n / 2; ++a) {
                                histogram[a] = p.freq[a];
                                histogram[n - a] = q.freq[a];
                            }
                            auto counts = Realizations(n).run(histogram);
                            ++types[j];
                            gaps[j][0] += counts[0];
                            gaps[j][1] += counts[1];
                        }
                        break;
                    }
                }
            }
        }
    }
    std::cout << "Histograms " << tested << '\n';
    for (int j = 2; j <= max_gap; ++j)
        std::cout << "Gap " << j << ' ' << types[j] << ' ' << gaps[j][0] << ' ' << gaps[j][1] << '\n';
}
