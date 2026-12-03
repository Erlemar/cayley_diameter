// Upper bounds for any number of twelve-site intervals and one shorter interval.
// The input contains the maximal local price vectors at each width and sign.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

using Row = std::vector<int>;
constexpr int infinity = 100000;

struct Profile {
    int width;
    int sign;
    Row charge;
};

int rectangle_excess(int a, int b) {
    if (!a || !b) return 0;
    if (a == 1 && b == 1) return 14;
    const int residue = a * b % 3;
    return 2 * residue + 6 * (std::min(a, b) == 1 && residue != 0);
}

struct Tables {
    std::vector<Profile> profiles;
    std::array<Row, 13> by_width;
    std::array<std::array<int, 2>, 13> worst;
    std::map<Row, Row> memo;

    explicit Tables(const char* path) {
        std::ifstream input(path);
        std::string line;
        for (auto& pair : worst) pair.fill(-1);
        while (std::getline(input, line)) {
            std::istringstream fields(line);
            int n;
            if (!(fields >> n) || n < 1 || n > 12) throw std::runtime_error("Invalid profile width");
            Profile p{n, 0, Row(n + 1)};
            for (int e = 0; e <= n; ++e) {
                int length;
                if (!(fields >> length) || length < 0) throw std::runtime_error("Invalid local length");
                if (!e) p.sign = length % 2;
                if ((length - e * (n - e) - p.sign) % 2) throw std::runtime_error("Wrong sign");
                p.charge[e] = 3 * length - e * (n - e);
            }
            int extra;
            if (fields >> extra) throw std::runtime_error("Trailing prices");
            by_width[n].push_back(profiles.size());
            profiles.push_back(p);
        }
        for (int n = 1; n <= 12; ++n) {
            if (by_width[n].empty()) throw std::runtime_error("Missing width");
            for (int sign = 0; sign <= 1; ++sign) {
                Profile p{n, sign, Row(n + 1, -infinity)};
                for (int i : by_width[n]) if (profiles[i].sign == sign) {
                    for (int e = 0; e <= n; ++e) p.charge[e] = std::max(p.charge[e], profiles[i].charge[e]);
                }
                if (p.charge[0] > -infinity) {
                    worst[n][sign] = profiles.size();
                    profiles.push_back(p);
                }
            }
        }
    }

    const Row& charges(const Row& sequence) {
        if (sequence.size() == 1) return profiles[sequence.front()].charge;
        auto found = memo.find(sequence);
        if (found != memo.end()) return found->second;
        int width = 0, sign = 0;
        bool all_twelve = true;
        for (int i : sequence) {
            width += profiles[i].width;
            sign ^= profiles[i].sign;
            all_twelve &= profiles[i].width == 12;
        }
        Row result(width + 1, infinity);
        if (all_twelve) result[width / 2] = 3 * sign;
        for (std::size_t split = 1; split < sequence.size(); ++split) {
            const Row& front = charges(Row(sequence.begin(), sequence.begin() + split));
            const Row& rear = charges(Row(sequence.begin() + split, sequence.end()));
            const int l = front.size() - 1, r = rear.size() - 1;
            for (int a = 0; a <= l; ++a) for (int b = 0; b <= r; ++b) {
                int cost = front[a] + rear[b] + rectangle_excess(l - a, b) + rectangle_excess(r - b, a);
                result[a + b] = std::min(result[a + b], cost);
            }
        }
        return memo.emplace(sequence, result).first->second;
    }

    int gap(const Row& sequence, int discrepancy, int total_sign) {
        int w = 0, sign = 0;
        for (int i : sequence) { w += profiles[i].width; sign ^= profiles[i].sign; }
        if (w < discrepancy) return infinity;
        if ((w - discrepancy) % 2) throw std::logic_error("Nonintegral offset");
        const int e = (w - discrepancy) / 2;
        const int length = (e * (w - e) + charges(sequence)[e]) / 3;
        return length + (sign ^ total_sign) - (w * w / 4 + 4) / 3;
    }

    int first_four(int width, int d) {
        int maximum = -infinity;
        for (int r = 1; r <= 5; ++r) {
            int n = 12 * r + width, t = std::min(r, 4);
            if (n < 20 || d > n) continue;
            for (int a : worst[width]) if (a >= 0) {
                for (int flags = 0; flags < (1 << (t + (r > t))); ++flags) {
                    int sign = profiles[a].sign ^ (__builtin_popcount(unsigned(flags)) % 2);
                    Row run;
                    for (int j = 0; j < t; ++j) run.push_back(worst[12][(flags >> j) & 1]);
                    int best = infinity;
                    for (int direction = 0; direction < (r == t ? 2 : 1); ++direction) {
                        Row sequence{a};
                        best = std::min(best, gap(sequence, d, sign));
                        for (int i : run) {
                            sequence.push_back(i);
                            best = std::min(best, gap(sequence, d, sign));
                        }
                        std::reverse(run.begin(), run.end());
                    }
                    maximum = std::max(maximum, best);
                }
            }
        }
        return maximum;
    }

    int nearest_two(int width, int d) {
        int maximum = -infinity;
        const Row& bins = by_width[12];
        int count = bins.size();
        for (int a : by_width[width]) for (int p = 0; p < 2; ++p) {
            Row one(count);
            std::vector<Row> side(count, Row(count)), middle = side;
            for (int i = 0; i < count; ++i) {
                one[i] = std::min(gap({a}, d, p), gap({a, bins[i]}, d, p));
                if (width + 12 >= 20 && d <= width + 12 && p == (profiles[a].sign ^ profiles[bins[i]].sign))
                    maximum = std::max(maximum, one[i]);
            }
            for (int i = 0; i < count; ++i) for (int j = 0; j < count; ++j) {
                side[i][j] = std::min(one[i], gap({a, bins[i], bins[j]}, d, p));
                middle[i][j] = std::min({one[i], one[j], gap({bins[i], a, bins[j]}, d, p)});
            }
            for (int i = 0; i < count; ++i) for (int j = 0; j < count; ++j) {
                int mid = middle[i][j], partial_sign = profiles[a].sign ^ profiles[bins[i]].sign ^ profiles[bins[j]].sign;
                if (p == partial_sign) maximum = std::max(maximum, std::min({mid, side[i][j], side[j][i]}));
                int left = -infinity, right = -infinity;
                for (int k = 0; k < count; ++k) {
                    left = std::max(left, side[i][k]);
                    right = std::max(right, side[j][k]);
                    if (p == (partial_sign ^ profiles[bins[k]].sign))
                        maximum = std::max(maximum, std::min({mid, side[i][k], side[j][k]}));
                }
                maximum = std::max(maximum, std::min({mid, left, right}));
            }
        }
        return maximum;
    }
};

int main(int argc, char** argv) {
    Tables tables(argc > 1 ? argv[1] : "shortened_grid_profiles.txt");
    for (int s = 1; s <= 11; ++s) {
        int last = -1, largest = 0;
        for (int d = s % 2; d < 32; d += 2) {
            int gap = tables.first_four(s, d);
            if (d <= 18) gap = std::min(gap, tables.nearest_two(s, d));
            if (gap > 0) last = d;
            largest = std::max(largest, gap);
        }
        if (last > 18 || largest > 5) throw std::logic_error("Claimed grid bound failed");
        std::cout << s << "  " << largest << "  " << last << '\n';
        tables.memo.clear();
    }
}
