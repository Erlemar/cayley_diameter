// Compile as C++17 with assertions enabled. Read the decompressed
// uniform_bridge_words.txt.gz on standard input.
#include "uniform_bridge_prices.hpp"

namespace {
using namespace uniform_bridge;

struct Case {
    int n, p, s, t, limit;
    int q() const { return n - p; }
    int height() const { return q() - s; }
};

struct Counts {
    int numerical = 0, sparse = 0, windows = 0;
    std::uint64_t sparse_layouts = 0, leaves = 0;
};

// Inspect the s consecutive zeros starting here. Eject intervening ones
// across the end zeros by moves whose pivot is a one.
template<class Test>
bool separator(const std::string& v, int start, const Case& c, Test test) {
    if (v[start] != '0') return false;
    std::array<int, 3> positions{start};
    for (int j = 1; j < c.s; ++j) {
        auto next = v.find('0', positions[j - 1] + 1);
        if (next == std::string::npos) return false;
        positions[j] = int(next);
    }
    int last = positions[c.s - 1];
    int g = last - start + 1 - c.s;
    if (g < c.t) return true;  // Incompatible with the required cyclic minimum.
    if (g > 4 || 6 * g > c.limit) return false;
    auto prepare = [&](int left, int right) {
        if ((left && start < 2) || (right && last + 2 >= int(v.size()))) return false;
        std::string w = v;
        for (int j = 0; j < left; ++j) {
            auto first = w.begin() + start + j - 2;
            std::rotate(first, first + 3, first + 4);
        }
        for (int j = 0; j < right; ++j) {
            auto first = w.begin() + last - j - 1;
            std::rotate(first, first + 1, first + 4);
        }
        int anchor = start + left;
        assert(w.substr(anchor, c.s) == std::string(c.s, '0'));
        return test(w, anchor, 6 * g);
    };
    if (c.s == 2) return prepare(g, 0) || (g && prepare(0, g));
    return prepare(positions[1] - start - 1, last - positions[1] - 1);
}

bool complete_layout(const std::string& v, const Case& c, const Prices& prices) {
    for (int i = 0; i < c.n; ++i) if (v[i] == '0') {
        int cut = (i + c.n - 3) % c.n;
        auto w = v.substr(cut) + v.substr(0, cut);
        if (separator(w, 3, c, [&](const auto& layout, int a, int preparation) {
            return preparation + prices.complete(layout.substr(a + c.s) + layout.substr(0, a))
                   <= c.limit;
        })) return true;
    }
    return false;
}

void positive_gaps(const Case& c, const Prices& prices, Counts& counts) {
    std::vector<int> gaps(c.q(), c.t);
    auto distribute = [&](auto&& self, int from, int extra) -> void {
        if (extra) {
            for (int i = from; i < c.q(); ++i) {
                ++gaps[i];
                self(self, i, extra - 1);
                --gaps[i];
            }
            return;
        }
        if (*std::min_element(gaps.begin(), gaps.end()) != c.t) return;
        std::string w;
        for (int g : gaps) w += "0" + std::string(g, '1');
        ++counts.sparse_layouts;
        if (!complete_layout(w, c, prices)) throw std::runtime_error("Uncovered positive gaps " + w);
    };
    distribute(distribute, 0, c.p - c.t * c.q());
}

class CyclicWindows {
    const Case c;
    const Prices& prices;
    const int k, size;
    std::vector<char> live;
    std::vector<std::vector<short>> least, greatest;
    Counts& counts;

    // At a separator the known right flank starts the core; the known
    // left flank ends it. The middle is bounded for every possible ordering.
    bool flanks(const std::string& left, const std::string& right, int a, int prep) const {
        int lcode = left.empty() ? 0 : std::stoi(left, nullptr, 2);
        int rcode = right.empty() ? 0 : std::stoi(right, nullptr, 2);
        for (int l = int(left.size()); l >= 0; --l) {
            Part last = prices.part(l, suffix(lcode, l));
            for (int r = int(right.size()); r >= 0; --r) {
                Part first = prices.part(r, rcode >> (right.size() - r));
                int ones = c.p - first.p - last.p, zeros = a - first.a - last.a;
                if (ones < 0 || zeros < 0) return true;
                Part mid = prices.any(ones, zeros);
                if (prep + std::min(join(join(first, mid), last).cost,
                                    join(first, join(mid, last)).cost) <= c.limit)
                    return true;
            }
        }
        return false;
    }

    bool local(const std::string& w, int i, int prep) const {
        std::string left = w.substr(0, i), right = w.substr(i + c.s);
        for (int a = c.height(); ; a -= 3) {
            if (flanks(left, right, a, prep)) return true;
            auto l = left.find("000"), r = right.find("000");
            if (l != std::string::npos) left.erase(l, 3);
            else if (r != std::string::npos) right.erase(r, 3);
            else return false;
        }
    }

    std::string digits(int x) const {
        std::string w(k, '0');
        for (int j = 0; j < k; ++j) w[j] += (x >> (k - 1 - j)) & 1;
        return w;
    }

    void prune() {
        for (int x = 0; x < size; ++x) {
            Part content = prices.part(k, x);
            if (content.p > c.p || content.a > c.q()) continue;
            auto w = digits(x);
            bool excluded = false;
            for (int i = 0; i < k && !excluded; ++i)
                excluded = separator(w, i, c, [&](const auto& v, int j, int prep) {
                    return local(v, j, prep);
                });
            live[x] = !excluded;
        }
        bool changed;
        do {
            changed = false;
            for (int x = 0; x < size; ++x) if (live[x]) {
                int next = suffix(2 * x, k), previous = x >> 1;
                if ((!live[next] && !live[next + 1]) ||
                    (!live[previous] && !live[previous + size / 2])) {
                    live[x] = false;
                    changed = true;
                }
            }
        } while (changed);
        for (int d = 1; d <= c.n - k; ++d) for (int x = 0; x < size; ++x) if (live[x]) {
            int next = suffix(2 * x, k);
            least[d][x] = std::min(live[next] ? int(least[d - 1][next]) : 999,
                                   live[next + 1] ? 1 + least[d - 1][next + 1] : 999);
            greatest[d][x] = std::max(live[next] ? int(greatest[d - 1][next]) : -999,
                                      live[next + 1] ? 1 + greatest[d - 1][next + 1] : -999);
        }
    }

    void extend(std::string& w, int first, int x, int ones) const {
        int remaining = c.n - int(w.size());
        if (ones + least[remaining][x] > c.p || ones + greatest[remaining][x] < c.p) return;
        if (!remaining) {
            for (int j = 0; j < k - 1; ++j) {
                x = suffix(2 * x + w[j] - '0', k);
                if (x < first || !live[x]) return;
            }
            ++counts.leaves;
            if (!complete_layout(w, c, prices)) throw std::runtime_error("Uncovered circle " + w);
            return;
        }
        for (int bit : {0, 1}) {
            int next = suffix(2 * x + bit, k);
            if (next < first || !live[next]) continue;
            w.push_back(char('0' + bit));
            extend(w, first, next, ones + bit);
            w.pop_back();
        }
    }

public:
    CyclicWindows(Case parameters, const Prices& table, int width, Counts& stats) :
        c(parameters), prices(table), k(width), size(1 << k), live(size),
        least(c.n - k + 1, std::vector<short>(size)), greatest(least), counts(stats) {}

    void verify() {
        prune();
        for (int x = 0; x < size; ++x) if (live[x]) {
            auto w = digits(x);
            extend(w, x, x, prices.part(k, x).p);
        }
    }
};
}

int main() {
    using namespace uniform_bridge;
    Prices prices(std::cin);
    for (int s : {2, 3}) {
        Counts count;
        for (int n = 20; n <= largest; ++n) for (int p = 1; p < n - s; ++p) {
            int q = n - p, m = q - s;
            if (m % 3 != 1) continue;
            int length = p * m, cap = (n * n / 4 + 4) / 3;
            int limit = 3 * (cap - ((cap - length) & 1)) - length;
            int previous = 2 * binary_allowance(p, q) + 28 * (p * s / n);
            for (int t = 0; t <= (s - 1) * p / q; ++t) {
                Case c{n, p, s, t, limit};
                if (std::min(previous, prices.any(p, m).cost + 6 * t) <= limit)
                    ++count.numerical;
                else if (s == 2 && t > 0) {
                    ++count.sparse;
                    positive_gaps(c, prices, count);
                } else {
                    ++count.windows;
                    CyclicWindows(c, prices, n >= 57 ? 18 : 16, count).verify();
                }
            }
        }
        std::cout << s << " spare zeros: " << count.numerical << " numerical cases, "
                  << count.sparse << " positive-gap cases (" << count.sparse_layouts
                  << " layouts), " << count.windows << " window cases (" << count.leaves
                  << " terminal layouts)." << std::endl;
    }
}
