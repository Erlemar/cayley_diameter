// Enumerate signed half-window walks subject to a prescribed mapping of intervals.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"

namespace interval_bins {
using odd_half::Graph;
using Count = std::uint64_t;

int span(int size, int start, int width) {
    int result = 0;
    for (int i = 0; i < width; ++i)
        result |= 1 << ((start + i) % size);
    return result;
}

struct Layout {
    int size, full;
    std::vector<int> source, target;
    std::vector<int> domains;
    Layout(int n, const std::vector<int> &lengths, int shift, bool reverse)
        : size(n), full((1 << n) - 1), domains(n) {
        int begin = 0;
        for (int width : lengths) {
            int from = span(n, begin, width);
            int origin = reverse ? (shift + n - begin - width) % n : (shift + begin) % n;
            int to = span(n, origin, width);
            source.push_back(from);
            target.push_back(to);
            for (int i = begin; i < begin + width; ++i)
                domains[i] = to;
            begin += width;
        }
        require(begin == n, "Bad partition");
    }
    bool fits(int from, int to) const {
        for (int b = 0; b + 1 < int(source.size()); ++b)
            if (odd_half::bits(from & source[b]) != odd_half::bits(to & target[b]))
                return false;
        return true;
    }
};

using Word = std::uint64_t;
constexpr int max_conditions = 8;
using Live = std::array<Word, max_conditions>;
struct Condition {
    int origin, width;
    bool inverse;
    std::vector<int> viable;
    int ways;
};
struct Cell {
    int sites, targets;
};
// Each surviving mask restricts every already assigned source/target pair.
// Distinct windows need not choose their completions independently. Dropping
// any of the available tests can only retain more candidate boards.
struct Filter {
    std::vector<Condition> choices;
    std::array<std::array<Live, 21>, 21> use{};
    Live initial{};
    int count = 0;
    bool possible = true;
    Filter(const Graph &g, const Bits &shorter, int cap, const std::vector<Cell> &cells) {
        const int n = g.n;
        for (bool inverse : {false, true})
            for (int w : {g.h, g.h - 1})
                for (int j = 0; j < n; ++j) {
                    int from = span(n, j, w), forced = 0;
                    std::vector<std::pair<int, int>> parts;
                    int ways = 1;
                    for (auto cell : cells) {
                        int a = inverse ? cell.targets : cell.sites, b = inverse ? cell.sites : cell.targets;
                        int k = odd_half::bits(from & a), len = odd_half::bits(b);
                        if (!k)
                            continue;
                        if (k == len) {
                            forced |= b;
                            continue;
                        }
                        int z = 1;
                        for (int i = 1; i <= std::min(k, len - k); ++i)
                            z = z * (len - i + 1) / i;
                        if (z > 1200 / ways) {
                            ways = 1201;
                            break;
                        }
                        ways *= z;
                        parts.emplace_back(b, k);
                    }
                    if (ways > 1200)
                        continue;
                    Condition test{j, w, inverse, {}, ways};
                    std::vector<int> active{forced};
                    for (auto [set, k] : parts) {
                        std::vector<int> next;
                        for (int sub = set; sub; sub = (sub - 1) & set)
                            if (odd_half::bits(sub) == k)
                                for (int prior : active)
                                    next.push_back(prior | sub);
                        active.swap(next);
                    }
                    require(int(active.size()) == ways, "Wrong number of subset completions");
                    for (int mask : active) {
                        int value = odd_half::rotate(mask, j, n);
                        if (w == g.h) {
                            int v = g.index[value];
                            if (v < 0 || g.forward[v].empty() || g.backward[v].empty())
                                continue;
                        } else if (shorter[value] <= cap)
                            continue;
                        test.viable.push_back(mask);
                    }
                    if (test.viable.empty()) {
                        possible = false;
                        return;
                    }
                    if (test.viable.size() <= 64 && int(test.viable.size()) < ways)
                        choices.push_back(std::move(test));
                }
        std::sort(choices.begin(), choices.end(), [](const auto &a, const auto &b) {
            auto x = a.viable.size() * b.ways, y = b.viable.size() * a.ways;
            if (x != y)
                return x < y;
            return a.viable.size() < b.viable.size();
        });
        count = std::min(max_conditions, int(choices.size()));
        for (int h = 0; h < count; ++h) {
            const auto &test = choices[h];
            int fixed = span(n, test.origin, test.width);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    int a = test.inverse ? j : i, b = test.inverse ? i : j;
                    Word options = 0;
                    for (int k = 0; k < int(test.viable.size()); ++k)
                        if (bool(fixed & (1 << a)) == bool(test.viable[k] & (1 << b)))
                            options |= Word(1) << k;
                    use[i][j][h] = options;
                }
            int k = int(test.viable.size());
            initial[h] = (k == 64 ? ~Word(0) : (Word(1) << k) - 1);
        }
    }
    bool extend(const Live &live, int site, int rank, Live &next) const {
        const auto &mask = use[site][rank];
        for (int k = 0; k < count; ++k)
            if (!(next[k] = live[k] & mask[k]))
                return false;
        return true;
    }
};

template <class Tail> struct Search {
    const Graph &g;
    const Bits &short_price;
    const Layout &layout;
    Tail terminal;
    int cap, size, origin = 0, stamp = 0;
    Count closed = 0;
    std::vector<int> answer, origins, ranks, anchored, used_roots;
    std::vector<std::vector<Byte>> eligible;
    std::vector<std::vector<int>> reach;

    Search(const Graph &graph, const Bits &shorter, const Layout &partition, int budget, Tail tail)
        : g(graph), short_price(shorter), layout(partition), terminal(tail), cap(budget), size(g.n),
          answer(size), origins(size), ranks(size), anchored(size), eligible(size),
          reach(size + 1, std::vector<int>(g.masks.size())) {
        std::vector<std::vector<Byte>> active(size);
        int best = int(g.masks.size()) + 1;
        for (int j = 0; j < size; ++j) {
            int from = span(size, j, g.h);
            active[j].resize(g.masks.size());
            int count = 0;
            for (int v = 0; v < int(g.masks.size()); ++v) {
                int target = odd_half::rotate(g.masks[v], (size - j) % size, size);
                if (!g.forward[v].empty() && !g.backward[v].empty() && layout.fits(from, target)) {
                    active[j][v] = 1;
                    ++count;
                }
            }
            if (count < best) {
                best = count;
                origin = j;
            }
        }
        for (int t = 0; t < size; ++t) {
            int j = (origin + t * g.h) % size;
            origins[t] = j;
            ranks[t] = (j + size - 1) % size;
            eligible[t] = std::move(active[j]);
        }
        for (int v = 0; v < int(g.masks.size()); ++v)
            if (eligible[0][v])
                used_roots.push_back(v);
    }

    void visit(int t, int v, int used, int sign, int previous, const Filter &filter, const Live &live) {
        if (t == size) {
            ++closed;
            terminal(answer, sign);
            return;
        }
        int j = origins[t], i = ranks[t];
        for (const auto &e : g.forward[v]) {
            if (reach[t + 1][e.next] != stamp)
                continue;
            int rank = (j + __builtin_ctz(unsigned(e.omitted))) % size;
            int b = 1 << rank;
            if ((used & b) || !(anchored[i] & b))
                continue;
            if (t) {
                int flank = odd_half::rotate(e.omitted, size - g.h, size);
                if (!(previous & flank) || short_price[previous ^ flank] <= cap)
                    continue;
            }
            Live next;
            if (!filter.extend(live, i, rank, next))
                continue;
            answer[i] = rank;
            visit(t + 1, e.next, used | b, sign * e.sign, g.masks[v], filter, next);
        }
    }

    void run() {
        int root_sites = span(size, origin, g.h);
        for (int root : used_roots) {
            ++stamp;
            const int root_ranks = odd_half::rotate(g.masks[root], (size - origin) % size, size);
            for (int i = 0; i < size; ++i)
                anchored[i] =
                    layout.domains[i] & ((root_sites & (1 << i)) ? root_ranks : layout.full ^ root_ranks);
            std::vector<Cell> cells;
            for (int b = 0; b < int(layout.source.size()); ++b)
                for (int inside : {0, 1}) {
                    int p = layout.source[b] & (inside ? root_sites : layout.full ^ root_sites);
                    int q = layout.target[b] & (inside ? root_ranks : layout.full ^ root_ranks);
                    require(odd_half::bits(p) == odd_half::bits(q), "Inconsistent root partition");
                    if (p)
                        cells.push_back({p, q});
                }
            Filter filter(g, short_price, cap, cells);
            if (!filter.possible)
                continue;
            std::vector<int> active{root}, next;
            reach[size][root] = stamp;
            for (int t = size - 1; t >= 0 && !active.empty(); --t) {
                next.clear();
                for (int v : active)
                    for (const auto &e : g.backward[v]) {
                        if (!eligible[t][e.next] || reach[t][e.next] == stamp || (!t && e.next != root))
                            continue;
                        int rank = (origins[t] + __builtin_ctz(unsigned(e.omitted))) % size;
                        if (!(anchored[ranks[t]] & (1 << rank)))
                            continue;
                        reach[t][e.next] = stamp;
                        next.push_back(e.next);
                    }
                active.swap(next);
            }
            if (reach[0][root] == stamp)
                visit(0, root, 0, 1, 0, filter, filter.initial);
        }
    }
};

void small() {
    Count tests = 0, labeled = 0;
    for (int size : {5, 7, 9}) {
        int h = size / 2, full = (1 << size) - 1;
        Bits longer(full + 1, 1), shorter(full + 1, 1);
        for (int m = 0; m <= full; ++m) {
            longer[m] = ((m * 47 + 109) % 53 > 8);
            shorter[m] = ((m * 17 + 31) % 37 > 6);
        }
        Graph g(size, longer, 0);
        for (int shift = 0; shift < size; ++shift)
            for (bool reverse : {false, true}) {
                Layout layout(size, {2, 2, size - 4}, shift, reverse);
                std::array<Count, 2> seen{}, expected{};
                auto fits = [&](const std::vector<int> &p) {
                    for (int i = 0; i < size; ++i)
                        if (!(layout.domains[i] & (1 << p[i])))
                            return false;
                    std::vector<int> inverse(size);
                    for (int i = 0; i < size; ++i)
                        inverse[p[i]] = i;
                    for (const auto *board : {&p, static_cast<const std::vector<int> *>(&inverse)})
                        for (int j = 0; j < size; ++j) {
                            int mask = 0;
                            for (int k = 0; k < h - 1; ++k)
                                mask |= 1 << (*board)[(j + k) % size];
                            if (!shorter[odd_half::rotate(mask, j, size)])
                                return false;
                            mask |= 1 << (*board)[(j + h - 1) % size];
                            if (!longer[odd_half::rotate(mask, j, size)])
                                return false;
                        }
                    return true;
                };
                auto tail = [&](const std::vector<int> &p, int sign) {
                    if (fits(p)) {
                        require(sign == odd_half::sign_of(p), "Invalid walk sign");
                        ++seen[sign < 0];
                    }
                };
                Search<decltype(tail)> search(g, shorter, layout, 0, tail);
                search.run();
                std::vector<int> p(size);
                std::iota(p.begin(), p.end(), 0);
                do {
                    if (fits(p))
                        ++expected[odd_half::sign_of(p) < 0];
                } while (std::next_permutation(p.begin(), p.end()));
                require(expected == seen, "Small interval census disagrees");
                ++tests;
                labeled += seen[0] + seen[1];
            }
    }
    require(labeled > 0, "Empty small check");
    std::cout << "Exhaustive small signed layouts " << tests << " accepted labeled boards " << labeled
              << std::endl;
}
} // namespace interval_bins

int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--small") {
        interval_bins::small();
        return 0;
    }
    require(argc == 6, "Supply profiles, table directory, cap, first shift, last shift");
    int cap = std::stoi(argv[3]), first = std::stoi(argv[4]), last = std::stoi(argv[5]);
    require(cap >= 37 && cap <= 38 && first >= 0 && last <= 10 && first <= last, "Invalid bounds");
    auto prices = short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]), argv[2]);
    odd_half::Graph g(n, prices[1][cap % 2], cap);
    for (int s = first; s <= last; ++s) {
        interval_bins::Layout layout(n, {7, 14}, s, false);
        std::array<interval_bins::Count, 7> counts{};
        auto tail = [&](const std::vector<int> &pos, int sign) {
            if ((sign < 0) != bool(cap % 2))
                return;
            ++counts[0];
            Board x{};
            std::copy(pos.begin(), pos.end(), x.begin());
            auto method = travel::cover(x, cap, prices, charts, true);
            if (method != travel::Method::open) {
                ++counts[1 + int(method)];
                return;
            }
            if (reversals::extend(x, cap, prices, charts, 2))
                ++counts[4];
            else if (reversals::extend(x, cap, prices, charts, 3))
                ++counts[5];
            else {
                if (counts[6] < 8) {
                    std::cout << "Retained";
                    for (int v : x)
                        std::cout << ' ' << v;
                    std::cout << std::endl;
                }
                ++counts[6];
            }
        };
        interval_bins::Search<decltype(tail)> check(g, prices[0][cap % 2], layout, cap, tail);
        std::cout << "Start seven-site interval " << cap << ' ' << s << " origin " << check.origin
                  << " roots " << check.used_roots.size() << std::endl;
        check.run();
        std::cout << "Done seven-site interval " << cap << ' ' << s << " walks " << check.closed
                  << " counts";
        for (auto v : counts)
            std::cout << ' ' << v;
        std::cout << std::endl;
        require(counts[0] == std::accumulate(counts.begin() + 1, counts.end(), interval_bins::Count(0)),
                "Bad signed census");
        require(counts[6] == 0, "Uncertified physical board");
    }
}
