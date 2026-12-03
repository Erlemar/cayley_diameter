// Certify arbitrary labeled orders with two to five labels leaving an aligned cut.
// The only moves enumerated here are unit rotations of four consecutive sites.
#include <algorithm>
#define WRAPPED4_SHORT_INTERVAL_LIBRARY
#include "verify_short_interval_extensions.cpp"
#include <array>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <string>
#include <vector>

namespace {
using Byte = std::uint8_t;
using Word = std::uint64_t;
using Marks = std::array<int, 5>;
using CoreOrder = std::array<Byte, 10>;
using Board = std::array<Byte, 44>;
using Endpoint = std::array<Marks, 2>;
using Price = std::array<int, 4>;
int n = 21;
constexpr int paths_per_trip = 8;
int marks = 3;
std::vector<Marks> orders;
void set_mark_count(int r) {
    marks = r;
    Marks identity{};
    std::iota(identity.begin(), identity.begin() + r, 0);
    orders.clear();
    do { orders.push_back(identity); } while (std::next_permutation(identity.begin(), identity.begin() + r));
}
int site_mask(const Marks& sites) {
    int m = 0;
    for (int i = 0; i < marks; ++i) m |= 1 << sites[i];
    return m;
}

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
int population(int mask) { return __builtin_popcount(unsigned(mask)); }
Marks reorder(const Marks& sites, const Marks& order) {
    Marks v{};
    for (int i = 0; i < marks; ++i) v[i] = sites[order[i]];
    return v;
}

struct Core {
    int width, diameter;
    std::vector<CoreOrder> permutations;
    std::vector<int> inverse, high;
    std::vector<Byte> distance;
    std::vector<std::vector<int>> layers;
    std::vector<std::vector<Word>> high_translates;

    int rank(const CoreOrder& p) const {
        int used = 0, r = 0;
        for (int i = 0; i < width; ++i) {
            int bit = 1 << p[i];
            r = r * (width - i) + p[i] - population(used & (bit - 1));
            used |= bit;
        }
        return r;
    }
    int compose(int a, int b) const {
        CoreOrder result{};
        for (int i = 0; i < width; ++i) result[i] = permutations[a][permutations[b][i]];
        return rank(result);
    }

    explicit Core(int size) : width(size) {
        require(width >= 4 && width <= 10, "Unsupported core width");
        CoreOrder p{};
        std::iota(p.begin(), p.begin() + width, 0);
        do {
            permutations.push_back(p);
        } while (std::next_permutation(p.begin(), p.begin() + width));
        inverse.resize(permutations.size());
        distance.assign(permutations.size(), 255);
        for (std::size_t i = 0; i < permutations.size(); ++i) {
            for (int j = 0; j < width; ++j) p[permutations[i][j]] = j;
            inverse[i] = rank(p);
        }
        if (width < 6) {
            // A contiguous short interval may borrow neighbors on either side.
            // This padded nine-site word restores each borrowed label.
            Core ambient(9);
            for (std::size_t id = 0; id < permutations.size(); ++id) {
                for (int left = 0; left + width <= 9; ++left) {
                    CoreOrder padded{};
                    std::iota(padded.begin(), padded.end(), 0);
                    for (int j = 0; j < width; ++j) padded[left+j] = left + permutations[id][j];
                    distance[id] = std::min(distance[id], ambient.distance[ambient.rank(padded)]);
                }
            }
        } else {
            std::vector<int> queue{0};
            distance[0] = 0;
            for (std::size_t head = 0; head < queue.size(); ++head) {
                int here = queue[head];
                for (int j = 0; j + 4 <= width; ++j) for (int shift : {1, 3}) {
                    p = permutations[here];
                    std::rotate(p.begin() + j, p.begin() + j + shift, p.begin() + j + 4);
                    int next = rank(p);
                    if (distance[next] != 255) continue;
                    distance[next] = distance[here] + 1;
                    queue.push_back(next);
                }
            }
            require(queue.size() == permutations.size(), "Incomplete physical line BFS");
        }
        diameter = *std::max_element(distance.begin(), distance.end());
        layers.resize(diameter + 1);
        for (std::size_t i = 0; i < distance.size(); ++i) layers[distance[i]].push_back(int(i));
        for (int layer : {diameter, diameter - 1})
            high.insert(high.end(), layers[layer].begin(), layers[layer].end());
        high_translates.resize(permutations.size());
    }

    // Each even right translation acts on the two highest distance layers.
    const std::vector<Word>& translation(int shift) {
        require(distance[shift] % 2 == 0, "Different signs among shortest placement paths");
        auto& bits = high_translates[shift];
        if (bits.empty()) {
            bits.assign((high.size() + 63) / 64, 0);
            for (std::size_t i = 0; i < high.size(); ++i)
                if (distance[compose(high[i], shift)] >= diameter - 1)
                    bits[i / 64] |= Word(1) << (i % 64);
        }
        return bits;
    }

    // The maps come from paths from the desired endpoint to the input.
    // Inverting each path gives the source-trip maps. Relative to map 0
    // their translations are maps[0] * inverse(maps[i]).
    int improved_parities(const int* maps, int count) {
        if (count <= 1) return 0;
        auto remain = translation(0);
        for (int j = 1; j < count; ++j) {
            const auto& keep = translation(compose(maps[0], inverse[maps[j]]));
            bool any = false;
            for (std::size_t i = 0; i < remain.size(); ++i) {
                remain[i] &= keep[i];
                any |= remain[i] != 0;
            }
            if (!any) return 3;
        }
        int improved = 3;
        for (std::size_t i = 0; i < high.size(); ++i)
            if ((remain[i / 64] >> (i % 64)) & 1)
                improved &= ~(1 << (distance[high[i]] % 2));
        return improved;
    }
};

struct Trip { Byte moves = 255, saving = 0, sign = 0, improved = 0; };
struct Move { int next, action; };
struct Paths { std::array<int, paths_per_trip> maps{}; int count = 0; };

struct Placements {
    int width, cube;
    Core core;
    std::vector<Marks> subsets;
    int all_count = 0;
    std::vector<std::vector<Move>> edges;
    std::map<Marks, std::vector<Trip>> tables;
    std::map<Marks, std::vector<Paths>> paths;

    int encode(const Marks& t) const {
        int id = 0;
        for (int i = 0; i < marks; ++i) id = id * width + t[i];
        return id;
    }
    explicit Placements(int w, const std::set<int>& selected = {}) : width(w), cube(1), core(w - marks) {
        for (int i = 0; i < marks; ++i) cube *= w;
        edges.resize(cube);
        std::vector<Marks> all;
        for (int m = 0; m < (1 << w); ++m) if (population(m) == marks) {
            Marks sites{};
            int b = 0;
            for (int j = 0; j < w; ++j) if (m & (1 << j)) sites[b++] = j;
            all.push_back(sites);
            if (selected.empty() || selected.count(m)) subsets.push_back(sites);
        }
        all_count = int(all.size());
        for (const auto& sites : all) for (const auto& order : orders) {
            auto marked = reorder(sites, order);
            for (int at = 0; at + 4 <= w; ++at) for (int dir : {1, 3}) {
                auto move = [&](int i) { return at <= i && i < at + 4 ? at + (i - at + dir) % 4 : i; };
                Marks after{};
                for (int k = 0; k < marks; ++k) after[k] = move(marked[k]);
                if (after == marked) continue;
                std::vector<int> blank(w, -1);
                int next = 0;
                for (int i = 0; i < w; ++i)
                    if (std::find(marked.begin(), marked.begin()+marks, i) == marked.begin()+marks) blank[move(i)] = next++;
                CoreOrder action{};
                next = 0;
                for (int v : blank) if (v >= 0) action[next++] = v;
                edges[encode(marked)].push_back({encode(after), core.rank(action)});
            }
        }
    }

    const std::vector<Trip>& from(const Marks& goal) {
        auto found = tables.find(goal);
        if (found != tables.end()) return found->second;
        auto& result = tables[goal];
        result.resize(cube);
        int root = encode(goal);
        result[root].moves = 0;
        std::vector<std::array<int, paths_per_trip>> maps(cube);
        std::vector<int> sizes(cube);
        sizes[root] = 1;
        maps[root][0] = 0;
        std::vector<int> queue{root};
        for (std::size_t head = 0; head < queue.size(); ++head) {
            int here = queue[head];
            for (auto [next, action] : edges[here]) {
                int d = result[here].moves + 1;
                if (result[next].moves == 255) {
                    result[next].moves = d;
                    queue.push_back(next);
                }
                if (result[next].moves != d) continue;
                auto& opts = maps[next];
                for (int j = 0; j < sizes[here] && sizes[next] < paths_per_trip; ++j) {
                    int q = core.compose(maps[here][j], action);
                    auto end = opts.begin() + sizes[next];
                    if (std::find(opts.begin(), end, q) == end) opts[sizes[next]++] = q;
                }
            }
        }
        require(queue.size() == orders.size() * all_count, "Incomplete BFS of ordered marked sites");
        auto& stored = paths[goal];
        stored.resize(cube);
        for (int state : queue) {
            auto& trip = result[state];
            trip.improved = core.improved_parities(maps[state].data(), sizes[state]);
            trip.sign = core.distance[maps[state][0]] % 2;
            trip.saving = trip.improved == 3 ? 2 : ((trip.improved >> (core.diameter % 2)) & 1);
            stored[state] = {maps[state], sizes[state]};
        }
        return result;
    }

    // Sorting the endpoint positions merely renames the traveling labels.
    static Marks names(const Marks& goal) {
        Marks rename{};
        std::iota(rename.begin(), rename.begin()+marks, 0);
        std::sort(rename.begin(), rename.begin()+marks, [&](int a, int b) { return goal[a] < goal[b]; });
        return rename;
    }
    const Paths& choices(const Marks& start, const Marks& goal) const {
        auto rename = names(goal);
        return paths.at(reorder(goal, rename))[encode(reorder(start, rename))];
    }
    Trip price(const Marks& start, const Marks& goal) const {
        auto rename = names(goal);
        return tables.at(reorder(goal, rename))[encode(reorder(start, rename))];
    }
    std::vector<Trip> prices(const Marks& goal) {
        auto rename = names(goal);
        const auto& canonical = from(reorder(goal, rename));
        std::vector<Trip> result;
        result.reserve(subsets.size() * orders.size());
        for (const auto& s : subsets) for (const auto& h : orders)
            result.push_back(canonical[encode(reorder(reorder(s, h), rename))]);
        return result;
    }
};

// Unmarked ranks may be sorted for the full line diameter of their parity.
// With this allowance only the marked positions and the sign of each trip matter.
struct ParityPlacements {
    int width;
    std::vector<Marks> subsets;
    std::map<Marks, std::vector<Byte>> distances;
    explicit ParityPlacements(int w) : width(w) {
        for (int m = 0; m < (1 << w); ++m) if (population(m) == marks) {
            Marks s{};
            int k = 0;
            for (int i = 0; i < w; ++i) if (m & (1 << i)) s[k++] = i;
            subsets.push_back(s);
        }
    }
    int encode(const Marks& s) const {
        int id = 0;
        for (int i = 0; i < marks; ++i) id = width * id + s[i];
        return id;
    }
    static int orientation(const Marks& s) {
        int sign = 0;
        for (int i = 0; i < marks; ++i) {
            sign ^= s[i];
            for (int j = 0; j < i; ++j) sign ^= s[j] > s[i];
        }
        return sign & 1;
    }
    const std::vector<Byte>& table(const Marks& s) {
        auto result = distances.try_emplace(s);
        auto& d = result.first->second;
        if (!result.second) return d;
        int cube = 1;
        for (int i = 0; i < marks; ++i) cube *= width;
        d.assign(cube, 255);
        d[encode(s)] = 0;
        std::vector<Marks> queue{s};
        for (std::size_t head = 0; head < queue.size(); ++head) {
            Marks p = queue[head];
            int cost = d[encode(p)] + 1;
            for (int start = 0; start+4 <= width; ++start) for (int dir : {1,3}) {
                Marks v = p;
                for (int i = 0; i < marks; ++i) if (start <= p[i] && p[i] < start+4)
                    v[i] = start + (p[i]-start+dir)%4;
                int id = encode(v);
                if (d[id] != 255) continue;
                d[id] = cost;
                queue.push_back(v);
            }
        }
        require(queue.size() == subsets.size()*orders.size(), "Incomplete parity placement BFS");
        return d;
    }
    std::vector<Trip> prices(const Marks& goal) {
        auto rename = Placements::names(goal);
        const auto& d = table(reorder(goal,rename));
        std::vector<Trip> result;
        result.reserve(subsets.size()*orders.size());
        for (const auto& sites : subsets) for (const auto& order : orders) {
            auto p = reorder(sites,order);
            auto moves = d[encode(reorder(p,rename))];
            int sign = (moves ^ orientation(p) ^ orientation(goal)) & 1;
            result.push_back({moves,0,Byte(sign),0});
        }
        return result;
    }
};

struct Bridge { int first, second, turns; };
struct Bridges {
    std::vector<Bridge> rows;
    std::array<std::vector<Endpoint>, 2> endpoints;

    static bool contiguous(int width, const Marks& removed) {
        int lo = width, hi = -1;
        for (int i = 0; i < width; ++i)
            if (std::find(removed.begin(), removed.begin()+marks, i) == removed.begin()+marks) {
                lo = std::min(lo, i);
                hi = i;
            }
        return hi - lo + 1 == width - marks;
    }
    int add(int side, const Endpoint& shape) {
        auto& list = endpoints[side];
        auto found = std::find(list.begin(), list.end(), shape);
        int index = int(found - list.begin());
        if (found == list.end()) list.push_back(shape);
        return index;
    }

    Bridges(int width, int longest) {
        Board identity{};
        std::iota(identity.begin(), identity.end(), 0);
        std::set<Board> seen{identity};
        std::vector<Board> level{identity};
        std::set<std::array<Endpoint,2>> used;
        for (int depth = 1; depth <= longest; ++depth) {
            std::vector<Board> following;
            for (const Board& board : level)
                for (int boundary : {0, width}) for (int take = 1; take <= 3; ++take)
                    for (int direction : {1, 3}) {
                        int start = (n + boundary - take) % n;
                        Board next = board;
                        for (int j = 0; j < 4; ++j)
                            next[(start + j) % n] = board[(start + (j + direction) % 4) % n];
                        int outside = int(std::count_if(next.begin(), next.begin() + width,
                                                        [=](int x) { return x >= width; }));
                        if (outside + longest - depth < marks || !seen.insert(next).second) continue;
                        following.push_back(next);
                        if (outside != marks) continue;
                        // Retained labels stay in their relative order on each arc.
                        std::array<int,2> last{-1,-1};
                        bool ordered = true;
                        for (int j = 0; j < n; ++j) {
                            int side = j >= width;
                            if (side != int(next[j] >= width)) continue;
                            if (next[j] < last[side]) ordered = false;
                            last[side] = next[j];
                        }
                        if (!ordered) continue;
                        // For each departing group, list its old positions and the
                        // new positions of the same names in the opposite arc.
                        std::array<Endpoint,2> transfer{};
                        std::array<int,2> counts{};
                        for (int i = 0; i < n; ++i) {
                            int j = int(std::find(next.begin(), next.end(), i) - next.begin());
                            int side = i >= width;
                            if (side == int(j >= width)) continue;
                            int k = counts[side]++;
                            transfer[side][0][k] = i - side * width;
                            transfer[side][1][k] = j - (1 - side) * width;
                        }
                        require(counts[0] == marks && counts[1] == marks, "Incorrect exchange");
                        if (!contiguous(width, transfer[0][0]) && !contiguous(width, transfer[1][1])) continue;
                        if (!contiguous(n - width, transfer[1][0]) && !contiguous(n - width, transfer[0][1])) continue;
                        if (used.insert(transfer).second)
                            rows.push_back({add(0, transfer[0]), add(1, transfer[1]), depth});
                    }
            level.swap(following);
        }
        require(!rows.empty(), "No physical exchange");
    }
};

using Profile = std::array<std::int8_t, 4>;

struct Groups {
    int columns, rows;
    std::vector<Profile> profiles;
    std::vector<std::uint32_t> option_starts;
    std::vector<std::uint16_t> parity_options;
    struct Choices {
        const std::uint16_t* first;
        const std::uint16_t* last;
        const std::uint16_t* begin() const { return first; }
        const std::uint16_t* end() const { return last; }
        int operator[](int i) const { return first[i]; }
    };
    Choices options(int row, int column) const {
        auto k = std::size_t(column) * rows + row;
        return {parity_options.data() + option_starts[k], parity_options.data() + option_starts[k+1]};
    }
    const Profile& at(int row, int column) const { return profiles[row * columns + column]; }

    template<class Trips>
    Groups(Trips& a, Trips& b, const std::vector<Endpoint>& endpoints, bool backward)
        : columns(int(endpoints.size())), rows(int(a.subsets.size() * b.subsets.size() * orders.size())),
          profiles(std::size_t(columns) * rows), option_starts(profiles.size() + 1) {
        for (int i = 0; i < columns; ++i) {
            std::vector<std::vector<Trip>> starts(orders.size()), ends(orders.size());
            for (int j = 0; j < int(orders.size()); ++j) {
                starts[j] = a.prices(reorder(endpoints[i][0], orders[j]));
                ends[j] = b.prices(reorder(endpoints[i][1], orders[j]));
            }
            int row = 0;
            for (int si = 0; si < int(a.subsets.size()); ++si) for (int ti = 0; ti < int(b.subsets.size()); ++ti)
                for (int match = 0; match < int(orders.size()); ++match) {
                    int s = si * orders.size(), t = ti * orders.size() + match;
                    option_starts[std::size_t(i)*rows + row] = parity_options.size();
                    auto& profile = profiles[std::size_t(row++)*columns + i];
                    std::array<Byte,64> packed;
                    packed.fill(255);
                    profile.fill(100);
                    for (int j = 0; j < int(orders.size()); ++j) {
                        Trip left = starts[j][s], right = ends[j][t];
                        int base = left.moves + right.moves;
                        auto first_arc = backward ? right : left, second_arc = backward ? left : right;
                        int type = first_arc.sign | (second_arc.sign << 1) |
                                   (first_arc.improved << 2) | (second_arc.improved << 4);
                        packed[type] = std::min<int>(packed[type],base);
                        for (int assigned = 0; assigned < 4; ++assigned) {
                            int c = base;
                            if (assigned & (backward ? 2 : 1)) c -= left.saving;
                            if (assigned & (backward ? 1 : 2)) c -= right.saving;
                            require(c >= -4 && c < 100, "Invalid placement cost");
                            profile[assigned] = std::min<int>(profile[assigned], c);
                        }
                    }
                    auto begin = parity_options.size();
                    for (int t = 0; t < 64; ++t) if (packed[t] < 255)
                        parity_options.push_back(std::uint16_t((int(packed[t]) << 6) + t));
                    std::sort(parity_options.begin()+begin, parity_options.end());
                }
            require(row == rows, "Incomplete crossing group");
        }
        require(parity_options.size() <= UINT32_MAX, "Too many placement options");
        option_starts.back() = parity_options.size();
    }
};

// Intersect the sets of second groups still above each allowance.
// A row is one placement at each end and one bijection of its traveling labels.
struct Threshold { std::vector<Word> bits; int count = 0; };
struct Column { int lo, hi; std::vector<Threshold> allowed; };
struct GroupIndex {
    int count, words;
    std::vector<Column> tests;
    explicit GroupIndex(const Groups& right) : count(right.rows), words((count + 63) / 64),
                                                tests(4 * right.columns) {
        for (int j = 0; j < right.columns; ++j) for (int f = 0; f < 4; ++f) {
            auto& c = tests[4*j+f];
            c.lo = 100;
            c.hi = -100;
            for (int i = 0; i < count; ++i) {
                int cost = right.at(i,j)[f];
                c.lo = std::min(c.lo,cost);
                c.hi = std::max(c.hi,cost);
            }
            c.allowed.resize(c.hi - c.lo);
            for (auto& v : c.allowed) v.bits.assign(words, 0);
            for (int i = 0; i < count; ++i) {
                int slot = right.at(i,j)[f] - c.lo - 1;
                if (slot >= 0) c.allowed[slot].bits[i/64] |= Word(1) << (i%64);
            }
            for (int k = int(c.allowed.size()) - 1; k >= 0; --k) {
                auto& row = c.allowed[k];
                for (int i = 0; i < words; ++i) {
                    if (k + 1 < int(c.allowed.size())) row.bits[i] |= c.allowed[k+1].bits[i];
                    row.count += __builtin_popcountll(row.bits[i]);
                }
            }
        }
    }

    std::uint64_t survivors(const Groups& left, int row, const Bridges& bridges, int allowance,
                            std::vector<int>& limits, std::vector<const Threshold*>& active,
                            std::vector<Word>& bits, std::vector<int>& nonempty) const {
        std::fill(limits.begin(), limits.end(), -100);
        for (const auto& bridge : bridges.rows) {
            const auto& cost = left.at(row, bridge.first);
            for (int f = 0; f < 4; ++f) {
                // Each core takes its saving from exactly one of its two trips.
                int id = 4 * bridge.second + (3 ^ f);
                limits[id] = std::max(limits[id], allowance - bridge.turns - cost[f]);
            }
        }
        active.clear();
        for (std::size_t i = 0; i < tests.size(); ++i) {
            if (limits[i] >= tests[i].hi) return 0;
            if (limits[i] >= tests[i].lo) active.push_back(&tests[i].allowed[limits[i]-tests[i].lo]);
        }
        if (active.empty()) {
            nonempty.resize(words);
            std::iota(nonempty.begin(), nonempty.end(), 0);
            std::fill(bits.begin(), bits.end(), ~Word(0));
            if (count % 64) bits.back() = (Word(1) << (count % 64)) - 1;
            return count;
        }
        std::sort(active.begin(), active.end(), [](const Threshold* a, const Threshold* b) {
            return a->count < b->count;
        });
        nonempty.clear();
        for (int j = 0; j < words; ++j)
            if ((bits[j] = active.front()->bits[j])) nonempty.push_back(j);
        for (std::size_t i = 1; i < active.size() && !nonempty.empty(); ++i) {
            int keep = 0;
            for (int j : nonempty)
                if ((bits[j] &= active[i]->bits[j])) nonempty[keep++] = j;
            nonempty.resize(keep);
        }
        std::uint64_t left_count = 0;
        for (int j : nonempty) left_count += __builtin_popcountll(bits[j]);
        return left_count;
    }
};


struct ParityRoutes {
    Byte covers[7][64][64]{};
    ParityRoutes(int diameter_a, int diameter_b) {
        for (int x = 0; x < 64; ++x) for (int y = 0; y < 64; ++y) {
            int improved_a = (x | y) >> 2 & 3, improved_b = (x | y) >> 4;
            for (int p = 0; p < 4; ++p) {
                int signs = (p ^ x ^ y) & 3, a = signs & 1, b = signs >> 1;
                int gain = ((diameter_a - a) & 1) + ((diameter_b - b) & 1);
                gain += 2 * ((improved_a >> a & 1) + (improved_b >> b & 1));
                for (int g = 0; g <= gain; ++g) covers[g][x][y] |= 1 << p;
            }
        }
    }
    bool all(const Groups& first, int i, const Groups& second, int j,
             const Bridges& bridges, int allowance, int required = 15) const {
        int covered = 0;
        for (const auto& bridge : bridges.rows) {
            const auto& left = first.options(i,bridge.first);
            const auto& right = second.options(j,bridge.second);
            for (auto u : left) {
                int base = bridge.turns + (u >> 6) - allowance;
                if (base + (right[0] >> 6) > 6) break;
                for (auto v : right) {
                    int need = base + (v >> 6);
                    if (need > 6) break;
                    if (need <= 0) return true;
                    covered |= covers[need][u & 63][v & 63];
                    if ((covered & required) == required) return true;
                }
            }
        }
        return false;
    }
};

struct NamedGroup { Marks first, last; };
int marked_sign(const NamedGroup& out, const NamedGroup& in) {
    return (marks ^ ParityPlacements::orientation(out.first) ^ ParityPlacements::orientation(out.last)
                  ^ ParityPlacements::orientation(in.first) ^ ParityPlacements::orientation(in.last)) & 1;
}

void verify_marked_signs() {
    auto check = [](const std::vector<int>& board, int width) {
        auto inversions = [](const std::vector<int>& row) {
            int sign = 0;
            for (int i = 0; i < int(row.size()); ++i)
                for (int j = 0; j < i; ++j) sign ^= row[j] > row[i];
            return sign;
        };
        marks = std::count_if(board.begin(), board.begin()+width, [&](int x) { return x >= width; });
        if (marks > 5) return false;
        NamedGroup groups[2]{};
        int next[2]{};
        std::vector<int> core[2];
        for (int i = 0; i < int(board.size()); ++i) {
            int side = i >= width, dest = board[i] >= width;
            if (side == dest) core[side].push_back(board[i]);
            else {
                int j = next[side]++;
                groups[side].first[j] = i - width*side;
                groups[side].last[j] = board[i] - width*dest;
            }
        }
        require((marked_sign(groups[0],groups[1]) ^ inversions(core[0]) ^ inversions(core[1]))
                == inversions(board), "Marked and physical signs differ");
        return true;
    };
    std::uint64_t cases = 0, large = 0;
    for (int size = 4; size <= 9; ++size) {
        std::vector<int> board(size);
        std::iota(board.begin(),board.end(),0);
        do {
            for (int w = 2; w <= size-2; ++w) cases += check(board,w);
        } while (std::next_permutation(board.begin(),board.end()));
    }
    std::vector<int> board(21);
    std::iota(board.begin(),board.end(),0);
    std::mt19937 rng(21);
    for (int k = 0; k < 10000; ++k) {
        std::shuffle(board.begin(),board.end(),rng);
        for (int w : {9,10}) large += check(board,w);
    }
    std::cout << "Compared physical and retained signs on " << cases << " small cuts and "
              << large << " additional 21-site cuts." << std::endl;
}

NamedGroup decode(int id, const Placements& a, const Placements& b) {
    int order = id % orders.size();
    id /= orders.size();
    return {a.subsets.at(id / b.subsets.size()), reorder(b.subsets.at(id % b.subsets.size()), orders[order])};
}

struct Route {
    int cost, upper_b;
    const Paths *source_a, *target_a, *source_b, *target_b;
};

using Board21 = std::array<Byte,21>;
int cyclic21(int x) { return (x+42)%21; }

Board21 representative(const Board21& board) {
    Board21 best = board, inverse{};
    for (int i=0; i<21; ++i) inverse[board[i]] = i;
    for (const auto& base : {board,inverse}) for (int j=0; j<21; ++j) for (int dir : {-1,1}) {
        Board21 v{};
        for (int i=0; i<21; ++i) v[i] = cyclic21(dir*(int(base[cyclic21(j+dir*i)])-j));
        best = std::min(best,v);
    }
    return best;
}

std::set<Board21> even_words;
std::atomic<std::uint64_t> other_cuts{0}, explicit_boards{0};
void read_even_words(const std::string& path) {
    std::ifstream input(path);
    require(bool(input),"Cannot open the 21-site two-crossing words");
    std::string line;
    while (std::getline(input,line)) {
        if (line.empty() || line[0]=='#') continue;
        std::istringstream row(line);
        Board21 x{};
        int mask = 0;
        for (auto& site : x) {
            int k;
            require(bool(row>>k) && 0<=k && k<21 && !(mask&(1<<k)),"Invalid labeled word input");
            site = k;
            mask |= 1<<k;
        }
        auto y = x;
        int length;
        require(bool(row>>length) && 0<=length && length<=34,"Invalid two-crossing word length");
        for (int i=0; i<length; ++i) {
            int g;
            require(bool(row>>g) && g && -21<=g && g<=21,"Invalid four-turn generator");
            int s=std::abs(g)-1, d=g>0?1:3;
            Board21 old=y;
            for (int j=0; j<4; ++j) y[(s+j)%21]=old[(s+(j+d)%4)%21];
        }
        std::string junk;
        require(!(row>>junk) && std::is_sorted(y.begin(),y.end()),"Unsorted 21-site endpoint");
        require(even_words.insert(representative(x)).second,"Repeated word orbit");
    }
    require(!even_words.empty(),"Empty word bank");
}

Board21 physical_board(const Placements& a,const Placements& b,const NamedGroup& x,
                       const NamedGroup& y,int first,int second) {
    Board21 board{};
    board.fill(255);
    int targets=(1<<21)-1;
    for (int k=0; k<marks; ++k) {
        board[x.first[k]]=a.width+x.last[k];
        board[a.width+y.first[k]]=y.last[k];
        targets ^= (1<<board[x.first[k]]) | (1<<board[a.width+y.first[k]]);
    }
    for (int side : {0,1}) {
        const auto& arc=side?b:a;
        int start=side?a.width:0, order=side?second:first;
        std::vector<int> from,to;
        for (int i=start; i<start+arc.width; ++i) {
            if (board[i]==255) from.push_back(i);
            if (targets&(1<<i)) to.push_back(i);
        }
        for (int j=0; j<arc.width-marks; ++j)
            board[from[j]]=to[arc.core.permutations[order][j]];
    }
    return board;
}

int physical_sign(const Board21& board) {
    int sign=0;
    for (int i=0; i<21; ++i) for (int j=0; j<i; ++j) sign^=board[j]>board[i];
    return sign;
}

bool even_terminal(const Board21& board) {
    if (physical_sign(board)) return true;
    for (int j=0; j<21; ++j) for (int w : {9,10}) {
        int m=0, arc=(1<<w)-1;
        for (int i=0; i<w; ++i) m |= 1<<cyclic21(int(board[(j+i)%21])-j);
        bool covered=population(m & ~arc)<=1;
        for (int s=-3; s<=3; ++s) covered |= m==short_intervals::rotate_right(arc,cyclic21(s));
        if (covered) { ++other_cuts; return true; }
    }
    if (!even_words.count(representative(board))) return false;
    ++explicit_boards;
    return true;
}

std::array<short_intervals::Prices,2> extra_cut_prices;
int extra_cut_cap = -1;
std::atomic<std::uint64_t> extra_cut_boards{0};
bool certified_terminal_cut(const Board21& board) {
    int sign = physical_sign(board);
    if (sign != (extra_cut_cap&1)) return true;
    Board21 inverse{};
    for (int i = 0; i < 21; ++i) inverse[board[i]] = i;
    for (const Board21* x : std::array<const Board21*,2>{&board,&inverse}) {
        for (int w : {9,10}) for (int t = 0; t < 21; ++t) {
            int m = 0;
            for (int j = 0; j < w; ++j) m |= 1 << cyclic21(int((*x)[(t+j)%21])-t);
            if (extra_cut_prices[w-9][sign][m] <= extra_cut_cap) {
                ++extra_cut_boards;
                return true;
            }
        }
    }
    return false;
}

int local_cost(const Core& core, int y, const Paths& source, const Paths& target, int stop) {
    int best = core.diameter;
    for (int j = 0; j < source.count; ++j) {
        int base = core.compose(y, core.inverse[source.maps[j]]);
        for (int k = 0; k < target.count; ++k) {
            int q = core.compose(target.maps[k], base);
            best = std::min<int>(best, core.distance[q]);
            if (best <= stop) return best;
        }
    }
    return best;
}

bool check_cores(const Placements& a, const Placements& b, const Bridges& bridges,
                 int outbound, int inbound, int cap, std::uint64_t& exact_pairs,
                 int required = 15) {
    auto x = decode(outbound, a, b), y = decode(inbound, b, a);
    std::vector<Route> routes;
    for (const auto& bridge : bridges.rows) {
        const auto& ab = bridges.endpoints[0][bridge.first];
        const auto& ba = bridges.endpoints[1][bridge.second];
        for (const Marks& p : orders) for (const Marks& q : orders) {
            auto as = reorder(ab[0], p), bt = reorder(ab[1], p);
            auto bs = reorder(ba[0], q), at = reorder(ba[1], q);
            auto i = a.price(x.first, as), j = b.price(x.last, bt);
            auto k = b.price(y.first, bs), l = a.price(y.last, at);
            routes.push_back({bridge.turns + i.moves + j.moves + k.moves + l.moves,
                              b.core.diameter - std::max(j.saving, k.saving),
                              &a.choices(x.first, as), &a.choices(y.last, at),
                              &b.choices(y.first, bs), &b.choices(x.last, bt)});
        }
    }
    std::sort(routes.begin(), routes.end(), [](const Route& u, const Route& v) {
        return u.cost + u.upper_b < v.cost + v.upper_b;
    });
    const auto& start = routes.front();
    int small_cut = std::max(0, cap - start.cost - start.upper_b + 1);
    for (int layer = small_cut; layer <= a.core.diameter; ++layer) for (int q0 : a.core.layers[layer]) {
        int first = a.core.compose(a.core.inverse[start.target_a->maps[0]],
                                   a.core.compose(q0, start.source_a->maps[0]));
        // A single route may already work with every order in the other arc.
        bool all = false;
        for (const auto& r : routes) {
            int budget = cap - r.cost - r.upper_b;
            if (budget < 0) break;
            if (local_cost(a.core, first, *r.source_a, *r.target_a, budget) <= budget) {
                all = true;
                break;
            }
        }
        if (all) continue;

        // Use one route to list all possible failures at a known remaining
        // line budget. Its first paths give a bijection of the larger core.
        int best_budget = -100;
        const Route* seed = nullptr;
        std::vector<int> bounds;
        for (const auto& r : routes) {
            int budget = cap - r.cost - local_cost(a.core, first, *r.source_a, *r.target_a, -1);
            bounds.push_back(budget);
            if (budget > best_budget) { best_budget = budget; seed = &r; }
        }
        require(seed != nullptr, "No route for a residual pattern");
        for (int d = std::max(0, best_budget + 1); d <= b.core.diameter; ++d) for (int q : b.core.layers[d]) {
            int other = b.core.compose(b.core.inverse[seed->target_b->maps[0]],
                                       b.core.compose(q, seed->source_b->maps[0]));
            int signs = (a.core.distance[first] & 1) | ((b.core.distance[other] & 1) << 1);
            if (!(required & (1 << signs))) continue;
            ++exact_pairs;
            bool ok = false;
            for (std::size_t i = 0; i < routes.size() && !ok; ++i) {
                const auto& r = routes[i];
                ok = bounds[i] >= 0 &&
                     local_cost(b.core, other, *r.source_b, *r.target_b, bounds[i]) <= bounds[i];
            }
            if (!ok) {
                if (extra_cut_cap < 0 && even_words.empty()) return false;
                auto board = physical_board(a,b,x,y,first,other);
                if (extra_cut_cap >= 0 && certified_terminal_cut(board)) continue;
                if (even_words.empty() || !even_terminal(board)) return false;
            }
        }
    }
    return true;
}

bool verify(int width, int cap, int longest, bool indexed_cut = false, bool use_four = false) {
    require(n == 21 ? (width == 9 || width == 10) : width == n/2, "Invalid arc width");
    require(longest >= marks && longest <= 7, "Exchange length out of range");
    const bool sparse = (marks != 3 || indexed_cut) && n == 21;
    int physical_cap = cap;
    std::vector<std::pair<int,int>> hard;
    std::set<int> selected_a, selected_b;
    if (sparse) {
        // (504) and (515), followed by the already certified r=3 row of (550).
        int arc = (1 << width) - 1, size = 1 << n;
        auto prices = [&]() {
            if (use_four) {
                extra_cut_prices = short_intervals::after_four_crossings();
                extra_cut_cap = cap;
                return extra_cut_prices[width-9];
            }
            if (indexed_cut) {
                auto p = short_intervals::crossing_seeds(width);
                short_intervals::propagate(p,width);
                return p;
            }
            auto p = short_intervals::known_prices(width);
            int previous = width == 9 ? 37 : 36;
            for (int m = 0; m < size; ++m) if (population(m)==width && population(m&~arc)==3)
                for (int sign : {0,1})
                    p[sign][m] = std::min<int>(p[sign][m],previous-((previous-sign)&1));
            short_intervals::propagate(p,width);
            return p;
        }();
        for (int m = 0; m < size; ++m) if (population(m) == width && population(m & ~arc) == marks &&
                                              prices[cap%2][m] > cap) {
            int a = arc & ~m, b = m >> width;
            hard.emplace_back(a,b);
            selected_a.insert(a);
            selected_b.insert(b);
        }
        if (hard.empty()) { std::cout << "All source masks covered at " << cap << std::endl; return true; }
        // Each physical word has the parity of its input permutation.
        // A uniform allowance one above the stated same-sign cap suffices.
        ++cap;
    }
    // A few surviving mask pairs are cheaper to enumerate directly.
    if (use_four && hard.size() <= 300) indexed_cut = false;
    Placements a(width, selected_a), b(n - width, selected_b);
    Bridges bridges(width, longest);
    Groups outbound(a, b, bridges.endpoints[0], false), inbound(b, a, bridges.endpoints[1], true);
    int a_count = int(a.subsets.size()), b_count = int(b.subsets.size());
    std::vector<int> hard_ids;
    if (sparse) {
        std::map<int,int> ai,bi;
        for (int i = 0; i < int(a.subsets.size()); ++i) ai[site_mask(a.subsets[i])] = i;
        for (int i = 0; i < int(b.subsets.size()); ++i) bi[site_mask(b.subsets[i])] = i;
        for (auto& [x,y] : hard) { x = ai.at(x); y = bi.at(y); }
        if (indexed_cut) {
            hard_ids.assign(a_count * b_count, -1);
            for (int i = 0; i < int(hard.size()); ++i)
                hard_ids[hard[i].first*b_count + hard[i].second] = i;
        }
    }
    if (sparse && !indexed_cut) {
        ParityRoutes parity(a.core.diameter,b.core.diameter);
        int allowance = cap - a.core.diameter - b.core.diameter, z = orders.size();
        std::atomic<int> next_mask{0};
        std::atomic<std::uint64_t> tested{0}, joint{0}, missed{0}, pairs{0};
        auto worker = [&]() {
            std::uint64_t checks = 0, after = 0, failed = 0, exact = 0;
            for (;;) {
                int i = next_mask++;
                if (i >= int(hard.size())) break;
                auto [s,u] = hard[i];
                // Inversion exchanges the two masks and preserves the word metric.
                for (int j = i; j < int(hard.size()); ++j) {
                    auto [t,v] = hard[j];
                    int first = (s*int(b.subsets.size())+v)*z, second = (u*int(a.subsets.size())+t)*z;
                    for (int p = 0; p < z; ++p) for (int q = 0; q < z; ++q) {
                        ++checks;
                        if (parity.all(outbound,first+p,inbound,second+q,bridges,allowance)) continue;
                        ++after;
                        if (!check_cores(a,b,bridges,first+p,second+q,cap,exact)) ++failed;
                    }
                }
            }
            tested += checks; joint += after; missed += failed; pairs += exact;
        };
        std::array<std::thread,3> threads;
        for (auto& t : threads) t = std::thread(worker);
        worker();
        for (auto& t : threads) t.join();
        std::cout << "Width " << width << " outgoing " << marks << " budget " << physical_cap
                  << " masks " << hard.size() << " exchange types " << bridges.rows.size()
                  << " tested " << tested << " pending after parity " << joint
                  << " individually checked " << pairs << " uncovered " << missed << std::endl;
        return missed == 0;
    }
    GroupIndex index(inbound);
    ParityRoutes parity(a.core.diameter, b.core.diameter);
    int allowance = cap - a.core.diameter - b.core.diameter;
    std::atomic<int> next{0};
    std::atomic<std::uint64_t> survivors{0}, after_parity{0}, open{0}, exact_pairs{0};
    auto worker = [&]() {
        std::vector<int> limits(index.tests.size()), nonempty;
        std::vector<Word> bits(index.words);
        std::vector<const Threshold*> active;
        std::uint64_t scalar = 0, joint = 0, missed = 0, pairs = 0;
        for (;;) {
            int first = next.fetch_add(16);
            if (first >= outbound.rows) break;
            for (int i = first; i < std::min(first + 16, outbound.rows); ++i) {
                auto left = index.survivors(outbound, i, bridges, allowance, limits, active, bits, nonempty);
                if (!indexed_cut) scalar += left;
                if (!left) continue;
                for (int j : nonempty) for (Word v = bits[j]; v; v &= v - 1) {
                    int other = 64*j + __builtin_ctzll(v);
                    int required = 15;
                    if (indexed_cut) {
                        int x = i / orders.size(), y = other / orders.size();
                        int source = hard_ids[(x/b_count)*b_count + y/a_count];
                        int target = hard_ids[(y%a_count)*b_count + x%b_count];
                        if (source < 0 || target < source) continue;
                        ++scalar;
                        const auto out = decode(i,a,b), in = decode(other,b,a);
                        int base = marked_sign(out,in);
                        // The two candidate retained sign pairs have XOR
                        // equal to the board's sign minus the marked-block sign.
                        required = (base ^ (physical_cap & 1)) ? 6 : 9;
                    }
                    if (parity.all(outbound, i, inbound, other, bridges, allowance, required)) continue;
                    ++joint;
                    if (!check_cores(a, b, bridges, i, other, cap, pairs, required)) ++missed;
                }
            }
        }
        survivors += scalar;
        after_parity += joint;
        open += missed;
        exact_pairs += pairs;
    };
    std::array<std::thread,3> threads;
    for (auto& t : threads) t = std::thread(worker);
    worker();
    for (auto& t : threads) t.join();
    if (indexed_cut) {
        auto cases = std::uint64_t(hard.size()) * (hard.size()+1) / 2 * orders.size() * orders.size();
        std::cout << "Width " << width << " outgoing " << marks << " same-sign budget " << physical_cap
                  << " surviving masks " << hard.size() << " matched assignments " << cases
                  << " exchange types " << bridges.rows.size() << " after uniform prices " << survivors
                  << " after required signs " << after_parity << " larger-core candidates " << exact_pairs
                  << " uncovered " << open << std::endl;
        return open == 0;
    }
    std::cout << "Width " << width << ", core diameters " << a.core.diameter << " and " << b.core.diameter
              << ", physical exchange types " << bridges.rows.size() << ", labeled crossing patterns "
              << std::uint64_t(outbound.rows) * inbound.rows << ", patterns after uniform prices " << survivors
              << ", patterns after parity prices " << after_parity
              << ", individual large-core candidates " << exact_pairs << ", uncovered at " << cap
              << " turns " << open << std::endl;
    return open == 0;
}

bool verify_parity_bound(int width, int cap, int longest) {
    ParityPlacements a(width), b(n-width);
    Bridges bridges(width,longest);
    Groups outbound(a,b,bridges.endpoints[0],false), inbound(b,a,bridges.endpoints[1],true);
    auto radius = [](int w) { return (w*(w-1)/2+4)/3; };
    int da = radius(width-marks), db = radius(n-width-marks);
    int allowance = cap-da-db;
    GroupIndex index(inbound);
    ParityRoutes parity(da,db);
    std::vector<int> limits(index.tests.size()), nonempty;
    std::vector<const Threshold*> active;
    std::vector<Word> bits(index.words);
    std::uint64_t preliminary = 0, missed = 0;
    for (int i = 0; i < outbound.rows; ++i) {
        auto left = index.survivors(outbound,i,bridges,allowance,limits,active,bits,nonempty);
        preliminary += left;
        if (!left) continue;
        for (int j : nonempty) for (Word v = bits[j]; v; v &= v-1)
            if (!parity.all(outbound,i,inbound,64*j+__builtin_ctzll(v),bridges,allowance)) ++missed;
    }
    std::cout << "Size " << n << " outgoing " << marks << " budget " << cap
              << " exchange types " << bridges.rows.size() << " matched configurations "
              << std::uint64_t(outbound.rows)*inbound.rows << " after uniform prices " << preliminary
              << " uncovered " << missed << std::endl;
    return missed == 0;
}
}

#ifndef WRAPPED4_BRIDGE_LIBRARY
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--check-marked-signs") {
        verify_marked_signs();
        return 0;
    }
    if (argc == 6 && (std::string(argv[1]) == "--aligned-21" || std::string(argv[1]) == "--after-four-21")) {
        bool later = std::string(argv[1]) == "--after-four-21";
        int r = std::stoi(argv[2]), w = std::stoi(argv[3]), cap = std::stoi(argv[4]);
        require(2 <= r && r <= (later ? 5 : 4) && (w == 9 || w == 10) && 0 <= cap && cap <= 41,
                "Invalid indexed 21-site cut");
        set_mark_count(r);
        bool ok = verify(w,cap,std::stoi(argv[5]),true,later);
        if (extra_cut_boards) std::cout << "Boards certified at another cut " << extra_cut_boards << std::endl;
        return ok ? 0 : 1;
    }
    if (argc==3 && std::string(argv[1])=="--two-21-words") {
        set_mark_count(2);
        read_even_words(argv[2]);
        bool ok=verify(10,34,4);
        std::cout<<"Alternative cuts "<<other_cuts<<" boards using words "<<explicit_boards
                 <<" verified word orbits "<<even_words.size()<<std::endl;
        return ok?0:1;
    }
    if (argc == 7 && std::string(argv[1]) == "--balanced") {
        int r = std::stoi(argv[2]);
        n = std::stoi(argv[3]);
        int budget = std::stoi(argv[4]), depth = std::stoi(argv[5]);
        std::string mode = argv[6];
        require(2 <= r && r <= 3 && 22 <= n && n <= 44, "Invalid balanced-cut size");
        require(r <= depth && depth <= 7 && 0 <= budget && budget <= (n*n+15)/12, "Invalid budget");
        set_mark_count(r);
        if (mode == "parity") return verify_parity_bound(n/2,budget,depth) ? 0 : 1;
        require(mode == "layers" && (n+1)/2-r <= 10, "Use parity or available exact line layers");
        return verify(n/2,budget,depth) ? 0 : 1;
    }
    // Three arguments retain the original three-label verification. Four
    // arguments specify the number of crossing labels explicitly.
    if (argc != 4 && argc != 5) {
        std::cerr << "Usage: verify_crossings [marks] width budget longest_exchange\n";
        return 2;
    }
    const int first = argc == 5 ? 2 : 1;
    const int r = argc == 5 ? std::stoi(argv[1]) : 3;
    require(2 <= r && r <= 5, "Use two to five marks");
    set_mark_count(r);
    const int budget = std::stoi(argv[first + 1]);
    require(0 <= budget && budget <= 41, "Invalid physical budget");
    return verify(std::stoi(argv[first]), budget, std::stoi(argv[first + 2])) ? 0 : 1;
}
#endif
