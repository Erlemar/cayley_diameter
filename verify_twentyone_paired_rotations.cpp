// Certify that two destination rotations cannot both exceed their physical budget.
#include "twentyone_signed_window_screen.hpp"
#include <unordered_map>
#include <queue>
#include <numeric>
#include <tuple>
#include <string>
#include <set>
using namespace std;
bool covered_sharp_board(const int *, int);
namespace {
struct Jump {
    int from, to, z;
    vector<int> after;
};
struct TriplePath {
    int a, b, c;
};
// Consecutive omissions at ranks -1, h-1, 2h-1, ... determine the four marks.
// A vertex is a path of three directed omissions in the common graph.
struct Overlap {
    const SignedWindowScreen &screen;
    const Graph &g;
    int cap;
    vector<int> shifts;
    vector<array<int, 21>> shifted;
    vector<vector<int>> out;
    vector<Jump> jumps;
    vector<TriplePath> states;
    vector<vector<int>> links, reverse;
    vector<int> ins, outs;
    const int n, h;
    int mod(int x) const {
        return (x + 3 * n) % n;
    }
    uint64_t key(int a, int b, int c) const {
        return ((uint64_t(jumps[a].from) * n + jumps[a].z) * n + jumps[b].z) * n + jumps[c].z;
    }
    Overlap(const SignedWindowScreen &input, int budget, int set)
        : screen(input), g(input.g), cap(budget), shifted(g.nodes.size()), out(g.nodes.size()), n(g.n),
          h(g.h) {
        for (int i = 0; i < n; ++i)
            if (set & (1 << i))
                shifts.push_back(i);
        for (int i = 0; i < int(g.nodes.size()); ++i) {
            const auto &v = g.nodes[i];
            int options = v.edge[0].sites;
            for (int s : shifts) {
                int j = screen.id[g.relative(v.mask, mod(-s))];
                shifted[i][s] = j;
                if (j < 0) {
                    options = 0;
                    continue;
                }
                options &= g.relative(g.nodes[j].edge[0].sites, s);
            }
            for (int bits = options; bits;) {
                int z = next(bits);
                out[i].push_back(int(jumps.size()));
                jumps.push_back({i, v.edge[0].dest[z], z, {}});
            }
        }
        for (auto &e : jumps)
            for (int j : out[e.to]) {
                const auto &b = jumps[j];
                if (e.z == mod(b.z + h))
                    continue;
                bool ok = true;
                for (int s : shifts) {
                    int i = shifted[e.to][s], previous = mod(e.z + s - h), current = mod(b.z + s);
                    if (i < 0 || (screen.trace.by_vertex[i][0].forbidden[current] & (1 << previous))) {
                        ok = false;
                        break;
                    }
                }
                if (ok)
                    e.after.push_back(j);
            }
        // Store each three-step path once. The start and its three omissions determine all targets.
        unordered_map<uint64_t, int> ids;
        for (int a = 0; a < int(jumps.size()); ++a)
            for (int b : jumps[a].after)
                for (int c : jumps[b].after) {
                    if (jumps[a].z == mod(jumps[c].z + 2 * h))
                        continue;
                    int state = states.size();
                    states.push_back({a, b, c});
                    ids.emplace(key(a, b, c), state);
                }
        links.resize(states.size());
        reverse.resize(states.size());
        for (int i = 0; i < int(states.size()); ++i) {
            auto [a, b, c] = states[i];
            for (int d : jumps[c].after) {
                auto it = ids.find(key(b, c, d));
                if (it == ids.end() || mod(jumps[d].z + 3 * h) == jumps[a].z)
                    continue;
                int node = jumps[c].from;
                bool ok = true;
                for (int s : shifts) {
                    if (!g.marks->permits(shifted[node][s], 0, mod(jumps[a].z - 2 * h + s),
                                          mod(jumps[d].z + h + s), mod(jumps[b].z - h + s),
                                          mod(jumps[c].z + s))) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    links[i].push_back(it->second);
                    reverse[it->second].push_back(i);
                }
            }
        }
        // An actual circular board induces a closed walk. Delete states lacking either neighbor.
        ins.resize(states.size());
        outs.resize(states.size());
        queue<int> empty;
        for (int i = 0; i < int(states.size()); ++i) {
            ins[i] = reverse[i].size();
            outs[i] = links[i].size();
            if (!ins[i] || !outs[i])
                empty.push(i);
        }
        while (!empty.empty()) {
            int i = empty.front();
            empty.pop();
            if (outs[i] < 0)
                continue;
            ins[i] = outs[i] = -1;
            for (int j : links[i])
                if (ins[j] > 0 && --ins[j] == 0)
                    empty.push(j);
            for (int j : reverse[i])
                if (outs[j] > 0 && --outs[j] == 0)
                    empty.push(j);
        }
        uint64_t edges = 0, live = 0;
        int total = 0;
        for (int i = 0; i < int(states.size()); ++i) {
            edges += links[i].size();
            if (outs[i] > 0) {
                ++total;
                live += outs[i];
            }
        }
        cout << "Marked " << set << " jumps " << jumps.size() << " triples " << states.size() << " edges "
             << edges << " remaining " << total << ' ' << live << endl;
    }
};
} // namespace
namespace {
struct PhysicalPhases {
    Overlap &p;
    const SignedWindowScreen &screen;
    const Graph &g;
    static constexpr int maximum = 21;
    const int n, h, full;
    int cap, end, low_travel, high_travel, budget, root, root_priority, root_mask;
    vector<int> ordered, priority;
    array<int, maximum> rank{}, position{}, inverse{}, radius{}, rank_index{};
    array<array<unsigned, maximum>, maximum + 1> members{};
    array<vector<unsigned>, maximum + 1> possible;
    array<array<unsigned char, maximum * maximum * maximum>, 2> forbidden{};
    vector<unsigned char> least;
    unsigned long long visits[22]{}, leaves = 0, charts = 0, proven = 0;
    int mod(int a) const {
        return ((a % n) + n) % n;
    }
    int dist(int a) const {
        int w = mod(a);
        return min(w, n - w);
    }
    int triple(int x, int y, int z) const {
        return (x * n + y) * n + z;
    }
    set<uint64_t> control_boards;
    PhysicalPhases(Overlap &test, int low, int high)
        : p(test), screen(p.screen), g(p.g), n(g.n), h(g.h), full(g.all), cap(p.cap),
          end(p.shifts.back()), low_travel(low), high_travel(high), budget(n * (n - end) - 2 * low),
          priority(p.states.size(), -1), least(1 << n, 255) {
        for (int s : p.shifts)
            if (!binary_search(p.shifts.begin(), p.shifts.end(), end - s))
                throw logic_error("Unpaired inverse target set");
        for (int i = 0; i < int(p.states.size()); ++i)
            if (p.outs[i] > 0)
                ordered.push_back(i);
        sort(ordered.begin(), ordered.end(), [&](int a, int b) {
            return tuple{min(p.outs[a], p.ins[a]), p.outs[a] * p.ins[a], a} <
                   tuple{min(p.outs[b], p.ins[b]), p.outs[b] * p.ins[b], b};
        });
        for (int i = 0; i < int(ordered.size()); ++i)
            priority[ordered[i]] = i;
        for (int t = 0; t < n; ++t) {
            rank[t] = mod(h * t - 1);
            rank_index[rank[t]] = t;
        }
        for (int j = 0; j < n; ++j)
            radius[j] = n - end - dist(j) - dist(j + end);
        // Least possible remaining pair loss over bijections to the unused sites.
        least[full] = 0;
        for (int mask = full - 1; mask >= 0; --mask) {
            int r = rank[pop(mask)];
            for (int bits = full ^ mask; bits;) {
                int v = next(bits);
                least[mask] = min<int>(least[mask], radius[mod(v - r)] + least[mask | (1 << v)]);
            }
        }
        // The inverse normalized by -end has the same two required phases.
        // Project the surviving inverse masks onto the assigned ranks at each depth.
        vector<int> codes(1 << n);
        for (int mask = 1; mask <= full; ++mask)
            codes[mask] = codes[mask & (mask - 1)] | (1 << rank_index[__builtin_ctz(unsigned(mask))]);
        possible[n].resize(1 << n);
        vector<bool> filled(g.nodes.size());
        for (int s : ordered) {
            int i = p.jumps[p.states[s].a].from;
            if (filled[i])
                continue;
            filled[i] = true;
            for (int o = 0; o < n; ++o) {
                int raw = g.relative(g.nodes[i].mask, mod(-o - end));
                possible[n][codes[raw]] |= 1u << o;
            }
        }
        for (int t = n - 1; t >= 0; --t) {
            int count = 1 << t;
            possible[t].resize(count);
            for (int i = 0; i < count; ++i)
                possible[t][i] = possible[t + 1][i] | possible[t + 1][i + count];
        }
        position.fill(-1);
        inverse.fill(-1);
        if (n != 21)
            return;
        array<bool, maximum * maximum * maximum> basic{};
        for (int d = -5; d <= 5; ++d) {
            array<int, 3> a{mod(d), mod(d + 1), mod(d + 2)};
            basic[triple(a[0], a[1], a[2])] = true;
            if (cap == 38)
                for (int o = 0; o < n; ++o)
                    for (int dir : {-1, 1}) {
                        auto b = a;
                        for (auto &x : b)
                            if (int v = mod(x - o); v < 4)
                                x = mod(o + (v + 4 + dir) % 4);
                        basic[triple(b[0], b[1], b[2])] = true;
                    }
        }
        for (int x = 0; x < n; ++x)
            for (int y = 0; y < n; ++y)
                for (int z = 0; z < n; ++z)
                    for (int s : p.shifts) {
                        for (int dir = 0; dir < 2; ++dir) {
                            int offset = dir ? -s : s;
                            forbidden[dir][triple(x, y, z)] |=
                                basic[triple(mod(x + offset), mod(y + offset), mod(z + offset))];
                        }
                    }
    }
    bool hits(const array<int, maximum> &a, int known, int dir) const {
        for (int k = 0; k < 3; ++k) {
            int i = mod(known - k), x = a[i], y = a[mod(i + 1)], z = a[mod(i + 2)];
            if (x >= 0 && y >= 0 && z >= 0 && forbidden[dir][triple(mod(x - i), mod(y - i), mod(z - i))])
                return true;
        }
        return false;
    }
    bool add(int t, int site, int &used, int &spent) {
        int r = rank[t], b = 1 << site;
        if ((used & b) || (bool(root_mask & b) != (r < h)))
            return false;
        int nc = spent + radius[mod(site - r)];
        if (nc + least[used | b] > budget)
            return false;
        int digit = 1 << t;
        for (int o = 0; o < n; ++o) {
            auto m = members[t][o] + (mod(site - o) < h ? digit : 0);
            if (!(possible[t + 1][m] & (1u << o)))
                return false;
            members[t + 1][o] = m;
        }
        position[r] = site;
        inverse[site] = r;
        if (hits(position, r, 0) || hits(inverse, site, 1)) {
            position[r] = inverse[site] = -1;
            return false;
        }
        used |= b;
        spent = nc;
        return true;
    }
    void done(int state) {
        if (p.jumps[p.states[state].c].to != p.jumps[p.states[root].a].from)
            return;
        int parity = 0, seen = 0;
        for (int i = 0; i < n; ++i) {
            int v = position[i];
            parity ^= pop(seen >> (v + 1)) % 2;
            seen |= 1 << v;
        }
        if (parity != cap % 2)
            return;
        ++leaves;
        array<int, maximum> a{}, b{};
        for (int s : p.shifts) {
            int w = 0, odd = 0, cycle = 0;
            for (int i = 0; i < n; ++i) {
                a[i] = mod(position[i] + s);
                b[a[i]] = i;
                w += dist(a[i] - i);
            }
            if (w < low_travel || w > high_travel)
                return;
            for (int i = 0; i < n; ++i)
                if (!(cycle & (1 << i))) {
                    int x = i, k = 0;
                    do {
                        cycle |= 1 << x;
                        x = a[x];
                        ++k;
                    } while (x != i);
                    odd += k % 2;
                }
            if ((n == 21 && odd >= 9) || !screen.all(a) || !screen.all(b))
                return;
        }
        if (n < 21) {
            for (int t = 0; t < n; ++t) {
                uint64_t code = 0;
                for (int i = 0; i < n; ++i)
                    code |= uint64_t(mod(position[(i + t) % n] - t)) << (4 * i);
                control_boards.insert(code);
            }
            return;
        }
        ++charts;
        for (int s : p.shifts) {
            for (int i = 0; i < n; ++i)
                a[i] = mod(position[i] + s);
            if (covered_sharp_board(a.data(), cap)) {
                ++proven;
                return;
            }
        }
        cout << "Unpriced pair " << cap << ' ' << end;
        for (int x : position)
            cout << ' ' << x;
        cout << endl;
        throw logic_error("No phase has a physical price");
    }
    void search(int state, int depth, int used, int spent) {
        ++visits[depth];
        if (depth == n) {
            done(state);
            return;
        }
        for (int j : p.links[state]) {
            if (priority[j] < root_priority)
                continue;
            int site = mod(p.jumps[p.states[j].c].z + h * depth), r = rank[depth], next_used = used,
                next_spent = spent;
            if (add(depth, site, next_used, next_spent)) {
                search(j, depth + 1, next_used, next_spent);
                position[r] = inverse[site] = -1;
            }
        }
    }
    // Select a smallest-priority three-omission state as the origin.
    // Equal minima are retained; duplicated boards do not affect the bound.
    void run(int low, int high) {
        high = min(high, int(ordered.size()));
        for (int k = low; k < high; ++k) {
            root = ordered[k];
            root_priority = k;
            auto [a, b, c] = p.states[root];
            root_mask = g.nodes[p.jumps[a].from].mask;
            int t = 0, used = 0, spent = 0;
            for (int e : {a, b, c}) {
                int x = mod(p.jumps[e].z + h * t);
                if (!add(t, x, used, spent))
                    break;
                ++t;
            }
            if (t == 3)
                search(root, t, used, spent);
            for (int j = 0; j < t; ++j) {
                int r = rank[j];
                int x = position[r];
                position[r] = -1;
                inverse[x] = -1;
            }
            if ((k + 1) % 2048 == 0)
                cout << "Checked roots " << k + 1 << " signed boards " << leaves << " charts " << charts
                     << endl;
        }
        cout << "Physical " << cap << " shifts";
        for (int s : p.shifts)
            cout << ' ' << s;
        cout << " roots " << low << ' ' << high << " of " << ordered.size() << " visits";
        for (int i = 0; i <= n; ++i)
            cout << ' ' << visits[i];
        cout << " signed " << leaves << " charts " << charts << " proven " << proven << endl;
    }
};
} // namespace
namespace {
void literal(const SignedWindowScreen &graph, int shifts, int sign, int low, int high) {
    const int n = graph.g.n;
    Overlap common(graph, sign, shifts);
    PhysicalPhases paths(common, low, high);
    paths.run(0, int(paths.ordered.size()));
    std::set<uint64_t> direct;
    std::array<int, 21> p{}, a{}, b{};
    std::iota(p.begin(), p.begin() + n, 0);
    do {
        int seen = 0, parity = 0;
        for (int i = 0; i < n; ++i) {
            parity ^= pop(seen >> (p[i] + 1)) % 2;
            seen |= 1 << p[i];
        }
        if (parity != sign)
            continue;
        bool good = true;
        for (int s : common.shifts) {
            int w = 0;
            for (int i = 0; i < n; ++i) {
                a[i] = (p[i] + s) % n;
                b[a[i]] = i;
                int delta = std::abs(a[i] - i);
                w += std::min(delta, n - delta);
            }
            if (w < low || w > high || !graph.all(a) || !graph.all(b)) {
                good = false;
                break;
            }
        }
        if (good) {
            uint64_t code = 0;
            for (int i = 0; i < n; ++i)
                code |= uint64_t(p[i]) << (4 * i);
            direct.insert(code);
        }
    } while (std::next_permutation(p.begin(), p.begin() + n));
    if (direct.empty() || direct != paths.control_boards)
        throw std::logic_error("Literal and projected permutation sets differ");
    std::cout << "Literal nine-site boards " << direct.size() << " sign " << sign << " phases " << shifts
              << std::endl;
}
} // namespace
int main(int argc, char **argv) {
    if (argc == 5 && std::string(argv[1]) == "--literal") {
        SignedWindowScreen screen(9, argv[2], argv[3], argv[4]);
        for (int d : {1, 2, 3})
            for (int sign : {0, 1})
                literal(screen, 1 | (1 << d), sign, 11, 30);
        return 0;
    }
    if (argc != 6)
        return 2;
    int cap = std::stoi(argv[1]), d = std::stoi(argv[3]);
    int first = std::stoi(argv[4]), last = std::stoi(argv[5]);
    if ((cap != 37 && cap != 38) || d < 1 || d > 10 || first < 0 || last < first)
        return 2;
    SignedWindowScreen screen(argv[2], cap);
    Overlap overlap(screen, cap, 1 | (1 << d));
    PhysicalPhases test(overlap, cap == 37 ? 124 : 135, cap == 37 ? 183 : 179);
    test.run(first, last);
}
