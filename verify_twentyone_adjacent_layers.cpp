#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
// Enumerate the central adjacent-distance layers on the fixed 21-site circle.
// GRAPH is the ordered graph at the target budget, PREVIOUS the one a turn below.
// Arguments: GRAPH PREVIOUS MOVED SHARD SHARDS OUTPUT DEFECT BASE_ODD_CLAIMS.
// Each residual is a full physical permutation for verify_twentyone_walk_terminals.cpp.
using namespace std;
constexpr int n = 21, all = (1 << n) - 1;
using Board = array<int, n>;
int bit(int i) { return 1 << i; }
int norm(int i) { return i < 0 ? i + n : i >= n ? i - n : i; }
int clockwise(int mask) { return (mask >> 1) | ((mask & 1) << (n - 1)); }
int reversed_site(int i) { return norm(9 - i); }
struct Window {
    array<int, n> ends{};
    int next = 0;
};
struct Graph {
    vector<int> index = vector<int>(1 << n, -1);
    vector<Window> rows;
    Graph(const string &path) {
        ifstream input(path);
        int m, reflection, step;
        while (input >> m >> reflection >> step) {
            Window w;
            w.next = step;
            priority.push_back(min(reflection, int(rows.size())));
            for (int j = 0; j < n; ++j)
                if (m & bit(j))
                    input >> w.ends[j];
            if (!input || index[m] >= 0 || __builtin_popcount(unsigned(m)) != 10)
                throw runtime_error("invalid graph");
            index[m] = int(rows.size());
            rows.push_back(w);
        }
        if (!input.eof() || rows.empty())
            throw runtime_error("missing graph " + path);
        vector<Window> direct = rows;
        for (int m = 0; m <= all; ++m)
            if (index[m] >= 0) {
                int ref = 0;
                for (int j = 0; j < n; ++j)
                    if (m & bit(j))
                        ref |= bit(reversed_site(j));
                if (index[ref] < 0)
                    throw runtime_error("missing reflection");
                auto &row = rows[index[m]];
                auto &mirror = direct[index[ref]];
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        if (row.ends[j] & bit(k)) {
                            if (!(mirror.ends[reversed_site(k)] & bit(reversed_site(j))))
                                row.ends[j] ^= bit(k);
                        }
            }
    }
    // Least priority among all windows of this board and its reflection.
    int minimum(const Board &p, int rank) const {
        int mask = 0;
        for (int i = 0; i < 10; ++i)
            mask |= bit(p[i]);
        for (int j = 0; j < n; ++j) {
            int id = index[mask];
            if (id < 0)
                return -1;
            rank = min(rank, priority[id]);
            mask = clockwise(mask ^ bit(norm(p[j] - j)) ^ bit(norm(p[norm(j + 10)] - j)));
        }
        return rank;
    }
    vector<int> priority;
    // Check both endpoints and the sole site omitted by two consecutive windows.
    bool escapes(const Board &p) const {
        int mask = 0;
        for (int i = 0; i < 10; ++i)
            mask |= bit(p[i]);
        for (int j = 0; j < n; ++j) {
            int id = index[mask];
            if (id < 0)
                return false;
            int a = norm(p[j] - j), b = norm(p[norm(j + 9)] - j);
            const Window &node = rows[id];
            if (!(node.ends[a] & bit(b)) || !(node.next & bit(norm(p[norm(j - 1)] - j))))
                return false;
            mask = clockwise(mask ^ bit(a) ^ bit(norm(p[norm(j + 10)] - j)));
        }
        return true;
    }
};
Board inverse_of(const Board &p) {
    Board g;
    for (int i = 0; i < n; ++i)
        g[p[i]] = i;
    return g;
}
// Change of footrule minus inversions on interchanging adjacent images x,y.
int delta(int i, int x, int y) { return 2 * (int(y > i) - int(x > i)) - (x < y ? 1 : -1); }
bool has_defect_decreasing_turn(const Board &p) {
    for (int j = 0; j < n; ++j) {
        int a = norm(p[j] - j), b = norm(p[norm(j + 1)] - j), c = norm(p[norm(j + 2)] - j),
            d = norm(p[norm(j + 3)] - j);
        if (delta(0, a, b) + delta(1, a, c) + delta(2, a, d) < 0 ||
            delta(2, c, d) + delta(1, b, d) + delta(0, a, d) < 0)
            return true;
    }
    return false;
}
bool neighbor(const Board &p, const Graph &g) {
    Board t = p;
    for (int j = 0; j < n; ++j) {
        int b = norm(j + 1), c = norm(j + 2), d = norm(j + 3);
        t[j] = p[b];
        t[b] = p[c];
        t[c] = p[d];
        t[d] = p[j];
        if (!g.escapes(t) || !g.escapes(inverse_of(t)))
            return true;
        t[j] = p[d];
        t[b] = p[j];
        t[c] = p[b];
        t[d] = p[c];
        if (!g.escapes(t) || !g.escapes(inverse_of(t)))
            return true;
        t[j] = p[j];
        t[b] = p[b];
        t[c] = p[c];
        t[d] = p[d];
    }
    return false;
}
struct Opens {
    array<int, n> values{};
    int height = 0;
    void push(int v) { values[height++] = v; }
    int pop(int depth) {
        int at = height - 1 - depth, v = values[at];
        for (int j = at + 1; j < height; ++j)
            values[j - 1] = values[j];
        --height;
        return v;
    }
};
vector<vector<int>> cores(int m, int wanted) {
    // Double openings add no charge. Closing one or both sides costs one plus
    // the number of newer starts passed. This is the bijection in (11).
    vector<vector<int>> found;
    vector<int> p(m, -1);
    auto visit = [&](auto &&self, int i, int q, Opens up, Opens down) -> void {
        int h = up.height, left = m - i;
        if (h > left || q + (left + h + 1) / 2 > wanted)
            return;
        if (left == 0) {
            if (q != wanted)
                return;
            for (int j = 0; j < m; ++j)
                if (p.at(p[j]) != j) {
                    found.push_back(p);
                    break;
                }
            return;
        }
        auto u = up, d = down;
        u.push(i);
        d.push(i);
        self(self, i + 1, q, u, d);
        for (int a = 0; a < h && q + 1 + a <= wanted; ++a) {
            u = up;
            int first = u.pop(a);
            p[first] = i;
            for (int b = 0; b < h && q + 1 + a + b <= wanted; ++b) {
                d = down;
                p[i] = d.pop(b);
                self(self, i + 1, q + 1 + a + b, u, d);
            }
            u.push(i);
            self(self, i + 1, q + 1 + a, u, down);
            d = down;
            p[i] = d.pop(a);
            d.push(i);
            self(self, i + 1, q + 1 + a, up, d);
        }
    };
    visit(visit, 0, 0, Opens{}, Opens{});
    // These checks are independent of the directed-arc recursion.
    auto distinct = found;
    sort(distinct.begin(), distinct.end());
    if (adjacent_find(distinct.begin(), distinct.end()) != distinct.end())
        throw runtime_error("duplicate core");
    for (const auto &order : found) {
        int q = 0;
        vector<bool> seen(m);
        for (int i = 0; i < m; ++i) {
            int z = order.at(i);
            if (z == i || seen.at(z))
                throw runtime_error("invalid core");
            seen[z] = true;
            q += abs(z - i);
            for (int j = 0; j < i; ++j)
                q -= int(order[j] > z);
        }
        if (q != wanted)
            throw runtime_error("wrong intrinsic defect");
    }
    return found;
}
#ifndef WRAPPED4_CENTRAL_LAYER_LIBRARY
int main(int argc, char **argv) {
    if (argc != 9) {
        cerr << "Expected GRAPH PREVIOUS MOVED SHARD SHARDS OUTPUT DEFECT BASE_ODD_CLAIMS\n";
        return 2;
    }
    const int m = stoi(argv[3]), part = stoi(argv[4]), parts = stoi(argv[5]);
    const int wanted = stoi(argv[7]);
    if ((wanted != 6 && wanted != 7) || m < 7 || m > 2 * wanted - 1 || parts < 1 || part < 0 ||
        part >= parts)
        return 2;
    Graph target(argv[1]), previous(argv[2]);
    vector<bool> closed(target.rows.size());
    ifstream claimfile(argv[8]);
    string line;
    if (!claimfile)
        throw runtime_error("missing completed roots");
    if (wanted == 7)
        while (getline(claimfile, line)) {
            int root = stoi(line);
            if (target.index.at(root) < 0)
                throw runtime_error("wrong budget");
            closed[target.index[root]] = true;
        }
    vector<vector<int>> patterns = cores(m, wanted);
    vector<int> supports;
    for (int mask = 0; mask <= all; ++mask)
        if (__builtin_popcount(unsigned(mask)) == m) {
            int rot = clockwise(mask);
            while (rot > mask)
                rot = clockwise(rot);
            if (rot == mask)
                supports.push_back(mask);
        }
    array<uint64_t, 4> count{};
    uint64_t tested = 0;
    ofstream residual(argv[6]);
    if (!residual)
        return 2;
    for (size_t v = part; v < supports.size(); v += parts) {
        int mask = supports[v];
        vector<int> sites;
        for (int i = 0; i < n; ++i)
            if (mask & bit(i))
                sites.push_back(i);
        Board relative;
        iota(relative.begin(), relative.end(), 0);
        for (const auto &core : patterns) {
            for (int j = 0; j < m; ++j)
                relative[sites[j]] = sites[core[j]];
            // Translating both sites and labels is an isometry. Reflection covers
            // the other central offset. Every support orbit was represented above.
            Board p;
            for (int i = 0; i < n; ++i)
                p[i] = norm(relative[i] + 10);
            ++tested;
            if (!target.escapes(p) || !target.escapes(inverse_of(p))) {
                ++count[0];
                continue;
            }
            if ((wanted == 6 && (has_defect_decreasing_turn(relative) ||
                                 has_defect_decreasing_turn(inverse_of(relative)))) ||
                (wanted == 7 && closed.at(target.minimum(
                                    inverse_of(p), target.minimum(p, int(target.rows.size())))))) {
                ++count[1];
                continue;
            }
            if (neighbor(p, previous) || neighbor(inverse_of(p), previous)) {
                ++count[2];
                continue;
            }
            ++count[3];
            for (int i = 0; i < n; ++i)
                residual << p[i] << (i == n - 1 ? '\n' : ' ');
        }
    }
    if (!residual || accumulate(count.begin(), count.end(), uint64_t(0)) != tested)
        return 1;
    cout << m << ' ' << part << ' ' << parts << ' ' << patterns.size() << ' ' << supports.size()
         << ' ' << tested;
    for (int j = 0; j < 4; ++j)
        cout << ' ' << count[j];
    cout << '\n';
}
#endif
