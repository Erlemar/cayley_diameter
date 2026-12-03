#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
// Physical prices for monotone block exchanges and local nine-site sorts.
namespace wrapped_packets {
using namespace std;
// Exact linear four-window distances on nine sites, including the best guard placement.
struct Micros {
    static constexpr int K = 9;
    vector<unsigned char> distance;
    array<vector<int>, K + 1> cache;
    static int ordinal(const array<int, K> &x, int n) {
        int used = 0, id = 0;
        for (int i = 0; i < n; i++) {
            id = id * (n - i) + x[i] - __builtin_popcount(unsigned(used & ((1 << x[i]) - 1)));
            used |= 1 << x[i];
        }
        return id;
    }
    static array<int, K> unrank(int id) {
        array<int, K> p{}, digits{};
        int left = (1 << K) - 1;
        for (int i = K - 1; i >= 0; i--) {
            digits[i] = id % (K - i);
            id /= K - i;
        }
        for (int i = 0; i < K; i++) {
            int bits = left;
            for (int j = 0; j < digits[i]; j++)
                bits &= bits - 1;
            p[i] = __builtin_ctz(unsigned(bits));
            left ^= 1 << p[i];
        }
        return p;
    }
    Micros() {
        int fact = 1;
        for (int j = 0; j <= K; j++) {
            if (j)
                fact *= j;
            cache[j].assign(fact, -1);
        }
        distance.assign(fact, 255);
        distance[0] = 0;
        vector<int> frontier{0};
        for (size_t z = 0; z < frontier.size(); z++) {
            int j = frontier[z];
            auto p = unrank(j);
            for (int i = 0; i + 4 <= K; i++)
                for (int dir : {1, 3}) {
                    auto q = p;
                    rotate(q.begin() + i, q.begin() + i + dir, q.begin() + i + 4);
                    int id = ordinal(q, K);
                    if (distance[id] == 255) {
                        distance[id] = 1 + distance[j];
                        frontier.push_back(id);
                    }
                }
        }
        if ((int)frontier.size() != fact)
            throw runtime_error("Disconnected local table");
    }
    int padded(const array<int, K> &p, int len) {
        int &result = cache[len][ordinal(p, len)];
        if (result >= 0)
            return result;
        result = 255;
        for (int k = 0; k + len <= K; k++) {
            array<int, K> a;
            iota(a.begin(), a.end(), 0);
            for (int i = 0; i < len; i++)
                a[k + i] = k + p[i];
            result = min(result, int(distance[ordinal(a, K)]));
        }
        return result;
    }
};
inline Micros local_table;
struct Slice {
    int start, end, next, mask;
};
struct Move {
    int a, b, next;
};
// Each state is the current block order expressed in destination ranks. All edges decrease inversions.
template<int K> struct Graph {
    using Line = array<int, K>;
    map<Line, int> ids;
    vector<Line> states;
    vector<vector<Move>> edges;
    vector<vector<Slice>> slices;
    Line widths{};
    int growing = 0;
    vector<uint64_t> stamp;
    vector<int> price;
    uint64_t serial = 0;
    bool local_moves = true;
    array<int, (1 << K)> sums{};
    Graph() {
        Line perm{};
        iota(perm.begin(), perm.end(), 0);
        do {
            ids[perm] = states.size();
            states.push_back(perm);
        } while (next_permutation(perm.begin(), perm.end()));
        slices.resize(states.size());
        edges.resize(states.size());
        stamp.resize(states.size());
        price.resize(states.size());
        for (int j = 0; j < (int)states.size(); j++) {
            auto &p = states[j];
            for (int start = 0; start < K - 1; start++) {
                int A = 0, small = K;
                for (int mid = start + 1; mid < K; mid++) {
                    A |= 1 << p[mid - 1];
                    small = min(small, p[mid - 1]);
                    int B = 0;
                    for (int end = mid + 1; end <= K; end++) {
                        if (p[end - 1] >= small)
                            break;
                        B |= 1 << p[end - 1];
                        auto q = p;
                        rotate(q.begin() + start, q.begin() + mid, q.begin() + end);
                        edges[j].push_back({A, B, ids.at(q)});
                    }
                }
            }
            reverse(edges[j].begin(), edges[j].end());
            for (int st = 0; st < K - 1; st++)
                for (int en = st + 2; en <= K; en++) {
                    Line v = p;
                    sort(v.begin() + st, v.begin() + en);
                    if (v[st] == p[st] || v[en - 1] == p[en - 1])
                        continue;
                    int mask = 0;
                    for (int k = st; k < en; k++)
                        mask |= 1 << p[k];
                    slices[j].push_back({st, en, ids.at(v), mask});
                }
        }
    }
    static int charge(int a, int b) {
        int z = a * b % 3;
        return 2 * z + (min(a, b) == 1 && z ? 6 : 0) + (a * b == 1 ? 6 : 0);
    }
    // Minimize three times the word length minus its weighted inversion area.
    int eval(int id) {
        if (stamp[id] == serial)
            return price[id];
        if (!id)
            return 0;
        int best = 10000;
        for (auto mv : edges[id]) {
            int v = charge(sums[mv.a], sums[mv.b]);
            if (v >= best)
                continue;
            best = min(best, v + eval(mv.next));
            if (best <= 4)
                break;
        }
        if (local_moves && best > 4)
            for (auto sl : slices[id]) {
                int n = sums[sl.mask];
                if (n > Micros::K || (sl.mask & growing))
                    continue;
                const auto &p = states[id];
                array<int, Micros::K> local{};
                int pos = 0, area = 0;
                for (int i = sl.start; i < sl.end; i++) {
                    int a = p[i], off = sums[sl.mask & ((1 << a) - 1)];
                    for (int z = 0; z < widths[a]; z++)
                        local[pos++] = off + z;
                    for (int k = sl.start; k < i; k++)
                        if (p[k] > a)
                            area += widths[a] * widths[p[k]];
                }
                int v = 3 * local_table.padded(local, n) - area;
                if (v < 0)
                    throw runtime_error("local area");
                if (v < best) {
                    best = min(best, v + eval(sl.next));
                    if (best <= 4)
                        break;
                }
            }
        stamp[id] = serial;
        return price[id] = best;
    }
    int unpeeled(const Line &from, const Line &to, const Line &width, int expandable) {
        Line p{}, rank{};
        for (int i = 0; i < K; i++)
            rank[to[i]] = i;
        for (int i = 0; i < K; i++)
            p[i] = rank[from[i]];
        int id = ids.at(p);
        if (!id)
            return 0;
        ++serial;
        growing = 0;
        for (int i = 0; i < K; i++) {
            widths[i] = width[to[i]];
            if (expandable & (1 << to[i]))
                growing |= 1 << i;
        }
        for (int mask = 1; mask < (1 << K); mask++)
            sums[mask] = sums[mask & (mask - 1)] + width[to[__builtin_ctz((unsigned)mask)]];
        return eval(id);
    }
    int route(const Line &from, const Line &to, const Line &width, int expandable) {
        if (!local_moves)
            return unpeeled(from, to, width, expandable);
        Line shortw = width;
        int g = expandable;
        bool change;
        // A triple at either end of either list crosses its intervening interval at zero excess.
        do {
            change = false;
            for (auto order : {from, to})
                for (int j : {0, 1}) {
                    for (int k = 0; k < K; k++) {
                        int id = order[j ? K - 1 - k : k];
                        if (!shortw[id])
                            continue;
                        g &= ~(1 << id);
                        if (shortw[id] >= 3) {
                            shortw[id] %= 3;
                            change = true;
                        }
                        break;
                    }
                }
        } while (change);
        int p = unpeeled(from, to, shortw, g);
        if (p <= 4 || (shortw == width && g == expandable))
            return p;
        return min(p, unpeeled(from, to, width, expandable));
    }
};
}
