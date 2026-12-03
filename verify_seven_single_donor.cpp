// Enumerate six moving runs opposite a single fixed donor.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Six = array<int, 6>;
int cost(int a, int b) {
    int r = a * b % 3;
    return 2 * r + 6 * (min(a, b) == 1 && r != 0) + 6 * (a * b == 1);
}
int type(int x) { return x < 2 ? x : 2 + (x - 2) % 3; }
int tail[5][5];
struct Census {
    bool audit_small = false;
    Six order{}, rank{}, w{}, src{}, dst{};
    int bound[64]{}, maxcost = 0;
    uint64_t tested = 0, hard = 0, possible = 0, types = 0;
    struct Sign {
        int mask;
        vector<pair<int, int>> requests;
    };
    vector<Sign> masks;
    bool prepare() {
        masks.clear();
        int forceP = 0, forceN = 0;
        for (int j = 0; j < 6; ++j)
            rank[order[j]] = j;
        for (int i = 0; i < 6; ++i) {
            int pos = 0, neg = 0;
            for (int j = 0; j < 6; ++j) {
                pos += j > i && rank[j] < rank[i];
                neg += j < i && rank[j] > rank[i];
            }
            if (!pos && !neg)
                return false;
            if (!neg)
                forceP |= 1 << i;
            if (!pos)
                forceN |= 1 << i;
        }
        for (int mask = 1; mask < 63; ++mask)
            if ((mask & forceP) == forceP && !(mask & forceN)) {
                Sign s{mask, {}};
                Six natural{0, 1, 2, 3, 4, 5};
                for (int side = 0; side < 2; ++side) {
                    const auto &from = side ? order : natural;
                    const auto &to = side ? natural : order;
                    int live = 63;
                    for (int i : to)
                        if ((mask >> i & 1) != side) {
                            int above = 0;
                            for (int j : from) {
                                if (j == i)
                                    break;
                                above |= live & (1 << j);
                            }
                            if (above)
                                s.requests.emplace_back(i, above);
                            live ^= 1 << i;
                        }
                }
                masks.push_back(s);
            }
        return true;
    }
    // Two opposite initial runs contribute at least the product of their widths.
    // The terminal pair is disjoint when its two names both differ from the initial pair.
    int lower(int m) const {
        int a = order.front(), b = order.back(), x = w[0], y = w[a], u = w[5], v = w[b];
        int lo = max({m - 3, x * y + m - x - y - 2, u * v + m - u - v - 2});
        if (a != 5 && b != 0)
            lo = max(lo, x * y + u * v + m - x - y - u - v - 1);
        return lo;
    }
    void emit(int m) {
        ++tested;
        int head = 0, old = 0;
        for (int i = 0; i < 6; ++i) {
            src[i] = old;
            old += w[i];
            dst[order[i]] = head;
            head += w[order[i]];
        }
        int mask = 0, q = 0;
        for (int i = 0; i < 6; ++i) {
            int d = dst[i] - src[i];
            if (!d)
                return;
            if (d > 0)
                mask |= 1 << i;
            q += w[i] * abs(d);
        }
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < j; ++i)
                if (order[i] > order[j])
                    q -= w[order[i]] * w[order[j]];
        if (q < lower(m) || bound[mask] < 0)
            throw runtime_error("Invalid moving-run lower bound");
        if ((audit_small && q > 10) || q + 4 >= bound[mask])
            return;
        ++hard;
        cout << 1 << ' ' << q << ' ' << m;
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < w[i]; ++j)
                cout << ' ' << dst[i] + j;
        cout << ' ' << m << '\n';
    }
    void grow(int i, int m) {
        if ((audit_small && lower(m) > 10) || lower(m) + 4 >= maxcost)
            return;
        if (i == 6) {
            if (m > 12)
                emit(m);
            return;
        }
        int original = w[i];
        for (;;) {
            grow(i + 1, m + w[i] - original);
            if (original == 1 || m + w[i] - original + 3 > maxcost - 2)
                break;
            w[i] += 3;
        }
        w[i] = original;
    }
    void normalized() {
        int sums[64]{};
        for (int m = 1; m < 64; ++m)
            sums[m] = sums[m & (m - 1)] + w[__builtin_ctz(unsigned(m))];
        maxcost = 0;
        fill(begin(bound), end(bound), -1);
        for (const auto &s : masks) {
            int p = sums[s.mask], v = sums[63 ^ s.mask];
            int e = tail[type(p)][type(v)];
            for (auto [i, obs] : s.requests)
                e += cost(w[i], sums[obs]);
            bound[s.mask] = e;
            maxcost = max(maxcost, e);
        }
        ++types;
        grow(0, sums[63]);
    }
    void run() {
        iota(order.begin(), order.end(), 0);
        do {
            if (order[0] == 0 || order[5] == 5)
                continue;
            bool merge = false;
            for (int i = 1; i < 6; ++i)
                merge |= order[i] == order[i - 1] + 1;
            if (merge || !prepare())
                continue;
            ++possible;
            for (int code = 0; code < 4096; ++code) {
                int t = code;
                bool unit = false;
                for (int &x : w) {
                    x = 1 + (t & 3);
                    t >>= 2;
                    unit |= x == 1;
                }
                if (unit)
                    normalized();
            }
        } while (next_permutation(order.begin(), order.end()));
        cerr << "orders " << possible << " types " << types << " literal candidates " << tested
             << " unresolved by gatherings " << hard << '\n';
    }
};
int main(int argc, char **argv) {
    if (argc > 2 || (argc == 2 && string(argv[1]) != "--through-ten")) return 2;
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    for (int p = 1; p <= 4; ++p)
        for (int v = 1; v <= 4; ++v)
            for (int c = 0; c <= 4; ++c)
                for (int d = 0; d <= 4; ++d)
                    if (c || d)
                        tail[p][v] = max(tail[p][v], min(cost(c, v) + cost(d, p + c),
                                                         cost(c, v + d) + cost(d, p)));
    Census census;
    census.audit_small = argc == 2;
    census.run();
}
