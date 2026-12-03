// Enumerate the six-run singleton charts, and certify symbolic packet routes.
// Build with a C++17 compiler. Modes one/two enumerate; price checks charts on stdin.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include "wrapped4_block_routes.hpp"
namespace {
using namespace std;
using Five = array<int, 5>;
using Seven = array<int, 7>;
bool strict = false;
using Line = array<int, 7>;
wrapped_packets::Graph<7> graph;
bool price(const string &perm, const Five &w, int c, int d, int yi, int q, int H, bool local) {
    graph.local_moves = local;
    bool ok = false;

    for (int last = 0; last < 2 && !ok; last++) {
        Line sizes{w[0], w[1], w[2], w[3], w[4], last ? d : c, last ? c : d};
        Line s0{0, 1, 2, 3, 4, 5, 6}, t0 = s0;
        for (int j = 0; j < 5; j++)
            t0[j] = perm[j] - '0';
        for (int cut = 0; cut < 5 && !ok; cut++) {
            if (cut >= 3 && yi < 0)
                break;
            int sid = cut == 0 ? 0 : cut == 1 ? 5 : cut == 2 ? 6 : yi;
            auto src = s0, tgt = t0;
            int st = find(src.begin(), src.end(), sid) - src.begin();
            int tt = (cut == 0 ? 0 : int(find(tgt.begin(), tgt.end(), sid) - tgt.begin()));
            if (cut == 4) {
                st = (st + 1) % 7;
                tt = (tt + 1) % 7;
            }
            rotate(src.begin(), src.begin() + st, src.end());
            rotate(tgt.begin(), tgt.begin() + tt, tgt.end());
            Line start{};
            int pos = 0;
            for (int id : src) {
                start[id] = pos;
                pos += sizes[id];
            }
            int selected = 0;
            pos = 0;
            for (int id : tgt) {
                if (pos > start[id] || (id == yi) || (id == 5 + last))
                    selected |= 1 << id;
                pos += sizes[id];
            }
            int expandable = (c >= 2 ? 1 << (5 + last) : 0) | (d >= 2 ? 1 << (6 - last) : 0);
            if (yi >= 0 && w[yi] >= 2)
                expandable |= 1 << yi;
            int b = 0;
            for (int i = 0; i < 7; i++)
                if (selected & (1 << i))
                    b += sizes[i];
            int canonical = c;
            int original_pos = 0;
            for (int i = 0; i < 5; i++) {
                int id = t0[i];
                int start = accumulate(w.begin(), w.begin() + id, 0);
                if (original_pos >= start)
                    canonical += w[id];
                original_pos += w[id];
            }
            if (b != canonical)
                throw runtime_error("The new seam changes the quota");
            auto fits = [&](const Line &first, const Line &second) {
                int area = 0;
                auto inversions = [&](const Line &from, const Line &to) {
                    Line rank{};
                    for (int i = 0; i < 7; i++)
                        rank[to[i]] = i;
                    for (int j = 0; j < 7; j++)
                        for (int i = 0; i < j; i++)
                            if (rank[from[i]] > rank[from[j]])
                                area += sizes[from[i]] * sizes[from[j]];
                };
                inversions(src, first);
                inversions(tgt, second);
                int n = accumulate(sizes.begin(), sizes.end(), 0);
                if (area != b * (n - b) - q)
                    throw runtime_error("The block route has the wrong inversion area");
                int allowance = q + H + (strict ? 1 : 4);
                int front = graph.route(src, first, sizes, expandable);
                return front <= allowance &&
                       front + graph.route(tgt, second, sizes, expandable) <= allowance;
            };
            if (!local) {
                Line first{}, second{};
                int i = 0, j = 0;
                for (int id : tgt)
                    if (selected & (1 << id))
                        first[i++] = id;
                for (int id : src)
                    if (!(selected & (1 << id)))
                        first[i++] = second[j++] = id;
                for (int id : tgt)
                    if (selected & (1 << id))
                        second[j++] = id;
                ok = fits(first, second);
                continue;
            }
            array<vector<vector<int>>, 2> choices;
            for (int col = 0; col < 2; col++) {
                vector<int> ids;
                Line sr{}, tr{};
                for (int j = 0; j < 7; j++) {
                    sr[src[j]] = j;
                    tr[tgt[j]] = j;
                    if (bool(selected & (1 << src[j])) == bool(col))
                        ids.push_back(src[j]);
                }
                sort(ids.begin(), ids.end());
                do {
                    bool reduced = true;
                    for (size_t j = 0; j < ids.size(); j++)
                        for (size_t k = 0; k < j; k++)
                            if (sr[ids[j]] < sr[ids[k]] && tr[ids[j]] < tr[ids[k]])
                                reduced = false;
                    if (reduced)
                        choices[col].push_back(ids);
                } while (next_permutation(ids.begin(), ids.end()));
            }
            for (auto &lower : choices[1]) {
                for (auto &upper : choices[0]) {
                    Line a1{}, a2{};
                    auto a = copy(lower.begin(), lower.end(), a1.begin());
                    copy(upper.begin(), upper.end(), a);
                    a = copy(upper.begin(), upper.end(), a2.begin());
                    copy(lower.begin(), lower.end(), a);
                    if (fits(a1, a2)) {
                        ok = true;
                        break;
                    }
                }
                if (ok)
                    break;
            }
        }
    }
    return ok;
}
void emit(const string &name, const Five &widths, int c, int d, int fixed, int q, int H) {
    cout << name;
    for (int v : widths)
        cout << ' ' << v;
    cout << ' ' << c << ' ' << d << ' ' << fixed << ' ' << q << ' ' << H << '\n';
}
constexpr int ALL = 127;
struct Ex {
    int bit, preceding;
};
struct Charts {
    array<vector<Ex>, 2> ops;
};
Charts patterns[32];
int yid, fixed_count, capq;
Five order{0, 1, 2, 3, 4}, width{};
uint64_t visited = 0, shapes = 0, priced = 0, extra = 0;
uint64_t after_direct = 0, after_rectangles = 0;
int excess(int u, int v) {
    if (!u || !v)
        return 0;
    int z = (u * v) % 3;
    return 2 * z + 6 * (min(u, v) == 1 && z != 0) + 6 * (u * v == 1);
}
void prepare() {
    Seven source{0, 1, 2, 3, 4, 5, 6}, target = source;
    copy(order.begin(), order.end(), target.begin());
    for (int mask = 0; mask < 32; mask++)
        for (int last = 0; last < 2; last++) {
            auto &ops = patterns[mask].ops[last];
            ops.clear();
            int sel = mask | (1 << (5 + last));
            for (int k = 0; k < 2; k++) {
                const auto &from = k ? target : source, &to = k ? source : target;
                int rem = ALL;
                for (int i : to)
                    if (bool(sel & (1 << i)) == !k) {
                        int obs = 0;
                        for (int j : from) {
                            if (j == i)
                                break;
                            obs |= rem & (1 << j);
                        }
                        if (obs)
                            ops.push_back({i, obs});
                        rem ^= 1 << i;
                    }
            }
        }
}
void test() {
    ++visited;
    Five disp{};
    int start = 0, inversions = 0;
    for (int k = 0; k < 5; ++k) {
        int id = order[k];
        disp[id] = start - accumulate(width.begin(), width.begin() + id, 0);
        start += width[id];
        for (int j = 0; j < k; ++j)
            if (order[j] > id)
                inversions += width[order[j]] * width[id];
    }
    int mask = 0, positive = 0, negative = 0, q = -inversions;
    bool movers_long = true;
    for (int i = 0; i < 5; i++) {
        if ((disp[i] == 0) != (i == yid))
            return;
        if (disp[i] >= 0)
            mask |= 1 << i;
        if (disp[i] > 0)
            positive += width[i];
        if (disp[i] < 0)
            negative += width[i];
        q += abs(disp[i]) * width[i];
        if (i != yid && width[i] == 1)
            movers_long = false;
    }
    int moved = positive + negative;
    if (q > capq || (!strict && (moved <= 6 || (yid < 0 && moved <= 12))) ||
        (movers_long && (yid < 0 || q <= 24)))
        return;
    ++shapes;
    Seven w{};
    copy(width.begin(), width.end(), w.begin());
    int part[2][10]{};
    for (int l = 0; l < 2; l++) {
        const auto &ops = patterns[mask].ops[l];
        for (size_t j = 0; j < ops.size(); ++j)
            for (int i = 0; i < 5; i++)
                if (i != yid && (ops[j].preceding & (1 << i)))
                    part[l][j] += w[i];
    }
    for (int y = (yid >= 0); y <= (yid >= 0 ? 4 : 0); y++) {
        if (yid >= 0)
            w[yid] = y;
        for (int c = 0; c <= 4; c++)
            for (int d = 0; d <= 4; d++) {
                if (!c && !d)
                    continue;
                bool grow_l = (y >= 2 || c >= 2), grow_r = d >= 2;
                if (c < 2 && d < 2 && y > c + d)
                    continue;
                if (movers_long && y >= 2 && c + d >= 2)
                    continue;
                int n = moved + y + c + d;
                if (strict && n % 3 != 0)
                    continue;
                if (!grow_l && !grow_r && (strict ? (n < 15 || n % 6 != 3) : n <= 20))
                    continue;
                int b = positive + y + c, a = negative + d, e = b - a;
                int H = (grow_l && e < 0) || (grow_r && e > 0) ? 0 : e * e / 4;
                if (q + H > capq)
                    continue;
                ++priced;
                bool ok = false;
                for (int l = 0; l < 2 && !ok; l++) {
                    w[5] = l ? d : c;
                    w[6] = l ? c : d;
                    const auto &ops = patterns[mask].ops[l];
                    int charge = 0;
                    for (size_t j = 0; j < ops.size(); j++) {
                        int t = ops[j].preceding;
                        int v = part[l][j] + ((yid >= 0 && (t & (1 << yid))) ? y : 0) +
                                ((t & 32) ? w[5] : 0) + ((t & 64) ? w[6] : 0);
                        charge += excess(v, w[ops[j].bit]);
                    }
                    ok = charge <= q + H + (strict ? 1 : 4);
                }
                if (ok)
                    continue;
                ++after_direct;
                string perm;
                for (int i : order)
                    perm += char('0' + i);
                Five sizes;
                copy_n(w.begin(), 5, sizes.begin());
                if (price(perm, sizes, c, d, yid, q, H, false))
                    continue;
                ++after_rectangles;
                if (price(perm, sizes, c, d, yid, q, H, true))
                    continue;
                ++extra;
                emit(perm, sizes, c, d, yid, q, H);
            }
    }
}
void visit(int i, int room) {
    if (i == 5) {
        test();
        return;
    }
    if (i == yid) {
        width[i] = 1;
        visit(i + 1, room);
        return;
    }
    int left = 4 - i - int(yid > i);
    for (int v = 1; v <= room - left; v++) {
        width[i] = v;
        visit(i + 1, room - v);
    }
}
void enumerate(int f) {
    fixed_count = f;
    capq = strict ? 66 : 65;
    do {
        if (order.front() == 0 || order.back() == 4)
            continue;
        bool merge = false;
        for (int i = 0; i < 4; i++)
            if (order[i + 1] == order[i] + 1)
                merge = true;
        if (merge)
            continue;
        prepare();
        for (yid = -1; yid <= 3; yid++) {
            if (yid == 0 || ((yid < 0) != (fixed_count == 1)))
                continue;
            visit(0, capq + 2);
        }
    } while (next_permutation(order.begin(), order.end()));
    cerr << "Moving tuples " << visited << ", eligible shapes " << shapes << ", normalized comparisons "
         << priced << ", after direct gatherings " << after_direct << ", after rectangle routes "
         << after_rectangles << ", after local routes " << extra << "\n";
}
} // namespace

int main(int argc, char **argv) {
    if (argc < 2 || argc > 3)
        return 2;
    strict = argc == 3 && std::string(argv[2]) == "--strict";
    if (argc == 3 && !strict)
        return 2;
    std::string mode = argv[1];
    if (mode == "one" || mode == "two") {
        enumerate(mode == "one" ? 1 : 2);
        return 0;
    }
    if (mode != "price")
        return 2;
    std::string perm;
    Five widths;
    int c, d, f, q, H;
    while (std::cin >> perm) {
        for (int &v : widths)
            if (!(std::cin >> v))
                return 2;
        if (!(std::cin >> c >> d >> f >> q >> H))
            return 2;
        if (!price(perm, widths, c, d, f, q, H, false) && !price(perm, widths, c, d, f, q, H, true))
            emit(perm, widths, c, d, f, q, H);
    }
    return std::cin.eof() ? 0 : 2;
}
