// Certify a pair of block sorts at each normalized fixed-gap assignment.
// Input for "normalized" is the stream from verify_seven_long_runs.cpp.
// "balanced" prices actual endpoints after paired triple deletions.
#include "wrapped4_block_routes.hpp"
#include <cstdlib>
using namespace std;
using namespace wrapped_packets;
using Line = array<int, 8>;
using Vec = vector<int>;
Graph<8> graph;
struct Shape {
    Line target{}, lengths{};
    int fixed = 0, positive = 0, p = 0, m, q;
    explicit Shape(int size, int defect, const Vec &perm, const Vec &seams) : m(size), q(defect) {
        Line place{};
        int id = 0;
        for (int i = 0; i < m;) {
            int next = i + 1;
            while (next < m && perm[next] == perm[next - 1] + 1 &&
                   !binary_search(seams.begin(), seams.end(), next) &&
                   !binary_search(seams.begin(), seams.end(), perm[next]))
                ++next;
            lengths[id] = next - i;
            place[id] = 2 * perm[i];
            if (perm[i] > i) {
                positive |= 1 << id;
                p += lengths[id];
            }
            ++id;
            if (next < m && binary_search(seams.begin(), seams.end(), next)) {
                place[id] = 2 * next - 1;
                fixed |= 1 << id;
                ++id;
            }
            i = next;
        }
        if (id != 6)
            throw runtime_error("Wrong number of non-donor runs");
        iota(target.begin(), target.end(), 0);
        sort(target.begin(), target.begin() + 6, [&](int a, int b) { return place[a] < place[b]; });
    }
};
int total(const Line &w, int mask) {
    int sum = 0;
    for (int i = 0; i < 8; ++i)
        if (mask >> i & 1)
            sum += w[i];
    return sum;
}
int gather(const Line &source, const Line &target, const Line &w, int sel) {
    int active = 255, price = 0;
    for (int id : target)
        if (sel >> id & 1) {
            int distance = 0;
            for (int j : source) {
                if (j == id)
                    break;
                if (active >> j & 1)
                    distance += w[j];
            }
            price += graph.charge(distance, w[id]);
            active ^= 1 << id;
        }
    return price;
}
int inversions(const Line &from, const Line &to, const Line &w) {
    Line rank{};
    int sum = 0;
    for (int j = 0; j < 8; ++j)
        rank[to[j]] = j;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < i; ++j)
            if (rank[from[j]] > rank[from[i]])
                sum += w[from[j]] * w[from[i]];
    return sum;
}
vector<Vec> compatible(int mask, const Line &src, const Line &dst) {
    Line precede{};
    int before = 0;
    for (int i : src) {
        precede[i] = before;
        before |= 1 << i;
    }
    before = 0;
    for (int i : dst) {
        precede[i] &= before & mask;
        before |= 1 << i;
    }
    vector<Vec> result;
    Vec path;
    auto visit = [&](auto &&self, int left) -> void {
        if (!left) {
            result.push_back(path);
            return;
        }
        for (int k = left; k; k &= k - 1) {
            int i = __builtin_ctz(unsigned(k));
            if (left & precede[i])
                continue;
            path.push_back(i);
            self(self, left ^ (1 << i));
            path.pop_back();
        }
    };
    visit(visit, mask);
    return result;
}
bool fits(const Shape &h, const Line &widths, int colored, int growing, int b, int H, int stage) {
    int A = b * (total(widths, 255) - b), allowance = h.q + H + 4;
    for (int swap = 0; swap < 2; ++swap) {
        Line w = widths, from{}, to = h.target;
        iota(from.begin(), from.end(), 0);
        int fixed = h.fixed | 192, selected = colored | (1 << 6);
        int variable = growing;
        if (swap) {
            std::swap(w[6], w[7]);
            selected ^= 192;
            variable = (growing & 63) | ((growing & 64) << 1) | ((growing & 128) >> 1);
        }
        for (int cut = 0; cut < 8; ++cut) {
            int j = from[cut];
            int prev = from[(cut + 7) % 8];
            if (cut && !(fixed & (1 << j)) && !(fixed & (1 << prev)))
                continue;
            Line src = from, dst = to;
            if (cut) {
                rotate(src.begin(), src.begin() + cut, src.end());
                int t;
                if (fixed >> j & 1)
                    t = find(dst.begin(), dst.end(), j) - dst.begin();
                else
                    t = (find(dst.begin(), dst.end(), prev) - dst.begin() + 1) % 8;
                rotate(dst.begin(), dst.begin() + t, dst.end());
            }
            Line start{};
            int pos = 0;
            for (int x : src) {
                start[x] = pos;
                pos += w[x];
            }
            int mask = selected;
            pos = 0;
            for (int x : dst) {
                if (!(fixed >> x & 1) && pos > start[x])
                    mask |= 1 << x;
                pos += w[x];
            }
            if (total(w, mask) != b)
                throw runtime_error("Changed width");
            auto cost = [&](const Vec &L, const Vec &U) {
                Line first{}, second{};
                auto head = copy(L.begin(), L.end(), first.begin());
                copy(U.begin(), U.end(), head);
                head = copy(U.begin(), U.end(), second.begin());
                copy(L.begin(), L.end(), head);
                if (inversions(src, first, w) + inversions(dst, second, w) != A - h.q)
                    throw runtime_error("Inversion area");
                int front = graph.route(src, first, w, variable);
                return front <= allowance &&
                       front + graph.route(dst, second, w, variable) <= allowance;
            };
            if (stage == 0) {
                if (gather(src, dst, w, mask) + gather(dst, src, w, 255 ^ mask) <= allowance)
                    return true;
            } else if (stage == 1) {
                Vec lower, upper;
                for (int i : dst)
                    if (mask >> i & 1)
                        lower.push_back(i);
                for (int i : src)
                    if (!(mask >> i & 1))
                        upper.push_back(i);
                if (cost(lower, upper))
                    return true;
            } else {
                auto lows = compatible(mask, src, dst), ups = compatible(255 ^ mask, src, dst);
                for (const auto &lower : lows)
                    for (const auto &upper : ups)
                        if (cost(lower, upper))
                            return true;
            }
        }
    }
    return false;
}

// Worst excess of the two ordinary gatherings at the fixed donor seam.
// A width of at least two affects rectangle excess only through its residue.
int uniform_excess(const Shape &shape) {
    Line w = shape.lengths, source{};
    iota(source.begin(), source.end(), 0);
    Vec key(shape.target.begin(), shape.target.end());
    key.push_back(shape.positive);
    for (int i = 0; i < 6; ++i) {
        if (w[i] >= 2)
            w[i] = 2 + (w[i] - 2) % 3;
        key.push_back(w[i]);
    }
    static map<Vec, int> cache;
    if (auto it = cache.find(key); it != cache.end())
        return it->second;
    int choices = 1, worst = 0;
    for (int i = 0; i < 6; ++i)
        if (shape.fixed >> i & 1)
            choices *= 4;
    for (int code = 0; code < choices; ++code) {
        int x = code;
        for (int i = 0; i < 6; ++i)
            if (shape.fixed >> i & 1) {
                w[i] = 1 + x % 4;
                x /= 4;
            }
        for (int picked = shape.fixed;; picked = (picked - 1) & shape.fixed) {
            for (int c = 0; c <= 4; ++c)
                for (int d = 0; d <= 4; ++d) {
                    if (!c && !d)
                        continue;
                    int best = 1000;
                    for (int last = 0; last < 2; ++last) {
                        w[6] = last ? d : c;
                        w[7] = last ? c : d;
                        int mask = shape.positive | picked | (1 << (6 + last));
                        best = min(best, gather(source, shape.target, w, mask) +
                                             gather(shape.target, source, w, 255 ^ mask));
                    }
                    worst = max(worst, best);
                }
            if (!picked)
                break;
        }
    }
    cache.emplace(key, worst);
    return worst;
}
void actual_prices() {
    int f, q, m;
    int counts[4]{};
    while (cin >> f >> q >> m) {
        Vec p(m), cuts(f);
        for (int &i : p)
            cin >> i;
        for (int &i : cuts)
            cin >> i;
        Shape s(m, q, p, cuts);
        int colored;
        cin >> colored;
        Line w = s.lengths;
        for (int i = 0; i < 6; ++i)
            if (s.fixed >> i & 1)
                cin >> w[i];
        cin >> w[6] >> w[7];
        int g = 0;
        for (int i = 0; i < 8; ++i)
            if (((s.fixed | 192) >> i & 1) && w[i] >= 2)
                g |= 1 << i;
        int b = s.p + total(w, colored) + w[6], delta = 2 * b - total(w, 255), stage = 0;
        for (; stage < 3; ++stage)
            if (fits(s, w, colored, g, b, delta * delta / 4, stage))
                break;
        ++counts[stage];
        if (stage == 3) {
            cout << f << ' ' << q << ' ' << m;
            for (int i : p)
                cout << ' ' << i;
            for (int i : cuts)
                cout << ' ' << i;
            cout << ' ' << colored;
            for (int i = 0; i < 6; ++i)
                if (s.fixed >> i & 1)
                    cout << ' ' << w[i];
            cout << ' ' << w[6] << ' ' << w[7] << '\n';
        }
    }
    if (!cin.eof())
        throw runtime_error("Invalid endpoint stream");
    cerr << "balanced direct " << counts[0] << " normal " << counts[1] << " common " << counts[2]
         << " remaining " << counts[3] << '\n';
}
int main(int argc, char **argv) {
    if (argc == 2 && string(argv[1]) == "balanced") {
        actual_prices();
        return 0;
    }

    if (argc != 2 || string(argv[1]) != "normalized")
        return 2;
    uint64_t shapes = 0, uniform = 0, support = 0;
    int f, q, m;
    uint64_t seen = 0, direct = 0, graph1 = 0, graph2 = 0, open = 0, small = 0;
    while (cin >> f >> q >> m) {
        Vec p(m), cuts(f);
        for (int &i : p)
            cin >> i;
        for (int &i : cuts)
            cin >> i;
        ++shapes;
        Shape shape(m, q, p, cuts);
        int e = uniform_excess(shape);
        if (e <= q + 4) {
            ++uniform;
            continue;
        }
        if (m <= 6 || (f == 1 && m <= 12)) {
            ++support;
            continue;
        }
        int total_fixed = 1;
        for (int i = 1; i < f; ++i)
            total_fixed *= 4;
        for (int code = 0; code < total_fixed; ++code) {
            Line w = shape.lengths;
            int x = code;
            for (int j = 0; j < 6; ++j)
                if (shape.fixed >> j & 1) {
                    w[j] = 1 + x % 4;
                    x /= 4;
                }
            for (int colored = shape.fixed;; colored = (colored - 1) & shape.fixed) {
                for (int c = 0; c <= 4; ++c)
                    for (int d = 0; d <= 4; ++d) {
                        if (!c && !d)
                            continue;
                        w[6] = c;
                        w[7] = d;
                        int growing = 0;
                        for (int j = 0; j < 8; ++j)
                            if ((shape.fixed | 192) >> j & 1 && w[j] >= 2)
                                growing |= 1 << j;
                        if (c < 2 && d < 2) {
                            bool ok = true;
                            for (int j = 0; j < 6; ++j)
                                if ((shape.fixed >> j & 1) && w[j] > c + d)
                                    ok = false;
                            if (!ok)
                                continue;
                        }
                        int n = total(w, 255);
                        if (!growing && n <= 20) {
                            ++small;
                            continue;
                        }
                        int b = shape.p + total(w, colored) + c, delta = 2 * b - n,
                            H = delta * delta / 4;
                        if ((delta < 0 && (growing & (colored | 64))) ||
                            (delta > 0 && (growing & (255 ^ (colored | 64)))))
                            H = 0;
                        ++seen;
                        if (fits(shape, w, colored, growing, b, H, 0)) {
                            ++direct;
                            continue;
                        }
                        if (fits(shape, w, colored, growing, b, H, 1)) {
                            ++graph1;
                            continue;
                        }
                        if (fits(shape, w, colored, growing, b, H, 2)) {
                            ++graph2;
                            continue;
                        }
                        ++open;
                        cout << e << ' ' << f << ' ' << q << ' ' << m;
                        for (int v : p)
                            cout << ' ' << v;
                        for (int v : cuts)
                            cout << ' ' << v;
                        cout << ' ' << colored;
                        for (int j = 0; j < 6; ++j)
                            if (shape.fixed >> j & 1)
                                cout << ' ' << w[j];
                        cout << ' ' << c << ' ' << d << '\n';
                    }
                if (!colored)
                    break;
            }
        }
    }
    if (!cin.eof())
        throw runtime_error("Invalid moving-order stream");
    cerr << "shapes " << shapes << " uniform " << uniform << " support " << support << " priced "
         << seen << " direct " << direct << " normal " << graph1 << " common " << graph2
         << " residual " << open << " small " << small << "\n";
}
