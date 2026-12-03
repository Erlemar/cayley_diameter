// Standalone C++17 Verifier for Task AGY-25:
// Guarded Within-Gap Triple-Interval Transport, Unconditional Equation (1108) &
// Cut-Protection Obstructions, Two-Sided Mark-Cloud Algebra, and the
// 334,770,724-Core Arbitrary Left/Right Seam-Choice Six-Mark Theorem.
//
// Compile & run:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror \
//       verify_within_gap_triple_transport.cpp -o verify_within_gap_triple_transport
//   ./verify_within_gap_triple_transport

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#define AGY25_REQUIRE(cond)                                                     \
    do {                                                                        \
        if (!(cond)) {                                                          \
            std::cerr << "AGY-25 ASSERTION FAILED at line " << __LINE__ << ": " \
                      << #cond << "\n";                                         \
            std::exit(1);                                                       \
        }                                                                       \
    } while (0)

namespace {

using std::array;
using std::map;
using std::pair;
using std::set;
using std::string;
using std::tuple;
using std::unordered_map;
using std::vector;

constexpr int INF = 63;
constexpr int MENU_MIN_D = -6;
constexpr int MENU_MAX_D = 9;
constexpr int MENU_ND = MENU_MAX_D - MENU_MIN_D + 1;

inline int mod_pos(int a, int m) {
    int r = a % m;
    return r < 0 ? r + m : r;
}

inline int floor_div(int a, int b) {
    int q = a / b, r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) --q;
    return q;
}

inline int ch_id(char c) {
    return c == 'A' ? 0 : (c == 'B' ? 1 : (c == 'C' ? 2 : 3));
}
inline int letter_q(char c) {
    return (c == 'A' || c == 'C') ? 1 : (c == 'B' ? 2 : 0);
}
inline int letter_w(char c) {
    return c == 'A' ? 2 : ((c == 'B' || c == 'C') ? 3 : 1);
}

int word_q(const string& w) {
    int s = 0;
    for (char c : w) s += letter_q(c);
    return s;
}

int word_w(const string& w) {
    int s = 0;
    for (char c : w) s += letter_w(c);
    return s;
}

pair<int, int> fiber_f(const string& w) {
    int a = 0, d = 0;
    for (char c : w) {
        if (c == 'A') a = (a + 1) % 6;
        else if (c == 'B') d = (d + 1) % 3;
        else if (c == 'C') d = (d + 2) % 3;
    }
    return {a, d};
}

int f9_id(const string& w) {
    int a = 0, d = 0;
    for (char c : w) {
        if (c == 'A') a = (a + 1) % 3;
        else if (c == 'B') d = (d + 1) % 3;
        else if (c == 'C') d = (d + 2) % 3;
    }
    return 3 * a + d;
}

int count_bc_runs(const string& g) {
    int r = 0;
    bool in_bc = false;
    for (char c : g) {
        if (c == 'B' || c == 'C') {
            if (!in_bc) { ++r; in_bc = true; }
        } else {
            in_bc = false;
        }
    }
    return r;
}

long long cap_b_n(int n) {
    AGY25_REQUIRE(n == 9 || n >= 11);
    return (1LL * n * n + 15) / 12;
}

vector<int> perm_word(const string& w) {
    vector<int> p;
    for (char c : w) {
        int s = static_cast<int>(p.size());
        if (c == 'A') { p.push_back(s + 1); p.push_back(s); }
        else if (c == 'B') { p.push_back(s + 1); p.push_back(s + 2); p.push_back(s); }
        else if (c == 'C') { p.push_back(s + 2); p.push_back(s); p.push_back(s + 1); }
        else if (c == 'M') { p.push_back(s); }
        else { AGY25_REQUIRE(false); }
    }
    return p;
}

vector<int> boundaries(const string& w) {
    vector<int> cuts;
    cuts.reserve(w.size());
    int s = 0;
    for (char c : w) {
        cuts.push_back(s);
        s += letter_w(c);
    }
    return cuts;
}

inline void rot_linear_inplace(vector<int>& p, int mv) {
    int n = static_cast<int>(p.size());
    int s = std::abs(mv) - 1;
    AGY25_REQUIRE(0 <= s && s + 4 <= n);
    if (mv > 0) {
        int t = p[s]; p[s] = p[s + 1]; p[s + 1] = p[s + 2]; p[s + 2] = p[s + 3]; p[s + 3] = t;
    } else {
        int t = p[s + 3]; p[s + 3] = p[s + 2]; p[s + 2] = p[s + 1]; p[s + 1] = p[s]; p[s] = t;
    }
}

inline void rot_circ_inplace(vector<int>& p, int mv) {
    int n = static_cast<int>(p.size());
    int s = mod_pos(std::abs(mv) - 1, n);
    int i0 = s, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
    if (mv > 0) {
        int t = p[i0]; p[i0] = p[i1]; p[i1] = p[i2]; p[i2] = p[i3]; p[i3] = t;
    } else {
        int t = p[i3]; p[i3] = p[i2]; p[i2] = p[i1]; p[i1] = p[i0]; p[i0] = t;
    }
}

vector<int> apply_circ(vector<int> p, const vector<int>& mvs) {
    for (int mv : mvs) rot_circ_inplace(p, mv);
    return p;
}

vector<int> invert_word(const vector<int>& w) {
    vector<int> out;
    out.reserve(w.size());
    for (auto it = w.rbegin(); it != w.rend(); ++it) out.push_back(-(*it));
    return out;
}

vector<int> shift_word(int n, int off, const vector<int>& w) {
    vector<int> out;
    out.reserve(w.size());
    for (int mv : w) {
        int st = mod_pos((std::abs(mv) - 1) + off, n) + 1;
        out.push_back(mv > 0 ? st : -st);
    }
    return out;
}

int step_cut(int n, int cut, int direction, int mv) {
    int ins = mod_pos(cut - std::abs(mv) + 1, n);
    if (ins < 1 || ins > 3) return cut;
    if (mv > 0) return cut + (direction > 0 ? 4 - ins : -1);
    return cut + (direction > 0 ? 1 : -ins);
}

// ============================================================================
// Two-Part (191) Charts, Simultaneous Insertion (121), & Scheduling (1091)
// ============================================================================

struct Chart191 {
    vector<int> sig;
    int e = 0;
    vector<int> front;
    vector<int> back;
};

bool is_common_cut_191(int n, int b, const vector<int>& front, const vector<int>& back, int dc) {
    int la = dc, ra = dc;
    for (int mv : front) {
        la = step_cut(n, la, -1, mv);
        ra = step_cut(n, ra, 1, mv);
    }
    int lc = dc, rc = dc;
    for (auto it = back.rbegin(); it != back.rend(); ++it) {
        int m = -(*it);
        lc = step_cut(n, lc, -1, m);
        rc = step_cut(n, rc, 1, m);
    }
    return ra <= b + lc && la >= b - n + rc;
}

int verify_chart_191(const Chart191& ch, const vector<int>& req_cuts = {}) {
    int n = static_cast<int>(ch.sig.size());
    AGY25_REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    for (int mv : ch.front) {
        AGY25_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        AGY25_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) AGY25_REQUIRE(q[i] == i);
    for (int dc : req_cuts) AGY25_REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
    return 3 * static_cast<int>(ch.front.size() + ch.back.size()) - ch.e * (n - ch.e);
}

vector<int> exchange_blocks(int start, int a, int b, int size) {
    vector<int> out;
    if (a == 0 || b == 0) return out;
    if (b % 3 == 0) {
        for (int off = 0; off < b; off += 3)
            for (int head = a - 1; head >= 0; --head)
                out.push_back(mod_pos(start + off + head, size) + 1);
    } else if (a % 3 == 0) {
        for (int off = a - 3; off >= 0; off -= 3)
            for (int head = 0; head < b; ++head)
                out.push_back(-(mod_pos(start + off + head, size) + 1));
    } else {
        AGY25_REQUIRE(false);
    }
    return out;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    AGY25_REQUIRE(((n - left.e) % 3 == 0 || right.e % 3 == 0) &&
                  ((h - right.e) % 3 == 0 || left.e % 3 == 0));
    int size = n + h;
    vector<int> first = left.front;
    auto sh_bf = shift_word(size, n, right.front);
    first.insert(first.end(), sh_bf.begin(), sh_bf.end());
    auto ex1 = exchange_blocks(left.e, n - left.e, right.e, size);
    first.insert(first.end(), ex1.begin(), ex1.end());

    vector<int> second = exchange_blocks(n - left.e, h - right.e, left.e, size);
    second.insert(second.end(), left.back.begin(), left.back.end());
    auto sh_bb = shift_word(size, n, right.back);
    second.insert(second.end(), sh_bb.begin(), sh_bb.end());

    vector<int> sig = left.sig;
    for (int v : right.sig) sig.push_back(n + v);
    return {sig, left.e + right.e, first, second};
}

int embedded_slot(int n, const vector<int>& cuts, int i) {
    int s = 0;
    for (int d : cuts) s += 1 + floor_div(i - d, n);
    return i + 3 * s;
}

vector<int> packet_starts_one(int n, const vector<pair<int, int>>& packets, const vector<int>& cuts) {
    vector<int> starts(cuts.size(), 0);
    set<int> residues;
    for (int d : cuts) residues.insert(mod_pos(d, n));
    for (int res : residues) {
        vector<int> grp;
        for (size_t j = 0; j < cuts.size(); ++j)
            if (mod_pos(cuts[j], n) == res) grp.push_back(static_cast<int>(j));
        std::sort(grp.begin(), grp.end(), [&](int a, int b) {
            return std::make_tuple(-cuts[a], packets[a].second, a) <
                   std::make_tuple(-cuts[b], packets[b].second, b);
        });
        int gsz = static_cast<int>(grp.size());
        for (int k = 0; k < gsz; ++k) {
            int j = grp[k];
            starts[j] = embedded_slot(n, cuts, cuts[j]) - 3 * (gsz - k);
        }
    }
    return starts;
}

void rotate_unwrapped(vector<int>& w, int mv) {
    int n = static_cast<int>(w.size());
    int i = std::abs(mv) - 1;
    int a[4], res[4];
    for (int k = 0; k < 4; ++k) a[k] = w[(i + k) % n] + ((i + k) / n) * n;
    if (mv > 0) { res[0] = a[1]; res[1] = a[2]; res[2] = a[3]; res[3] = a[0]; }
    else        { res[0] = a[3]; res[1] = a[0]; res[2] = a[1]; res[3] = a[2]; }
    for (int k = 0; k < 4; ++k) {
        int j = i + k;
        w[j % n] = res[k] - (j / n) * n;
    }
}

vector<int> stage_one_interval(int n, const vector<pair<int, int>>& packets,
                               const vector<int>& before, const vector<int>& after, int mv = 0) {
    int size = n + 3 * static_cast<int>(packets.size());
    vector<int> w(size, 0), lengths(size, 0);
    vector<int> old_src(n), old_dst(n);
    for (int i = 0; i < n; ++i) {
        old_src[i] = embedded_slot(n, before, i);
        old_dst[i] = embedded_slot(n, after, i);
    }
    auto p_src = packet_starts_one(n, packets, before);
    auto p_dst = packet_starts_one(n, packets, after);
    auto assign = [&](int src, int dst, int width) {
        lengths[mod_pos(dst, size)] = width;
        for (int j = 0; j < width; ++j)
            w[mod_pos(src + j, size)] = dst + j - floor_div(src + j, size) * size;
    };
    int start = std::abs(mv) - 1;
    for (int i = 0; i < n; ++i) {
        int tgt = i;
        int k = mod_pos(i - start, n);
        if (mv != 0 && k < 4) tgt += (mv > 0) ? (k == 0 ? 3 : -1) : (k == 3 ? -3 : 1);
        assign(old_src[i], old_dst[mod_pos(tgt, n)] + floor_div(tgt, n) * size, 1);
    }
    for (size_t j = 0; j < p_src.size(); ++j) assign(p_src[j], p_dst[j], 3);

    vector<int> res;
    auto emit = [&](int at, int sgn) {
        int letter = sgn * (mod_pos(at, size) + 1);
        rotate_unwrapped(w, letter);
        res.push_back(letter);
    };
    if (mv != 0) {
        int length = embedded_slot(n, before, start + 3) - embedded_slot(n, before, start);
        for (int off = 0; off < length; off += 3) {
            if (mv > 0) emit(embedded_slot(n, before, start) + off, 1);
            else        emit(embedded_slot(n, before, start + 3) - 3 - off, -1);
        }
    }
    while (true) {
        bool moved = false;
        for (int i = 0; i < size; ++i) {
            int a = w[i];
            int left = lengths[mod_pos(a, size)];
            if (!left) continue;
            int j = i + left;
            int b = w[j % size] + (j / size) * size;
            if (a < b) continue;
            int right = lengths[mod_pos(b, size)];
            if (left == 1 && right == 3) emit(i, 1);
            else if (left == 3 && right == 1) emit(i, -1);
            else for (int k = 0; k < 3; ++k) emit(i + k, -1);
            moved = true;
            break;
        }
        if (!moved) {
            for (int i = 0; i < size; ++i) AGY25_REQUIRE(w[i] == i);
            return res;
        }
    }
}

Chart191 insert_many_191(const Chart191& tile, vector<pair<int, Chart191>> intervals) {
    std::sort(intervals.begin(), intervals.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
    });
    vector<pair<int, Chart191>> non_empty;
    for (auto& kv : intervals)
        if (!kv.second.sig.empty()) non_empty.push_back(std::move(kv));
    if (non_empty.empty()) return tile;

    int n = static_cast<int>(tile.sig.size());
    int b = tile.e;
    struct Piece { int d, at; Chart191 ch; };
    vector<Piece> pieces;
    vector<pair<int, int>> packets;
    int extra = 0, added_left = 0, inside_area = 0, inside_len = 0;
    for (const auto& kv : non_empty) {
        int d = kv.first;
        const Chart191& inner = kv.second;
        int h = static_cast<int>(inner.sig.size());
        AGY25_REQUIRE(0 <= d && d < n);
        AGY25_REQUIRE(pieces.empty() || pieces.back().d < d);
        AGY25_REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && 0 <= inner.e && inner.e <= h);
        AGY25_REQUIRE(is_common_cut_191(n, b, tile.front, tile.back, d));
        pieces.push_back({d, d + extra, inner});
        for (int j = 0; j < inner.e / 3; ++j) packets.push_back({d, -1});
        for (int j = 0; j < (h - inner.e) / 3; ++j) packets.push_back({d, 1});
        extra += h;
        added_left += inner.e;
        inside_area += inner.e * (h - inner.e);
        inside_len += static_cast<int>(inner.front.size() + inner.back.size());
    }
    int size = n + extra, offset = b + added_left;
    vector<int> signs, cuts, goals;
    for (const auto& pk : packets) {
        signs.push_back(pk.second);
        cuts.push_back(pk.first);
        goals.push_back(pk.first + (pk.second > 0 ? b : b - n));
    }
    auto advance = [&](const vector<int>& word) {
        vector<int> out;
        for (int m : word) {
            vector<int> ends(cuts.size()), outside(cuts.size());
            for (size_t j = 0; j < cuts.size(); ++j) {
                ends[j] = step_cut(n, cuts[j], signs[j], m);
                AGY25_REQUIRE(signs[j] * (goals[j] - ends[j]) >= 0);
                outside[j] = (signs[j] * m > 0) ? ends[j] : cuts[j];
            }
            if (cuts != outside) {
                auto stg = stage_one_interval(n, packets, cuts, outside);
                out.insert(out.end(), stg.begin(), stg.end());
            }
            auto stg2 = stage_one_interval(n, packets, outside, ends, m);
            out.insert(out.end(), stg2.begin(), stg2.end());
            cuts = std::move(ends);
        }
        return out;
    };

    vector<int> first;
    for (const auto& pc : pieces) {
        auto sh = shift_word(size, pc.at, pc.ch.front);
        first.insert(first.end(), sh.begin(), sh.end());
    }
    auto adv_f = advance(tile.front);
    first.insert(first.end(), adv_f.begin(), adv_f.end());

    vector<int> mid(cuts.size());
    for (size_t j = 0; j < cuts.size(); ++j)
        mid[j] = (signs[j] > 0) ? std::max(cuts[j], b) : std::min(cuts[j], b);
    if (mid != cuts) {
        auto st = stage_one_interval(n, packets, cuts, mid);
        first.insert(first.end(), st.begin(), st.end());
        cuts = std::move(mid);
    }

    vector<int> second = advance(shift_word(n, b, tile.back));
    if (cuts != goals) {
        auto st = stage_one_interval(n, packets, cuts, goals);
        second.insert(second.end(), st.begin(), st.end());
    }
    second = shift_word(size, -offset, second);
    for (const auto& pc : pieces) {
        auto sh = shift_word(size, pc.at, pc.ch.back);
        second.insert(second.end(), sh.begin(), sh.end());
    }

    vector<int> old_idx(n, 0);
    for (int i = 0; i < n; ++i) {
        int s = i;
        for (const auto& pc : pieces)
            if (pc.d <= i) s += static_cast<int>(pc.ch.sig.size());
        old_idx[i] = s;
    }
    vector<int> embedded(size);
    std::iota(embedded.begin(), embedded.end(), 0);
    for (int i = 0; i < n; ++i) embedded[old_idx[i]] = old_idx[tile.sig[i]];
    for (const auto& pc : pieces) {
        int h = static_cast<int>(pc.ch.sig.size());
        for (int j = 0; j < h; ++j) embedded[pc.at + j] = pc.at + pc.ch.sig[j];
    }

    int cross_area = offset * (size - offset) - b * (n - b) - inside_area;
    AGY25_REQUIRE(static_cast<int>(first.size() + second.size()) ==
                  static_cast<int>(tile.front.size() + tile.back.size()) + inside_len + cross_area / 3);
    Chart191 res{embedded, offset, first, second};
    int base_pr = verify_chart_191(tile);
    int new_pr = verify_chart_191(res);
    AGY25_REQUIRE(new_pr == base_pr + (3 * inside_len - inside_area));
    return res;
}

struct Atom1069 { int start_pos, width, travel_d; };

vector<int> schedule_1069(int n, const vector<Atom1069>& atoms) {
    if (atoms.empty()) return {};
    size_t m_cnt = atoms.size();
    vector<int> cur_x(m_cnt), cur_w(m_cnt), rem_d(m_cnt);
    for (size_t i = 0; i < m_cnt; ++i) {
        cur_x[i] = atoms[i].start_pos;
        cur_w[i] = atoms[i].width;
        rem_d[i] = atoms[i].travel_d;
    }
    for (size_t i = 0; i < m_cnt; ++i) {
        int hi = (cur_w[i] == 1 ? 3 : 1);
        AGY25_REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        AGY25_REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
    }
    vector<int> word;
    while (true) {
        bool any_left = false;
        for (int d : rem_d) if (d > 0) any_left = true;
        if (!any_left) break;
        bool prog = false;
        for (size_t i = 0; i < m_cnt; ++i) {
            int hi = (cur_w[i] == 1 ? 3 : 1);
            if (rem_d[i] < hi) continue;
            size_t ni = (i + 1) % m_cnt;
            int nx = cur_x[ni] + (ni == 0 ? n : 0);
            if (nx - cur_x[i] - cur_w[i] >= hi) {
                int st = mod_pos(cur_x[i], n) + 1;
                word.push_back(cur_w[i] == 1 ? st : -st);
                cur_x[i] += hi;
                rem_d[i] -= hi;
                prog = true;
                break;
            }
        }
        AGY25_REQUIRE(prog);
    }
    return word;
}

vector<int> compose_circle_191(int n, int b, const vector<Chart191>& tiles) {
    AGY25_REQUIRE(!tiles.empty());
    if (tiles.size() == 1) {
        const auto& c = tiles[0];
        AGY25_REQUIRE(static_cast<int>(c.sig.size()) == n && c.e == b);
        vector<int> res = c.front;
        auto sh_b = shift_word(n, b, c.back);
        res.insert(res.end(), sh_b.begin(), sh_b.end());
        return res;
    }
    vector<int> U_all, V_all;
    vector<Atom1069> atoms;
    int off = 0;
    for (const auto& c : tiles) {
        int nt = static_cast<int>(c.sig.size());
        int a_i = nt - c.e;
        int qa = a_i / 3, ra = a_i % 3;
        auto sh_f = shift_word(n, off, c.front);
        U_all.insert(U_all.end(), sh_f.begin(), sh_f.end());
        for (int j = 0; j < qa; ++j) atoms.push_back({off + c.e + 3 * j, 3, b - c.e});
        for (int r = 0; r < ra; ++r) atoms.push_back({off + c.e + 3 * qa + r, 1, b - c.e});
        auto sh_b = shift_word(n, mod_pos(off + b, n), c.back);
        V_all.insert(V_all.end(), sh_b.begin(), sh_b.end());
        off += nt;
    }
    AGY25_REQUIRE(off == n);
    auto mid = schedule_1069(n, atoms);
    vector<int> res = std::move(U_all);
    res.insert(res.end(), mid.begin(), mid.end());
    res.insert(res.end(), V_all.begin(), V_all.end());
    return res;
}

struct FullChart {
    string w;
    int n = 0, qw = 0, e = 0, de = 0, price = 0;
    Chart191 ch;
};

array<FullChart, 4> dihedral_4_charts(const FullChart& fc) {
    int n = fc.n;
    auto mir = [&](const vector<int>& seq) {
        vector<int> out;
        out.reserve(seq.size());
        for (int m : seq) out.push_back((m > 0 ? -1 : 1) * (n - std::abs(m) - 2));
        return out;
    };
    string inv_w = fc.w;
    for (char& c : inv_w) {
        if (c == 'B') c = 'C';
        else if (c == 'C') c = 'B';
    }
    string rev_inv(inv_w.rbegin(), inv_w.rend());
    string rev_w(fc.w.rbegin(), fc.w.rend());
    auto ub = invert_word(fc.ch.back);
    auto uf = invert_word(fc.ch.front);
    auto mk = [&](const string& s, int e, vector<int> f, vector<int> b) -> FullChart {
        int q = word_q(s);
        return {s, n, q, e, e - q, fc.price, {perm_word(s), e, std::move(f), std::move(b)}};
    };
    return {{
        fc,
        mk(rev_inv, n - fc.e, mir(fc.ch.front), mir(fc.ch.back)),
        mk(inv_w, n - fc.e, ub, uf),
        mk(rev_w, fc.e, mir(ub), mir(uf)),
    }};
}

// ============================================================================
// Self-Contained 376-Orbit Guarded Seed Bank + Neutral Lifting Seeds
// ============================================================================

const char* const AGY25_SEEDS_376[] = {
    "AAAAA 3 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAAA 4 3 2 1 -4 -4 -1 7 -4 7 -4 3",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAAB 6 -3 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAAAB 7 -3 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAABB 9 -3 9 4 -7 -8 -11 -12 2 5 -8 -9 -5 -2 8 -5 7 -6 11 10 8 7 4",
    "AAAAAM 5 3 0 -4 -5 2 -1 8 -5 7 -5 3 2 -6",
    "AAAAAMA 4 0 3 -6 3 2 8 -6 -7 4 -2 -3 -9 -6 -10",
    "AAAAAMA 6 0 3 2 -5 -6 -5 -2 -6 -3 9 -6 -3 9 -6 -7 -10",
    "AAAAAMB 8 -3 8 6 3 2 -4 -9 -10 7 6 6 9 5 8 -2 -3 6",
    "AAAAAMMA 5 0 5 -6 -8 3 2 -5 8 -6 -7 4 -2 -3 -9 -6 -10 -11",
    "AAAAAMMMA 6 0 14 -4 10 -7 -8 1 11 6 -8 5 -10 4 1 -7 4 -7 -4 -8 11",
    "AAAAB 5 0 4 -6 -7 4 3 6 5 -2 5 -2 1",
    "AAAAB 6 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAAABA 9 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AAAABAAM 10 0 2 -11 8 -4 -1 7 -4 -1 10 7 -4 6 -8 6 -3 -9 6 4 13 -10 -11",
    "AAAABB 8 0 5 7 6 -9 3 6 5 -3 8 6 -3 11 9 6 5 2 1",
    "AAAABB 9 0 3 7 6 -9 -4 -1 5 -3 8 6 -4 11 9 6 5 2",
    "AAAABBA 6 -3 8 -2 -4 -6 -7 5 3 -9 -6 10 9 7 -5 -6 -8 12 -10 -2 -11 -13",
    "AAAABBA 10 3 5 6 9 2 5 8 -4 -5 3 8 7 -4 2 -9 7 6 11 -9 -10 -12 -9 -13",
    "AAAABBA 12 3 3 6 9 -12 -2 5 -2 -4 1 -4 -6 9 -7 8 12 11 8 -9",
    "AAAAMA 5 3 0 -4 -5 2 -1 8 -5 8 -5 3 2 -6",
    "AAAAMAA 6 0 4 4 -7 1 4 6 -4 -1 -5 -8 10 9 7 6 4",
    "AAAAMAAB 9 0 4 -11 8 4 7 -5 -6 4 -1 -7 -8 10 -8 6 4 -1 -9 13 -10 7 4 -11",
    "AAAAMAB 5 -3 9 -7 -9 -10 -2 -4 -6 -7 5 3 9 -6 -7 5 -2",
    "AAAAMAMA 5 0 9 -7 -9 -10 8 -4 6 1 -4 -5 -7 -4 -1 10 -7 -4",
    "AAAAMB 6 0 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMBAM 9 -3 9 4 -7 -8 -11 -12 2 5 -8 -9 6 5 -2 -7 5 4 -8 11",
    "AAAAMBM 6 0 3 -8 5 4 7 -4 -1 10 7 -4 -1 7 -4 -5 -8",
    "AAAAMM 4 0 1 2 -4 -6 3 -6 -7 4 2",
    "AAAAMMAMMA 7 0 5 -12 -9 2 6 5 -7 10 -8 -4 -5 -8 -9 -11 -12 7 -9 6 3 -9 2 6",
    "AAAAMMMAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 12 -9 6 -4 12 -9 6 5 2",
    "AAAB 3 3 3 1 -4 1 -4 6 -4 3",
    "AAAB 6 3 1 4 -1 3 -1 4 -5 6",
    "AAABA 5 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAABAA 4 3 1 2 -7 -8 6 -3 10 -8 -9 6 -4 6 5 2",
    "AAABAA 6 3 1 4 -5 -6 4 -1 -7 -8 10 -8 6 3 -1 -9 6 4",
    "AAABAA 7 3 1 5 -4 -1 -5 -6 8 -6 4 -1 -7 4 3 -9 -10 8",
    "AAABAA 9 3 2 6 -9 -2 5 -2 -4 1 -4 -6 9 7 -8 7",
    "AAABAA 10 3 8 -3 5 4 9 -7 8 -10 8 -1 4 -1",
    "AAABBA 8 0 3 2 5 -8 -4 -5 8 -5 3 2 8 -5 11 10 8 -5 8",
    "AAABBAA 9 -3 6 -12 9 5 8 4 7 7 -4 -1 10 7 -4 -1 7 -4 -5 -8 -9 -11 -12",
    "AAABMA 6 0 2 5 4 -4 -1 7 -4 -1 7 -4 -5 -8 -9",
    "AAABMMB 9 -3 4 -9 -10 4 7 -4 -1 6 5 -2 -7 5 4 -8 -9",
    "AAABMMC 8 -3 2 -9 6 6 5 -2 -7 5 4 -1 -8 -9 -10 7 4 2",
    "AAAM 3 3 5 -2 4 -2 1 -3",
    "AAAMAA 3 3 9 -5 -7 -8 6 -2 4 -3 1 -3",
    "AAAMAA 5 3 0 -4 -5 3 -1 8 -5 8 -5 3 2 -6",
    "AAAMAAA 6 0 5 -9 3 2 -5 -6 -5 -2 -6 -3 9 8 -5 8 -5",
    "AAAMAAAM 6 0 14 -2 9 7 6 -3 1 5 -8 5 -3 -11 -8 5 4 -6 9",
    "AAAMAAB 8 -3 11 9 -2 -4 -5 8 -6 7 -10 7 3 6 6 5 -2 9",
    "AAAMAAMA 5 0 2 2 -5 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAAMA 6 0 6 -7 -10 4 -7 1 4 -6 -7 4 10 9 -7 4 -1 -7 4",
    "AAAMAAMMA 6 0 4 -9 2 -5 -6 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2 -12",
    "AAAMAB 6 0 4 -7 -8 5 4 -4 -1 7 -4 -1 6 -4 -5",
    "AAAMAM 4 0 2 -5 2 -4 7 -5 2 -5 2",
    "AAAMAMA 6 3 1 4 -4 -1 -5 -6 3 -1 9 -6 9 -6 4 -7",
    "AAAMAMAA 5 0 2 2 -5 -7 -8 6 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAMB 9 0 6 3 6 2 5 -8 -9 -2 -3 -5 7 6 -8",
    "AAAMAMBA 9 3 3 8 4 7 -4 -1 -5 -6 4 -1 8 -6 11 9 -6 4 -7 -8 -10 -12",
    "AAAMB 4 3 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMB 7 3 1 5 -1 3 -1 -4 7 5 3",
    "AAAMBA 6 0 9 8 -9 6 -2 -3 5 -8 5 4 6 5 -2",
    "AAAMBB 6 -3 9 -3 -5 -6 4 2 -8 -5 -9 -6 -5 8 -2 -5",
    "AAAMBBA 9 0 2 6 -9 6 -4 -1 6 -3 9 8 6 -4 6 12 11 9 8 5 2",
    "AAAMBM 6 -3 7 6 -2 -3 5 -8 5 4 5 -2",
    "AAAMBMA 4 0 3 -6 3 2 8 -6 -7 5 -2 -3 -9 -6 -10",
    "AAAMMA 4 0 1 2 -4 -5 7 -5 3 2 -6",
    "AAAMMAAA 5 0 3 -8 2 -5 -7 -8 11 -8 6 -3 6 11 -8 5 4 2",
    "AAAMMAAMA 6 0 3 2 -5 -6 -7 -8 -9 6 -3 -5 -10 7 12 -10 -11 8 6 4 2",
    "AAAMMAMA 4 -3 6 -6 -9 3 -6 3 2 9 8 -5 -2 -6",
    "AAAMMAMMAA 7 0 5 -12 2 -9 6 5 9 7 12 -5 10 8 7 6 -2 -3 -9 6 -11 -3 6 -8",
    "AAAMMB 5 -3 6 -2 -4 -6 -7 5 3 6 5 -2",
    "AAAMMMA 5 0 2 2 -5 -4 -5 7 -5 3 2 -6 -8",
    "AAAMMMAAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 -5 12 -9 7 12 -9 6 4 2",
    "AAB 3 0 3 3 -2 -2 -2",
    "AABA 6 3 7 -4 5 1 4 -6 1 4",
    "AABAA 6 0 4 3 2 -5 -6 4 -2 -3 7 6 -8",
    "AABAMM 6 -3 7 -2 -3 -5 -7 -8 6 4 5 -2",
    "AABB 4 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 7 7 -2 -3 5 -6 5 4 -2",
    "AABBAA 8 0 4 6 2 5 -8 -4 -5 8 -5 3 2 8 -5 11 10 8 -5",
    "AABBMA 6 -3 4 3 2 -5 -6 -5 -2 -6 -3 8 -6 -7 -9 -10",
    "AABC 6 0 7 7 4 3 6 2 -4 -5 -2",
    "AABMA 4 -3 4 3 -6 3 2 6 5 -2",
    "AABMA 6 -3 4 3 2 -5 -6 -2 -3 6",
    "AABMA 7 3 2 4 -7 -1 4 -1 7 4 -5",
    "AABMAA 6 0 2 3 -6 6 -3 6 -3 9 8 6 5 2 1",
    "AABMAM 6 -3 4 3 2 -5 -6 5 -2 -3 8 6",
    "AABMBM 6 0 10 -1 -3 7 -4 2 7 -4 -5 -9 -6 6 -3",
    "AABMC 5 0 2 -6 3 -4 7 -4 2 -5 2 1 -6",
    "AABMCC 5 0 10 -2 -3 -5 9 -7 -8 6 4 1 4 9 8 7 -10 6",
    "AABMCC 8 0 7 2 -5 -6 -10 -7 -11 -8 -4 7 -5 2 -5 -6 -8 11 2",
    "AAMA 3 3 5 -2 4 -3 1 -3",
    "AAMAAAB 5 3 2 2 -5 -7 -4 -8 -9 6 -5 2 -5 2 11 10 -8 -5 -9",
    "AAMAAAMA 6 0 3 -10 -7 4 -6 9 -6 5 3 -1 -2 -7 -4 -8 -5 -10 -7",
    "AAMAAAMB 9 -3 7 11 -7 10 9 8 4 7 -5 7 6 3 -1 -2 -4 -5 10 -7",
    "AAMAAAMMA 6 0 15 11 8 7 5 4 -1 4 -6 3 -9 -10 -6 2 -7 5 -7 -8 11",
    "AAMAAB 6 0 2 -7 4 -5 6 9 6 3 -1 -2 -4 -5 -7",
    "AAMAABB 9 0 6 8 7 -10 1 4 7 -4 -1 6 -4 9 7 -4 12 10 7 6 3",
    "AAMAAM 4 0 2 3 2 6 4 -2 -3 -5 -7",
    "AAMAAMAA 6 0 3 -10 -7 4 -6 9 8 -5 8 6 3 -1 -2 -4 -5 -10 -7",
    "AAMAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 5 -8 5 4 9 8 -5 -2 12",
    "AAMAAMB 4 0 5 -9 -5 -6 3 2 8 -6 -7 4 -2 -3 -9",
    "AAMAAMMAA 6 0 4 -9 2 -5 -6 -7 -4 9 -7 -8 -5 2 -5 2 12 11 -8 -5 -9",
    "AAMAB 3 3 7 -3 -5 -7 4 1 -3 1 7",
    "AAMAB 7 3 8 4 7 2 1 -3 5 -6 5",
    "AAMABB 9 -3 5 6 2 5 -8 -9 -2 5 -3 8 5 4",
    "AAMABMA 6 0 3 2 -5 -6 -5 -2 8 -5 8 -5 3 -6 3 -9 -10",
    "AAMAMA 4 0 4 -5 -6 3 2 6 4 -2 -3",
    "AAMAMAA 3 3 0 -7 9 -7 6 -8 5 3 -1 -2 -4",
    "AAMAMAA 6 3 0 -4 -1 -5 -6 4 -1 -7 -4 9 -7 -8 5 3",
    "AAMAMAAMAM 6 0 4 3 2 -5 -6 -8 -5 -2 11 10 -7 10 -12 9 6 -3 -5 -7 -8 -13 -10",
    "AAMAMAAMMA 7 0 9 -1 3 -12 2 -5 9 -7 -8 6 -7 -8 11 10 9 6 5 4 3 -7 -8 -12",
    "AAMAMAMA 6 3 0 -5 -2 -6 -7 4 -2 9 -7 -4 1 -4 -8 -5 -10 -7",
    "AAMAMAMAAM 7 0 14 13 11 9 -7 -8 5 3 -10 -12 2 -7 -9 6 5 9 8 -5 -6 -2 -3 -7",
    "AAMAMB 3 3 0 8 -6 8 7 5 3 -1 -2 -4",
    "AAMAMB 5 3 1 3 -5 -2 7 -4 7 6 -8 5 3 1",
    "AAMAMB 8 3 1 6 -1 4 -1 -3 5 8 6 4",
    "AAMAMBA 6 0 4 3 2 -5 -6 6 9 6 4 -2 -3 -5 -7 -8 -10",
    "AAMAMBMA 9 0 1 7 5 4 -1 -6 4 -1 -7 4 3 9 -7 -8 -10 -11",
    "AAMAMBMB 9 -3 9 11 4 -7 -8 11 2 5 -8 -9 6 5 -2 -8 5 4 10 -7",
    "AAMAMMA 5 0 6 -7 -8 5 3 2 -4 6 5 -2 -3",
    "AAMB 3 0 4 -1 -3 -4 2 -3",
    "AAMBA 4 3 1 2 -4 -6 3 2 7 -5 -6 3",
    "AAMBA 7 3 8 4 7 1 -4 5 1 4 -6",
    "AAMBAMA 9 0 5 6 2 5 -8 -9 -2 -4 6 5 3 9 -6",
    "AAMBB 6 0 3 -6 -7 4 5 4 -1 4 -6 -1 4",
    "AAMBBA 9 3 10 7 10 6 9 4 7 2 -5 6 -8 -2 5 4",
    "AAMBBAM 8 3 17 -3 -4 1 8 7 -4 1 -6 -3 -10 7 -5 -6 -10 -7 -11 -8",
    "AAMBBMA 11 3 11 8 11 -1 2 5 -7 9 2 5 8 -10 3",
    "AAMBBMAMA 6 0 9 10 9 8 -4 -5 8 2 -5 -6 -9 -10 -11 8 -5 -2 13 -11 8 7 -4 -12 -14",
    "AAMBMA 5 3 1 3 -4 -5 -2 -6 3 8 -6 3 1 -7",
    "AAMBMA 8 3 2 7 6 -1 4 -1 -3 7 5 4",
    "AAMBMAA 7 0 8 -6 9 -7 4 -7 -8 2 5 6 5 -2 5 4 9",
    "AAMMA 3 3 1 -3 5 -2 5 -2 1",
    "AAMMAA 3 0 5 -4 1 -7 -4 1 7 -4",
    "AAMMAA 4 0 1 -4 -4 -1 7 -4 -1 7 -4",
    "AAMMAAMA 4 3 1 2 -7 -4 -8 -5 3 10 -8 -9 7 -4 2 -5",
    "AAMMAAMB 9 0 4 -9 -10 4 7 5 4 -1 8 7 4 -1 4 -9 7 6",
    "AAMMAAMMAA 7 0 9 8 -4 7 -10 1 -4 7 6 5 -7 -4 -1 9 -7 -4 -8 -11 13 12 10 9",
    "AAMMAB 6 3 2 1 4 4 3 -1 7 6 -3 5 4 -8",
    "AAMMAB 8 3 9 4 2 -5 8 1 4 7 5 -6",
    "AAMMABMA 5 0 13 7 6 -9 -10 -3 -4 7 1 -4 6 1 -4 -5 -7 10",
    "AAMMAMA 5 0 8 -4 7 -4 2 -5 -6 1 4 -4 7",
    "AAMMAMB 9 -3 3 8 4 7 -1 4 7 -1 4",
    "AAMMB 3 0 2 -4 1 -4 -1 6 -4",
    "AAMMB 6 0 1 4 -1 3 -1 6 4",
    "AAMMBA 5 3 1 -5 -4 -5 3 -1 8 -5 8 -5 3 2",
    "AAMMMA 3 3 3 1 -4 1 6 -3 6 -3",
    "AAMMMAA 5 0 2 2 -5 -4 -5 8 -5 3 2 8 -5",
    "AAMMMB 4 0 2 -5 2 -4 -5 7 -5 3 2",
    "AAMMMB 6 0 4 -3 6 5 4 -2 5 -2 1",
    "AAMMMMAA 6 0 6 8 7 -5 2 -5 -6 -4 -5 8 -5 3 2",
    "AAMMMMB 6 0 3 2 -5 -6 -3 -4 7 -4 2 -5 8",
    "AAMMMMMA 3 3 1 -3 8 -5 -2 8 -5 -2 1 -6",
    "AAMMMMMAA 3 0 3 -7 -4 1 10 -7 -4 -1 10 -7 -4",
    "AB 2 3 1 -2 2 2",
    "AB 3 3 3 1 -2 1",
    "ABA 3 0 3 1 -4 1 4",
    "ABA 4 0 0 -1 4 -1 4",
    "ABAACMM 6 -3 11 -5 -7 -10 -11 8 2 1 -4 -6 -7 5 8 7 -4 -5",
    "ABACAM 9 -3 7 10 5 -8 2 5 -8 -9 -2 5 4 -6",
    "ABACB 6 -6 6 -5 2 -8 -5 -9 -6 -5 8 -2 -5 -6 4",
    "ABACC 7 -6 4 5 2 -8 5 6 9 5 8 -2 5 4 -6",
    "ABB 2 3 3 -2 -3 1 5 -3",
    "ABB 6 3 4 -2 5 3 -4 2",
    "ABBA 6 0 4 -2 4 3 -6 -2 -4 6 -3",
    "ABBMA 6 0 7 4 -1 3 -6 -7 2 5 -3 -4 7",
    "ABBMA 8 0 4 -8 2 5 -8 3 2 6 -3",
    "ABBMAB 11 0 3 -8 10 9 3 -1 6 3 2 9 6 -3",
    "ABBMAC 5 0 7 -2 -8 -9 6 -3 -4 -5 9 8 7 -10 6 4 -2 -3",
    "ABBMB 6 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "ABBMC 9 3 10 -5 2 1 -4 7 6 -8 -9 5 8",
    "ABBMCA 8 0 4 -11 4 -7 -8 -4 -5 8 -6 3 -1 -6 3 2 -7 11 -8",
    "ABBMCC 6 -3 12 4 -7 -10 -12 4 -7 -9 1 4 -6 1 4 -7 -4 10 -7 -8",
    "ABBMMB 9 -3 7 -5 2 -5 -6 9 8 7 -2 5 4 8",
    "ABBMMMA 10 0 2 9 8 3 -1 6 3 2 9 6 -3",
    "ABC 3 3 4 -5 -2 4 -3 -3 2",
    "ABC 5 3 6 1 1 -4 -5 3 -5",
    "ABMA 3 0 3 1 -4 1 -4 -4",
    "ABMAAAAM 9 -3 10 8 1 -4 7 -10 -12 -5 7 6 -9 -4 -1 7 -4 -5 10 8",
    "ABMAAC 6 -3 4 1 -8 5 4 7 6 5 -8 -9 4 7 -1 4",
    "ABMAAC 7 -3 2 -8 5 6 9 5 8 4 7 -1 4 7 -1 4",
    "ABMAAM 5 3 2 4 3 -4 7 6 -3 6 4 2 1 -8",
    "ABMAAMA 9 0 8 9 8 -10 5 8 1 4 7 4 -1 7 4",
    "ABMAB 3 0 3 1 -4 1 7 6 -4 -5 -8",
    "ABMAB 8 0 4 -2 3 7 6 3 6 2 5",
    "ABMAC 3 0 3 -6 -2 -3 -6 -7 5 -2 -3",
    "ABMAC 8 0 6 1 8 5 4 -6 -7 -1 4",
    "ABMAMA 3 3 0 -6 8 -6 4 -2 -3 1 -7 -4",
    "ABMAMA 9 3 1 7 -1 3 -4 2 7 5",
    "ABMAMAMA 8 0 7 -11 1 -4 -5 8 7 6 -4 -1 7 -4 -5 -8 11 9 7",
    "ABMAMAMC 9 -3 8 -8 10 9 5 8 1 4 7 -4 -1 -5 -6 -7 4 -8 11 10",
    "ABMAMMA 6 -3 4 -8 5 1 4 -4 -1 -5 -6 -7 4 -8",
    "ABMB 6 -3 3 5 1 4 -1 4",
    "ABMC 3 -3 3 1 -4 1 -4 -5",
    "ABMC 6 3 5 1 4 -6 1 4 -3 4",
    "ABMCA 5 0 7 1 -4 1 -6 -3 -8 -5 -4 -5 8",
    "ABMMA 3 0 1 1 -4 -1 6 -4 -5",
    "ABMMA 6 0 6 5 1 4 -6 1 4",
    "ABMMAB 6 0 10 -4 -6 8 5 2 1 -4 -6 -7 5 -4 7",
    "ABMMB 6 3 1 -6 3 -1 6 4 -1 -5 4 3",
    "ABMMB 9 3 4 -2 3 6 -7",
    "ABMMMA 6 0 3 5 1 4 4 -1 4 7 6",
    "ABMMMA 7 0 1 5 -1 4 -1 4 7 6",
    "AMAAAAB 8 -3 7 2 -5 -7 -9 -10 8 6 6 9 -3 -4 7 -5 2 -5",
    "AMAAAAMA 6 0 6 7 -2 -3 6 5 4 7 -5 -2 10 8 7 -4 -9 7 -11",
    "AMAAAB 6 0 4 -7 -8 5 4 -5 -2 7 6 -3 1 6 -3",
    "AMAAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 6 -8 5 4 9 8 -5 -2 12",
    "AMAAAMM 5 0 2 2 -5 -4 -5 2 8 7 -5 2 -5",
    "AMAAB 4 3 1 2 -4 -5 2 7 6 -5 2 -5",
    "AMAAB 6 3 0 3 -1 6 4 -1 4 -5 3 -7",
    "AMAABMA 9 0 2 6 -9 -3 5 4 2 1 -6 9 8 5 4",
    "AMAABMM 9 3 1 7 3 -1 6 3 2 -4 9 7 -8",
    "AMAAMAAMAM 7 0 8 5 3 -8 -12 -9 6 2 5 9 8 -10 -5 13 -2 -6 -7 12 5 10 -7 -8",
    "AMAAMAAMB 6 -3 13 12 -8 -9 11 -5 -6 -9 -10 8 3 2 -5 -6 -8 -5 -2 11 -8 -5",
    "AMAAMAB 9 0 3 5 -8 -9 -2 5 -2 4 -7 4 1 -7 -8",
    "AMAAMAM 5 0 6 6 -4 -5 -8 2 -5 6 -3 -4 2",
    "AMAAMAMA 4 3 0 -7 -8 5 -3 10 -8 -9 6 -3 2 -4 1 -5",
    "AMAAMAMA 6 3 0 -5 -2 8 -5 -2 8 -9 7 -4 1 6 -4 -5 -10 -7",
    "AMAAMAMB 9 0 2 -10 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10",
    "AMAAMB 5 3 2 2 -5 -4 -5 2 7 6 -5 2 -5 -8",
    "AMAAMB 9 3 4 7 -8 4 7 -1 3 2",
    "AMAAMBAM 5 0 11 7 -10 4 7 -2 -3 6 5 1 4 3 -7 -8 11 10",
    "AMAAMBMA 9 0 1 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10 -11",
    "AMAAMMA 2 0 5 -7 4 -2 -3 1 -7",
    "AMAAMMA 5 0 8 7 -2 -3 6 5 1 4 3 -4 7",
    "AMAAMMMA 6 0 4 -8 5 1 4 -4 -1 7 6 -3 -8 6 5",
    "AMAB 2 0 4 4 -2 -3 1",
    "AMAB 6 0 1 4 -1 3 2",
    "AMABB 6 0 7 7 1 -4 6 5 1 4 -3 6 5",
    "AMABBM 9 0 7 8 4 7 2 5 -6 -9 3 2",
    "AMAMA 3 3 0 -3 5 -3 1 -4 1",
    "AMAMAAB 7 0 2 -8 5 -4 -1 -5 7 10 7 4 -1 -3 -5 -6 -8",
    "AMAMAB 9 3 6 4 2 -5 8 6 -7 2",
    "AMAMABMA 9 0 6 7 6 -9 -10 4 7 -3 -4 -1 -5 -6 3 2 -7 10",
    "AMAMAM 3 3 0 6 -3 5 -3 1 -4 1",
    "AMAMAMA 5 0 6 5 -2 5 -7 4 3 6 5 -2 -7",
    "AMAMAMAM 6 0 8 9 8 7 5 3 2 -4 -6 6 5 -2 5",
    "AMAMAMAMAMAM 9 0 15 -4 8 7 1 -4 -5 -10 -13 7 -10 -15 7 -12 6 -9 -7 10 -4 9 13 -1 12 -6 -3 9 8 -10",
    "AMAMAMB 6 3 1 4 -5 -2 6 9 6 -3 -4 1 7 -4 -6 -8",
    "AMAMBB 6 0 5 1 -7 -8 5 4 -4 7 6 -1 -3 6 5",
    "AMAMBB 9 0 6 -9 6 2 5 -8 -9 3 2 -4",
    "AMAMBM 4 0 5 -1 -2 -4 -5 3 -4 7 -4",
    "AMAMBM 6 0 6 7 5 3 2 -4 -6 -2 5",
    "AMAMBM 7 0 4 2 -5 -5 -7 3 2 -4",
    "AMAMM 3 0 4 -1 -3 -4 2",
    "AMAMMA 3 3 0 6 -3 6 -3 1 -4 1",
    "AMB 3 3 0 3 -1 3 2",
    "AMBAAAMB 12 0 12 2 -5 -6 -8 11 -13 -8 11 10 -13 7 10 -2 -3 6 5",
    "AMBAMB 6 0 3 2 -5 -6 5 4 -2 -3 -6 -7 -8 5 -9",
    "AMBAMB 9 0 3 8 4 7 -2 4 3 1 7 -4",
    "AMBAMC 6 0 5 -3 4 1 -7 4 6 5 4 -7 -8 -1 4",
    "AMBAMM 6 0 8 -1 -2 -4 7 -4 3 -5 -6",
    "AMBB 6 3 3 2 -3 -6 3 2 6 5",
    "AMBBAAM 8 -3 2 -9 6 -4 -1 -5 8 7 4 -1 -3 -5 -6 11 -8 -9",
    "AMBBAM 6 0 3 2 -5 -6 6 4 -2 -3 9 7 6 -8 5",
    "AMBBAMC 9 0 4 -9 -10 4 7 -4 -1 -5 8 7 4 -1 -3 -5 11 10 8 7 -4",
    "AMBBM 9 3 4 2 -3 -6 7",
    "AMBBMAB 9 0 7 11 10 9 5 8 4 7 -5 -2 7 6 -3 -4 1 10 9 7 -4",
    "AMBBMAC 9 0 8 -11 -12 9 2 -5 -5 8 7 6 4 -2 -3 -5 9 -6 12 9 8",
    "AMBBMAM 4 0 1 2 9 8 -5 -2 8 -10 7 6 -3 6 5",
    "AMBBMAM 7 0 2 2 5 -4 -5 -6 3 2 -8 10 7 -4 -6 -8 -9",
    "AMBBMB 9 -3 8 -6 3 2 -5 -6 9 8 7 -2 5 8",
    "AMBBMC 4 -3 6 -8 -1 -2 -4 -5 3 9 -6 -7 5 -8",
    "AMBC 3 3 1 1 -4 -1 5 -4 -6 3",
    "AMBMA 6 0 3 -6 3 -6 -1 4 -1",
    "AMBMAB 6 0 8 -9 6 -2 -3 6 -8 5 4 6 5 -2 9",
    "AMBMAC 6 0 5 -8 -9 2 -5 -6 6 4 -2 -3 -5 9 -6",
    "AMBMB 6 -3 5 6 -2 -2 5 4 -2 5",
    "AMBMB 7 3 1 5 3 -1 6 3 2 -4 7",
    "AMBMB 9 3 4 2 -3 6 -7",
    "AMBMBMA 7 -6 6 6 -9 3 6 2 5 6 5 -2 9 8 5",
    "AMBMC 4 -3 5 -1 -2 -4 -5 3 6 5",
    "AMBMMC 8 -3 1 6 -2 4 3 1 7 6",
    "AMBMMMA 6 0 1 -6 5 -2 5 -2 8 7 5 4 1",
    "AMMAAB 8 -3 4 2 -5 7 6 3 2 6",
    "AMMAAMAB 9 0 5 6 2 5 -8 -9 -3 -4 -5 2 -6 8 -7 11 9 8",
    "AMMAAMB 6 3 1 4 -4 -5 -2 -6 -8 9 7 4 3 1 -6 -8",
    "AMMAB 3 0 5 -1 5 -3 -4 2 -4",
    "AMMAB 6 0 3 5 1 4 -1 4 3",
    "AMMAMB 6 0 7 6 -7 -2 -3 6 5 4 -2",
    "AMMAMMAM 5 3 1 3 -4 -1 7 -4 -1 6 -4 -5 -8 -5",
    "AMMB 3 -3 2 -2 -3 -2",
    "AMMBB 7 3 1 5 3 6 -1 3 2 -5 7",
    "AMMBM 6 3 5 1 -4 5 1 4",
    "AMMMAB 4 0 2 -5 2 -4 -5 3 7 -5 2",
    "AMMMAB 6 0 2 -5 -6 -2 5 4 -1 4 2",
    "AMMMABB 7 0 3 6 2 5 -4 -5 -6 3 2 8 7 -5 -6 -9 -10",
    "AMMMAMB 5 0 3 -7 4 3 -4 -1 6 -4 -1 -5 -7",
    "AMMMB 2 3 2 -5 -2 5 5 -2",
    "AMMMB 6 3 4 -5 2 -5 -5 2",
    "AMMMMA 3 0 2 -2 -3 5 -2 5",
    "AMMMMB 3 3 0 -5 -2 6 5 -3 -4 1",
    "AMMMMB 6 3 0 -1 4 -1 4 3 -5 -6",
    "AMMMMMB 6 -3 3 2 -5 -6 -2 -3 -4 -5",
    "AMMMMMMA 3 0 2 -2 -3 -5 -2 7 -5 -6",
    "BAAAAM 6 0 2 3 -6 -4 -5 -7 9 6 3 2 -5 -7 -8",
    "BAAAAM 9 6 0 -1 4 3 -1 -5 3 8 -6 7 -9 7",
    "BAAAM 4 3 0 6 5 -2 5 -7 4 -2 4 1",
    "BAAAM 6 3 0 -2 5 3 -6 3 -1 2 -5 -7",
    "BAAAMB 6 -3 9 -5 2 9 8 -5 2 8 -5 -6 -5 8 -2 -5",
    "BAAAMC 7 -3 8 9 7 -3 -4 6 -8 6 5 6 5 -2 -3 9",
    "BAAAMM 6 -3 6 -3 -5 -7 -8 6 4 5 -2 -3",
    "BAAB 7 0 2 6 5 -1 -2 5 4 -1",
    "BAAC 4 0 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAMABM 9 -3 10 -3 -5 -6 9 -6 8 -11 8 4 7 5 -2 -3 8",
    "BAAMAC 6 -3 6 8 -5 7 -5 3 -6 -5 -2 -6 -3 9 8 -5",
    "BAAMAC 7 -3 6 -3 6 -3 6 -8 5 6 5 -2 -3 9 8 6",
    "BAAMAMB 9 -3 7 10 4 3 -6 9 8 7 -3 -4 -5 2 -6 9 -6",
    "BAAMB 8 0 6 7 -8 4 7 3 6 3 2",
    "BAAMCC 5 0 6 -8 -9 6 5 4 3 -7 -8 6 -3 -4 2 -9 -6 -10",
    "BAB 5 -3 2 4 3 3 2",
    "BAC 3 -3 1 -3 -3 -4 2",
    "BAMAAAM 7 0 4 4 3 -6 -7 -4 -5 -6 3 2 9 -6 8 -10 8",
    "BAMAABB 9 -3 6 -8 -9 -12 3 6 -9 -5 -2 -6 -3 -7 -8 -5 -9 6 12 -9 6 4 12",
    "BAMAAMB 8 -3 7 10 -6 9 8 7 3 6 6 5 -2 4 9 -6 4 3",
    "BAMAAMC 5 -3 4 -9 -5 -6 3 9 -6 -7 5 -2 -3 -8 -5 -10 -7",
    "BAMAAMC 9 -3 3 3 6 -9 -3 -4 -5 2 8 7 -4 -9 7 6 -10",
    "BAMAC 5 0 2 4 3 4 -3 -5 -6 -7 4 2 -8",
    "BAMAMAC 5 -3 5 -8 -9 -5 -6 3 -7 -8 -9 6 4 -2 -3 -5 -10",
    "BAMAMB 6 0 3 4 3 -6 -4 -5 -6 3 2 9 -6 9 8",
    "BAMAMC 6 0 3 4 3 -6 4 -3 -5 -6 -7 4 2 -8 -9",
    "BAMB 3 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 3 6 6 1 -2 5 3 -4 3",
    "BAMBMB 10 -3 3 9 5 8 -1 -2 5 4 -1 8",
    "BAMC 3 3 6 -2 -4 -6 3 1 -2 -4",
    "BAMC 6 3 2 -5 -6 3 -2 6 3 1",
    "BAMMMC 8 -3 2 3 6 3 2 -4 7 6",
    "BB 3 0 1 -3 3 2",
    "BBAAAM 9 -3 7 10 7 6 -8 3 6 -9 -2 -3 6 5",
    "BBAMB 9 3 2 8 7 -1 4 2 -1 7 5 3 -4",
    "BBC 3 0 4 2 1 -4 1 -5 -5",
    "BBM 6 0 2 -3 4",
    "BBMAMB 6 -3 8 9 -6 3 2 9 -6 -7 5 -5 8 -2 -5 -6",
    "BBMB 7 0 2 6 5 -1 -2 5 3 -1",
    "BBMC 3 0 3 -5 2 1 -5 -6 3 -1",
    "BBMC 6 0 4 -7 4 3 -6 4 3 -5 2",
    "BBMCCAM 6 -3 11 2 -8 -5 2 -11 -8 -5 -13 10 -9 -6 -8 11 -5 -8 -9 -2 -5 -6",
    "BBMCCAM 10 -3 14 -9 6 3 1 -9 6 4 -12 -9 7 -12 -9 -13 -10 6 9 -3 6 5",
    "BBMCMBM 9 0 11 7 -10 -10 -12 -5 -6 3 -6 9 8 7 6 -3 -4 2 -5 9 8",
    "BBMM 2 0 0 -4 -5 3 2",
    "BCB 6 0 4 6 5 3 -4 2 2",
    "BMAAAM 5 -3 2 -6 3 -4 -5 3 8 -5 2 -6",
    "BMAACAM 9 -3 8 11 10 7 6 3 -8 6 -9 5 4 3 -6 -7 2",
    "BMAAM 3 0 1 -3 6 4 -2 -3 -5",
    "BMAAMC 6 0 7 -9 6 -3 6 -8 5 4 6 5 -2 -3 -7",
    "BMAAMM 6 0 7 -2 -4 7 -4 3 -5 -6 -2",
    "BMACCMB 6 -3 11 -8 -11 -12 -2 -4 -5 -8 -9 3 -5 -6 -8 -5 -2 -9 -6 -10 -11 9",
    "BMAMAM 4 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "BMAMAM 6 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMB 4 3 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMC 4 -3 4 -2 -4 -5 3 6 5 -2",
    "BMAMM 6 3 2 5 4 -2 3 1",
    "BMB 3 0 1 -3 3 -2 -2",
    "BMB 6 0 2 3 -4",
    "BMBAM 6 -3 2 3 -6 4 7 3 6 2",
    "BMBMC 6 -6 2 3 -6 5 4 3 -6 -7 2",
    "BMCMB 5 -6 4 -6 -7 4 3 6 5 -2 -3",
    "BMM 2 0 0 -2 -2",
    "BMMB 2 0 0 5 4 -2 -3",
    "BMMB 6 0 2 3 -5 2 5",
    "BMMC 3 0 4 -3 1 -5 -2 -3",
    "BMMMB 6 0 4 6 5 3 -4 3 2",
    "BMMMC 3 0 4 2 1 -4 1 -4 -5",
    "M 0 0 0",
    "MAAABBM 9 -3 4 6 5 -8 -9 5 -2 8 5 -3 11 8 5 4 1",
    "MAAMBBM 9 0 10 9 5 8 3 6 -7 -10 2 5 8 4 -1",
    "MABMAM 6 0 6 -6 3 -6 -7 2 5 4 -1",
    "MAMAMAM 3 3 0 7 -4 6 -5 2 -5 2 1",
    "MAMBAMABM 7 -3 8 -7 -10 -11 9 4 3 -6 -7 -7 -4 -1 10 9 -6 -3 8 -6 -7 13 -10",
    "MBMAAMBM 8 0 10 -4 7 6 -9 -11 1 -4 6 5 -8 5 -3 -4 -6 9 8",
    "MBMAMBM 6 -3 8 7 -4 7 -9 6 5 1 4 6 -3 -4",
    "MM 0 0 0",
    "MMM 0 0 0"
};

const char* const NEUTRAL_LIFT_SEEDS[] = {
    "BC 3 0 1 -1 -2 -3",
    "BBB 6 0 3 -6 3 -6 -2 -2 5",
    "BBCC 6 0 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 0 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAABAC 9 0 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
};

struct TSpec { int de, price, wide; string w; int e; };
struct TNode { int nxt[4] = {-1, -1, -1, -1}; vector<TSpec> specs; };

struct VerifiedBank {
    map<pair<string, int>, FullChart> guarded;
    map<pair<string, int>, Chart191> unmarked_lift;
    vector<TNode> nodes{1};
    vector<uint8_t> has_out;
};

VerifiedBank build_verified_bank() {
    VerifiedBank vb;
    size_t seed_cnt = sizeof(AGY25_SEEDS_376) / sizeof(AGY25_SEEDS_376[0]);
    AGY25_REQUIRE(seed_cnt == 376);

    for (const char* raw : AGY25_SEEDS_376) {
        std::istringstream iss(raw);
        string w; int e, pr, fsz;
        iss >> w >> e >> pr >> fsz;
        vector<int> mvs; int m;
        while (iss >> m) mvs.push_back(m);
        AGY25_REQUIRE(0 <= fsz && fsz <= static_cast<int>(mvs.size()));
        int n = word_w(w), qw = word_q(w);
        AGY25_REQUIRE(e % 3 == 0 || (n - e) % 3 == 0);
        FullChart base{w, n, qw, e, e - qw, pr,
                       {perm_word(w), e,
                        vector<int>(mvs.begin(), mvs.begin() + fsz),
                        vector<int>(mvs.begin() + fsz, mvs.end())}};
        for (const auto& fc : dihedral_4_charts(base)) {
            int vpr = verify_chart_191(fc.ch, boundaries(fc.w));
            AGY25_REQUIRE(vpr == fc.price);
            auto k = std::make_pair(fc.w, fc.e);
            if (!vb.guarded.count(k) || fc.price < vb.guarded[k].price) {
                vb.guarded[k] = fc;
            }
        }
    }

    for (const auto& kv : vb.guarded) {
        const FullChart& fc = kv.second;
        int u = 0;
        for (char c : fc.w) {
            int cid = ch_id(c);
            if (vb.nodes[u].nxt[cid] == -1) {
                int nid = static_cast<int>(vb.nodes.size());
                vb.nodes.emplace_back();
                vb.nodes[u].nxt[cid] = nid;
            }
            u = vb.nodes[u].nxt[cid];
        }
        if (fc.de >= -9 && fc.de <= 12 && fc.price <= 21) {
            vb.nodes[u].specs.push_back({fc.de, std::max(-15, fc.price), fc.e >= 3 ? 1 : 0, fc.w, fc.e});
        }
    }
    vb.has_out.assign(vb.nodes.size(), 0);
    for (size_t u = 0; u < vb.nodes.size(); ++u)
        for (int c = 0; c < 4; ++c)
            if (vb.nodes[u].nxt[c] != -1) vb.has_out[u] = 1;

    for (const char* raw : NEUTRAL_LIFT_SEEDS) {
        std::istringstream iss(raw);
        string w; int e, pr, fsz;
        iss >> w >> e >> pr >> fsz;
        vector<int> mvs; int m;
        while (iss >> m) mvs.push_back(m);
        int n = word_w(w), qw = word_q(w);
        FullChart base{w, n, qw, e, e - qw, pr,
                       {perm_word(w), e,
                        vector<int>(mvs.begin(), mvs.begin() + fsz),
                        vector<int>(mvs.begin() + fsz, mvs.end())}};
        for (const auto& fc : dihedral_4_charts(base)) {
            AGY25_REQUIRE(verify_chart_191(fc.ch) == fc.price);
            vb.unmarked_lift[{fc.w, fc.e}] = fc.ch;
        }
    }
    return vb;
}

using MenuRow = array<array<int8_t, 2>, MENU_ND>;

MenuRow empty_menu_row() {
    MenuRow r;
    for (auto& p : r) p = {INF, INF};
    return r;
}

MenuRow compute_menu(const VerifiedBank& vb, const string& s) {
    int n = static_cast<int>(s.size());
    vector<MenuRow> dp(n + 1, empty_menu_row());
    dp[0][-MENU_MIN_D][0] = 0;
    for (int i = 0; i < n; ++i) {
        int u = 0;
        for (int j = i; j < n; ++j) {
            u = vb.nodes[u].nxt[ch_id(s[j])];
            if (u == -1) break;
            for (const auto& sp : vb.nodes[u].specs)
                for (int k = std::max(0, -sp.de); k < std::min(MENU_ND, MENU_ND - sp.de); ++k)
                    for (int wf = 0; wf < 2; ++wf) {
                        int old = dp[i][k][wf];
                        if (old == INF) continue;
                        int nv = std::max(-15, old + sp.price);
                        if (nv <= 21 && nv < dp[j + 1][k + sp.de][wf | sp.wide])
                            dp[j + 1][k + sp.de][wf | sp.wide] = static_cast<int8_t>(nv);
                    }
        }
    }
    return dp[n];
}

bool solve_circle_bool(const VerifiedBank& vb, const string& s, int cap) {
    int L = static_cast<int>(s.size());
    for (int rot = 0; rot < L; ++rot) {
        MenuRow r = compute_menu(vb, s.substr(rot) + s.substr(0, rot));
        if (r[3 - MENU_MIN_D][1] <= cap) return true;
    }
    return false;
}

pair<int, vector<pair<string, FullChart>>> reconstruct_circle_partition(
    const VerifiedBank& vb, const string& s, int cap) {
    int L = static_cast<int>(s.size());
    int site_off = 0;
    for (int rot = 0; rot < L; ++rot) {
        string sr = s.substr(rot) + s.substr(0, rot);
        vector<MenuRow> dp(L + 1, empty_menu_row());
        struct Pred { int pi = -1, pk = 0, pw = 0; string tw; int te = 0; };
        vector<array<array<Pred, 2>, MENU_ND>> pred(L + 1);
        dp[0][-MENU_MIN_D][0] = 0;
        for (int i = 0; i < L; ++i) {
            int u = 0;
            for (int j = i; j < L; ++j) {
                u = vb.nodes[u].nxt[ch_id(sr[j])];
                if (u == -1) break;
                for (const auto& sp : vb.nodes[u].specs)
                    for (int k = std::max(0, -sp.de); k < std::min(MENU_ND, MENU_ND - sp.de); ++k)
                        for (int wf = 0; wf < 2; ++wf) {
                            int old = dp[i][k][wf];
                            if (old == INF) continue;
                            int nv = std::max(-15, old + sp.price);
                            int nk = k + sp.de, nwf = wf | sp.wide;
                            if (nv <= 21 && nv < dp[j + 1][nk][nwf]) {
                                dp[j + 1][nk][nwf] = static_cast<int8_t>(nv);
                                pred[j + 1][nk][nwf] = {i, k, wf, sp.w, sp.e};
                            }
                        }
            }
        }
        if (dp[L][3 - MENU_MIN_D][1] <= cap) {
            vector<pair<string, FullChart>> tiles;
            int ci = L, ck = 3 - MENU_MIN_D, cw = 1;
            while (ci > 0) {
                const auto& pr = pred[ci][ck][cw];
                AGY25_REQUIRE(pr.pi >= 0);
                tiles.push_back({pr.tw, vb.guarded.at({pr.tw, pr.te})});
                ci = pr.pi; ck = pr.pk; cw = pr.pw;
            }
            std::reverse(tiles.begin(), tiles.end());
            return {site_off, tiles};
        }
        site_off += letter_w(s[rot]);
    }
    AGY25_REQUIRE(false);
    return {0, {}};
}

// ============================================================================
// Suite 1: Unconditional Equation (1108) & Cut-Protection Positional Obstructions
// ============================================================================

int inv_count(const vector<int>& r) {
    int c = 0;
    for (size_t i = 0; i < r.size(); ++i)
        for (size_t j = i + 1; j < r.size(); ++j)
            if (r[i] > r[j]) ++c;
    return c;
}

int inv_dist(const vector<int>& cur, const vector<int>& inv_tgt) {
    int c = 0;
    for (size_t i = 0; i < cur.size(); ++i)
        for (size_t j = i + 1; j < cur.size(); ++j)
            if (inv_tgt[cur[i]] > inv_tgt[cur[j]]) ++c;
    return c;
}

bool sortable_1108(const vector<int>& row, int bud, map<pair<vector<int>, int>, bool>& memo) {
    bool sorted = true;
    for (size_t i = 1; i < row.size(); ++i)
        if (row[i - 1] > row[i]) { sorted = false; break; }
    if (sorted) return true;
    if (row.size() < 4) return false;
    auto key = std::make_pair(row, bud);
    auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    int n = static_cast<int>(row.size());
    for (int st = 0; st + 4 <= n; ++st) {
        int a = row[st], b = row[st + 1], c = row[st + 2], d = row[st + 3];
        int cp = 2 * ((b > a) + (c > a) + (d > a));
        if (cp <= bud) {
            vector<int> nr = row;
            nr[st] = b; nr[st + 1] = c; nr[st + 2] = d; nr[st + 3] = a;
            if (sortable_1108(nr, bud - cp, memo)) return memo[key] = true;
        }
        int cn = 2 * ((a < d) + (b < d) + (c < d));
        if (cn <= bud) {
            vector<int> nr = row;
            nr[st] = d; nr[st + 1] = a; nr[st + 2] = b; nr[st + 3] = c;
            if (sortable_1108(nr, bud - cn, memo)) return memo[key] = true;
        }
    }
    return memo[key] = false;
}

// Exact total-move-budget guarded check (`|U|+|V| <= (e(n-e)+max_pr)/3` is an exact finite ceiling!):
bool exact_guarded_single_tile_exists(const string& w, int e, int max_pr) {
    int n = word_w(w);
    if (e < 0 || e > n || (e % 3 != 0 && (n - e) % 3 != 0)) return false;
    if (e * (n - e) + max_pr < 0) return false;
    int max_mvs = (e * (n - e) + max_pr) / 3;
    auto sig = perm_word(w);
    vector<int> inv_sig(n);
    for (int i = 0; i < n; ++i) inv_sig[sig[i]] = i;
    auto cuts = boundaries(w);
    int slots = n - 3;
    if (slots <= 0) {
        for (int i = 0; i < n; ++i) if (sig[(i + e) % n] != i) return false;
        return -e * (n - e) <= max_pr;
    }
    vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    bool found = false;
    auto search_front_to_p = [&](const vector<int>& tgt_p, int max_rem,
                                 const vector<int>& lc, const vector<int>& rc) {
        vector<int> inv_p(n);
        for (int i = 0; i < n; ++i) inv_p[tgt_p[i]] = i;
        if (inv_dist(id, inv_p) > 3 * max_rem) return;
        auto dfs = [&](auto& self, int rem, vector<int>& cp, vector<int> la, vector<int> ra) -> void {
            if (found) return;
            if (cp == tgt_p) {
                bool ok = true;
                for (size_t k = 0; k < cuts.size(); ++k)
                    if (!(ra[k] <= e + lc[k] && la[k] >= e - n + rc[k])) { ok = false; break; }
                if (ok) found = true;
                if (found) return;
            }
            if (rem == 0) return;
            for (int s = 1; s <= slots; ++s)
                for (int sgn : {1, -1}) {
                    int mv = sgn * s;
                    vector<int> np = cp; rot_linear_inplace(np, mv);
                    if (inv_dist(np, inv_p) > 3 * (rem - 1)) continue;
                    vector<int> nla = la, nra = ra;
                    for (size_t k = 0; k < cuts.size(); ++k) {
                        nla[k] = step_cut(n, la[k], -1, mv);
                        nra[k] = step_cut(n, ra[k], 1, mv);
                    }
                    self(self, rem - 1, np, nla, nra);
                    if (found) return;
                }
        };
        vector<int> cp = id;
        dfs(dfs, max_rem, cp, cuts, cuts);
    };
    auto search_back_to_y = [&](const vector<int>& tgt_y, int max_rem,
                                const vector<int>& la, const vector<int>& ra) {
        vector<int> inv_y(n);
        for (int i = 0; i < n; ++i) inv_y[tgt_y[i]] = i;
        if (inv_dist(id, inv_y) > 3 * max_rem) return;
        auto dfs = [&](auto& self, int rem, vector<int>& cq, vector<int> lc, vector<int> rc) -> void {
            if (found) return;
            if (cq == tgt_y) {
                bool ok = true;
                for (size_t k = 0; k < cuts.size(); ++k)
                    if (!(ra[k] <= e + lc[k] && la[k] >= e - n + rc[k])) { ok = false; break; }
                if (ok) found = true;
                if (found) return;
            }
            if (rem == 0) return;
            for (int s = 1; s <= slots; ++s)
                for (int sgn : {1, -1}) {
                    int m_inv = -(sgn * s);
                    vector<int> nq = cq; rot_linear_inplace(nq, m_inv);
                    if (inv_dist(nq, inv_y) > 3 * (rem - 1)) continue;
                    vector<int> nlc = lc, nrc = rc;
                    for (size_t k = 0; k < cuts.size(); ++k) {
                        nlc[k] = step_cut(n, lc[k], -1, m_inv);
                        nrc[k] = step_cut(n, rc[k], 1, m_inv);
                    }
                    self(self, rem - 1, nq, nlc, nrc);
                    if (found) return;
                }
        };
        vector<int> cq = id;
        dfs(dfs, max_rem, cq, cuts, cuts);
    };
    int half = max_mvs / 2;
    auto enum_u = [&](auto& self, int used, vector<int>& cp, vector<int> la, vector<int> ra) -> void {
        if (found) return;
        vector<int> y(n);
        for (int i = 0; i < n; ++i) y[i] = sig[cp[(i + e) % n]];
        search_back_to_y(y, max_mvs - used, la, ra);
        if (found || used == half) return;
        for (int s = 1; s <= slots; ++s)
            for (int sgn : {1, -1}) {
                int mv = sgn * s;
                vector<int> np = cp; rot_linear_inplace(np, mv);
                vector<int> nla = la, nra = ra;
                for (size_t k = 0; k < cuts.size(); ++k) {
                    nla[k] = step_cut(n, la[k], -1, mv);
                    nra[k] = step_cut(n, ra[k], 1, mv);
                }
                self(self, used + 1, np, nla, nra);
                if (found) return;
            }
    };
    vector<int> cp0 = id;
    enum_u(enum_u, 0, cp0, cuts, cuts);
    if (!found && max_mvs - half - 1 >= 0) {
        int bmax = max_mvs - half - 1;
        auto enum_v = [&](auto& self, int used, vector<int>& cq, vector<int> lc, vector<int> rc) -> void {
            if (found) return;
            vector<int> tgt_p(n);
            for (int i = 0; i < n; ++i) tgt_p[(i + e) % n] = inv_sig[cq[i]];
            search_front_to_p(tgt_p, max_mvs - used, lc, rc);
            if (found || used == bmax) return;
            for (int s = 1; s <= slots; ++s)
                for (int sgn : {1, -1}) {
                    int m_inv = -(sgn * s);
                    vector<int> nq = cq; rot_linear_inplace(nq, m_inv);
                    vector<int> nlc = lc, nrc = rc;
                    for (size_t k = 0; k < cuts.size(); ++k) {
                        nlc[k] = step_cut(n, lc[k], -1, m_inv);
                        nrc[k] = step_cut(n, rc[k], 1, m_inv);
                    }
                    self(self, used + 1, nq, nlc, nrc);
                    if (found) return;
                }
        };
        vector<int> cq0 = id;
        enum_v(enum_v, 0, cq0, cuts, cuts);
    }
    return found;
}

struct LocalOrd { vector<int> s, t; int price; };

void verify_suite1_obstructions(const VerifiedBank& vb) {
    map<char, vector<LocalOrd>> loc;
    map<char, int> cinv;
    for (char ch : {'M', 'A', 'B', 'C'}) {
        auto sig = perm_word(string(1, ch));
        cinv[ch] = inv_count(sig);
        vector<int> ord(sig.size());
        std::iota(ord.begin(), ord.end(), 0);
        do {
            for (size_t e = 0; e <= ord.size(); ++e) {
                vector<int> s(ord.begin(), ord.begin() + e), t(ord.begin() + e, ord.end());
                vector<int> ts = t;
                ts.insert(ts.end(), s.begin(), s.end());
                vector<int> y(sig.size());
                for (size_t i = 0; i < sig.size(); ++i) y[i] = sig[ts[i]];
                int pr = inv_count(ord) + inv_count(y) - static_cast<int>(s.size() * t.size());
                loc[ch].push_back({s, t, pr});
            }
        } while (std::next_permutation(ord.begin(), ord.end()));
    }

    auto prove_tile_lb_gt = [&](const string& u, int req_e, int max_v) -> bool {
        map<pair<vector<int>, int>, bool> memo;
        auto sig = perm_word(u);
        int n = static_cast<int>(sig.size());
        auto sites = boundaries(u);
        vector<int> suf(u.size() + 1, 0);
        for (int k = static_cast<int>(u.size()) - 1; k >= 0; --k) suf[k] = suf[k + 1] + cinv[u[k]];
        vector<int> cs, ct;
        bool violated = false;
        auto dfs = [&](auto& self, int k, int bare) -> void {
            if (violated) return;
            if (static_cast<int>(cs.size()) > req_e || static_cast<int>(ct.size()) > n - req_e) return;
            if (bare - suf[k] > max_v) return;
            if (k == static_cast<int>(u.size())) {
                vector<int> p = cs; p.insert(p.end(), ct.begin(), ct.end());
                vector<int> ts = ct; ts.insert(ts.end(), cs.begin(), cs.end());
                vector<int> y(n);
                for (int i = 0; i < n; ++i) y[i] = sig[ts[i]];
                for (int bud = 0; bud <= max_v - bare; bud += 2)
                    for (int b1 = 0; b1 <= bud; b1 += 2)
                        if (sortable_1108(p, b1, memo) && sortable_1108(y, bud - b1, memo)) {
                            violated = true;
                            return;
                        }
                return;
            }
            int b = sites[k];
            for (const auto& lo : loc[u[k]]) {
                size_t os = cs.size(), ot = ct.size();
                for (int x : lo.s) cs.push_back(b + x);
                for (int x : lo.t) ct.push_back(b + x);
                self(self, k + 1, bare + lo.price);
                cs.resize(os); ct.resize(ot);
                if (violated) return;
            }
        };
        dfs(dfs, 0, 0);
        return !violated;
    };

    map<string, map<int, int>> sub_lb_cache;
    auto get_sub_lb = [&](const string& u) -> const map<int, int>& {
        auto it = sub_lb_cache.find(u);
        if (it != sub_lb_cache.end()) return it->second;
        map<int, int> res;
        int n = word_w(u);
        int na = static_cast<int>(std::count(u.begin(), u.end(), 'A'));
        if (n < 4) {
            auto sig = perm_word(u);
            for (int e = 0; e <= n; ++e) {
                if (e % 3 != 0 && (n - e) % 3 != 0) continue;
                bool ok = true;
                for (int i = 0; i < n; ++i) if (sig[(i + e) % n] != i) ok = false;
                if (ok) res[e] = -e * (n - e);
            }
            return sub_lb_cache[u] = res;
        }
        if (n == 4) {
            auto sig = perm_word(u);
            bool in_z4 = true;
            for (int i = 0; i < 4; ++i) if ((sig[i] - sig[0] + 4) % 4 != i) in_z4 = false;
            if (!in_z4) return sub_lb_cache[u] = res;
        }
        int par = 3 * (na % 2);
        vector<int> cands = (par == 0) ? vector<int>{-6, 0} : vector<int>{-9, -3, 3};
        for (int e = 0; e <= n; ++e) {
            if (e % 3 != 0 && (n - e) % 3 != 0) continue;
            int lb = par + 6;
            for (int cv : cands) {
                if (!prove_tile_lb_gt(u, e, cv)) { lb = cv; break; }
            }
            res[e] = lb;
        }
        string iu = u;
        for (char& c : iu) { if (c == 'B') c = 'C'; else if (c == 'C') c = 'B'; }
        string ru(u.rbegin(), u.rend()), riu(iu.rbegin(), iu.rend());
        map<int, int> inv_res;
        for (const auto& kv : res) inv_res[n - kv.first] = kv.second;
        sub_lb_cache[ru] = res;
        sub_lb_cache[iu] = inv_res;
        sub_lb_cache[riu] = inv_res;
        return sub_lb_cache[u] = res;
    };

    auto partition_lb_map = [&](const string& W, bool non_trivial_only = false) -> map<int, int> {
        int L = static_cast<int>(W.size()), Q = word_q(W);
        vector<map<int, int>> dp(L + 1);
        dp[0][0] = 0;
        for (int i = 0; i < L; ++i) {
            for (int j = i + 1; j <= L; ++j) {
                if (non_trivial_only && i == 0 && j == L) continue;
                const auto& m = get_sub_lb(W.substr(i, j - i));
                for (const auto& pe_pv : dp[i])
                    for (const auto& te_tv : m) {
                        int ne = pe_pv.first + te_tv.first;
                        int nv = pe_pv.second + te_tv.second;
                        if (!dp[j].count(ne) || nv < dp[j][ne]) dp[j][ne] = nv;
                    }
            }
        }
        map<int, int> by_d;
        for (const auto& ev : dp[L]) by_d[ev.first - Q] = ev.second;
        return by_d;
    };

    // 1A. Certify all 20 non-barrier single-interval gaps A^i X A^j across all endpoint lengths:
    //  - 8 phase-0 arithmetic obstructions at single-tile natural offset (3 \nmid q and 3 \nmid (n-q)):
    for (string w : {"B", "C", "BB", "CC", "AAAB", "BAAA", "AAAC", "CAAA"}) {
        int n = word_w(w), q = word_q(w);
        AGY25_REQUIRE(q % 3 != 0 && (n - q) % 3 != 0);
        int req_v = -3 * (static_cast<int>(std::count(w.begin(), w.end(), 'A')) % 2);
        auto split_m = partition_lb_map(w, true);
        AGY25_REQUIRE(!split_m.count(0) || split_m[0] > req_v);
    }
    //  - 4 all-length Equation (1108) price obstructions at natural offset (V_LB(d=0) = +3 > -3):
    for (string w : {"AB", "BA", "AC", "CA"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(m.at(0) == 3);
    }
    //  - 8 exact <=4-move guarded cut-protection obstructions (`unguarded V<=0 exists on AAB/BAA/AAC/CAA, 0 guarded exist`):
    for (string w : {"AAB", "BAA", "AAC", "CAA"}) {
        int q = word_q(w);
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(m.at(0) == 0); // unguarded 4-move chart exists!
        AGY25_REQUIRE(!exact_guarded_single_tile_exists(w, q, 0));
        auto split_m = partition_lb_map(w, true);
        AGY25_REQUIRE(!split_m.count(0) || split_m[0] >= 6);
    }
    for (string w : {"ABB", "BBA", "ACC", "CCA"}) {
        int q = word_q(w);
        AGY25_REQUIRE(!exact_guarded_single_tile_exists(w, q, -3));
        auto split_m = partition_lb_map(w, true);
        AGY25_REQUIRE(!split_m.count(0) || split_m[0] >= 3);
    }
    // Verify newly discovered 8-move guarded ABBA@6 = 0 and ACCA@4 = 0 in bank:
    AGY25_REQUIRE(vb.guarded.count({"ABBA", 6}) && vb.guarded.at({"ABBA", 6}).price == 0);
    AGY25_REQUIRE(vb.guarded.count({"ACCA", 4}) && vb.guarded.at({"ACCA", 4}).price == 0);

    // 1B. All-length Equation (1108) intra-gap & marked-seam ownership obstructions:
    //  - Unmarked phase-0 natural-offset impossibility on AAABB / BBAAA (d=0 absent across all splits!):
    for (string w : {"AAABB", "BBAAA"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(!m.count(0));
    }
    //  - Guarded left-mark ownership MAAABB (d=2: -3) vs all-length (1108) >= +3 on MAABBA, MABBAA, MBBAAA:
    AGY25_REQUIRE(compute_menu(vb, "MAAABB")[2 - MENU_MIN_D][1] == -3);
    for (string w : {"MAABBA", "MABBAA", "MBBAAA"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(m.at(2) >= 3);
    }
    //  - Guarded right-mark ownership BBAAAM (d=2: -3) vs all-length (1108) >= +3 on ABBAAM, AABBAM, AAABBM:
    AGY25_REQUIRE(compute_menu(vb, "BBAAAM")[2 - MENU_MIN_D][1] == -3);
    for (string w : {"ABBAAM", "AABBAM", "AAABBM"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(m.at(2) >= 3);
    }

    // 1C. All-length Equation (1108) obstructions on pure-swap two-sided mark clouds A^v M_k A^u:
    for (string w : {"MA", "AM"}) {
        AGY25_REQUIRE(partition_lb_map(w).empty());
    }
    for (string w : {"MAA", "AMA", "AAM"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(!m.empty());
        for (const auto& kv : m) AGY25_REQUIRE(kv.second >= 6);
    }
    for (string w : {"MAAAA", "AMAAA", "AAMAA", "AAAMA", "AAAAM"}) {
        auto m = partition_lb_map(w);
        AGY25_REQUIRE(!m.empty());
        for (const auto& kv : m) AGY25_REQUIRE(kv.second >= 6);
        if (w != "MAAAA" && w != "AAAAM") {
            AGY25_REQUIRE(!m.count(0) && !m.count(1));
        }
    }

    std::cout << "[Suite 1 PASS] Unconditional Equation (1108) & cut-protection positional obstructions verified:\n"
              << "  - 20/144 non-barrier single-interval gaps obstructed (8 phase-0, 4 price, 8 <=4-move cut-protection)\n"
              << "  - Mark-seam ownership obstructed across all endpoint lengths (MAAABB=-3 vs MAABBA/MABBAA/MBBAAA>=+3; BBAAAM=-3 vs ABBAAM/AABBAM/AAABBM>=+3)\n"
              << "  - Pure-swap two-sided mark clouds obstructed at v+u=1 (+INF) and v+u in {2,4} (V >= +6 for all d)\n";
}

// ============================================================================
// Suite 2: Guarded Within-Gap Transport Algebra & Opposite-Edge Verification
// ============================================================================

struct GapSets {
    vector<string> p150;
    vector<string> c26;
    vector<string> c38;
};

GapSets verify_suite2_within_gap_transport(const VerifiedBank& vb) {
    GapSets gs;
    auto gen_g = [&](auto& self, const string& s, int a, int d, unsigned seen) -> void {
        if (count_bc_runs(s) <= 1) gs.p150.push_back(s);
        for (char ch : {'A', 'B', 'C'}) {
            int na = (a + (ch == 'A')) % 6;
            int nd = (d + (ch == 'B') + 2 * (ch == 'C')) % 3;
            unsigned bit = 1U << (3 * na + nd);
            if (!(seen & bit)) self(self, s + ch, na, nd, seen | bit);
        }
    };
    gen_g(gen_g, "", 0, 0, 1U);
    std::sort(gs.p150.begin(), gs.p150.end());
    AGY25_REQUIRE(gs.p150.size() == 150);

    // Collect all unmarked natural-offset guarded absorption tiles U = A^a X A^b (a+b >= 1, V <= 0):
    vector<string> unm_tiles;
    for (string x : {"B", "BB", "C", "CC"}) {
        for (int a = 0; a <= 5; ++a) {
            for (int b = 0; b <= 5; ++b) {
                if (a + b == 0) continue;
                string w = string(a, 'A') + x + string(b, 'A');
                int q = word_q(w);
                if (vb.guarded.count({w, q}) && vb.guarded.at({w, q}).price <= 0) {
                    AGY25_REQUIRE(q >= 3); // wide = 1 guaranteed!
                    int exp_v = -3 * ((a + b) % 2);
                    AGY25_REQUIRE(vb.guarded.at({w, q}).price == exp_v);
                    unm_tiles.push_back(w);
                }
            }
        }
    }
    AGY25_REQUIRE(unm_tiles.size() == 36); // 11 dihedral_4 orbits -> 36 charts!

    int absorb_144 = 0, two_sided_tot = 0, two_sided_abs = 0, split6_tot = 0, split6_abs = 0;
    for (const string& g : gs.p150) {
        size_t fbc = g.find_first_of("BC"), lbc = g.find_last_of("BC");
        bool is_pure_a = (fbc == string::npos);
        bool is_two_sided = (!is_pure_a && fbc > 0 && lbc + 1 < g.size());
        int na = static_cast<int>(std::count(g.begin(), g.end(), 'A'));
        if (is_two_sided) ++two_sided_tot;
        if (!is_pure_a && na >= 6) ++split6_tot;

        bool has_bounded_barrier = false;
        for (const string& ut : unm_tiles) {
            auto pos = g.find(ut);
            if (pos == string::npos) continue;
            bool ok = true;
            for (size_t i = 0; i < pos; ++i) if (g[i] != 'A') ok = false;
            for (size_t i = pos + ut.size(); i < g.size(); ++i) if (g[i] != 'A') ok = false;
            int u_left = static_cast<int>(pos);
            int v_right = static_cast<int>(g.size() - (pos + ut.size()));
            if (ok && u_left <= 3 && v_right <= 3) has_bounded_barrier = true;
        }
        if (has_bounded_barrier) {
            ++absorb_144;
            if (is_two_sided) ++two_sided_abs;
            if (!is_pure_a && na >= 6) ++split6_abs;
        } else {
            gs.c26.push_back(g);
        }
    }
    AGY25_REQUIRE(absorb_144 == 124 && gs.c26.size() == 26);
    AGY25_REQUIRE(two_sided_tot == 100 && two_sided_abs == 100);
    AGY25_REQUIRE(split6_tot == 60 && split6_abs == 60);

    set<string> r8{"BA", "BAA", "BAAA", "BBA", "CA", "CAA", "CAAA", "CCA"};
    for (const string& g : gs.p150) {
        size_t fbc = g.find_first_of("BC"), lbc = g.find_last_of("BC");
        if (fbc == string::npos || lbc + 1 == g.size() || r8.count(g)) gs.c38.push_back(g);
    }
    AGY25_REQUIRE(gs.c38.size() == 38);
    // Verify C_26 is a strict subset of C_38:
    for (const string& g : gs.c26) {
        AGY25_REQUIRE(std::binary_search(gs.c38.begin(), gs.c38.end(), g));
    }

    // 2B. Verify dihedral_4 seam-ownership reflection M*(A^j X) == (X A^j)*M across all 24 non-pure-A gaps in G_30:
    for (string x : {"B", "BB", "C", "CC"}) {
        for (int j = 0; j <= 5; ++j) {
            string gl = string(j, 'A') + x;
            string gr = x + string(j, 'A');
            AGY25_REQUIRE(compute_menu(vb, "M" + gl) == compute_menu(vb, gr + "M"));
        }
    }

    // Verify all 28 pure-swap two-sided mark clouds A^v M_k A^u (0 <= v + u <= 6):
    int cloud_checked = 0;
    for (int s = 0; s <= 6; ++s) {
        for (int v = 0; v <= s; ++v) {
            int u = s - v;
            string w = string(v, 'A') + "M" + string(u, 'A');
            MenuRow mr = compute_menu(vb, w);
            ++cloud_checked;
            if (s == 0) {
                AGY25_REQUIRE(mr[0 - MENU_MIN_D][0] == 0 && mr[1 - MENU_MIN_D][0] == 0);
            } else if (s == 3 || s == 5 || s == 6) {
                int cap = 3 * (s % 2);
                AGY25_REQUIRE(mr[0 - MENU_MIN_D][1] <= cap && mr[1 - MENU_MIN_D][1] <= cap);
            }
        }
    }
    AGY25_REQUIRE(cloud_checked == 28);

    // Verify 58/60 split-six-swap direct single-mark dominance on M*G or G*M:
    int s6_dom = 0;
    for (const string& g : gs.p150) {
        if (std::count(g.begin(), g.end(), 'A') < 6) continue;
        MenuRow rL = compute_menu(vb, "M" + g), rR = compute_menu(vb, g + "M");
        bool ok = false;
        for (const string& g0 : gs.p150) {
            if (fiber_f(g0) != fiber_f(g) || std::count(g0.begin(), g0.end(), 'A') >= 6) continue;
            MenuRow cL = compute_menu(vb, "M" + g0), cR = compute_menu(vb, g0 + "M");
            bool domL = true, domR = true;
            for (int d = -2; d <= 4; ++d) {
                if (rL[d - MENU_MIN_D][1] > cL[d - MENU_MIN_D][1]) domL = false;
                if (rR[d - MENU_MIN_D][1] > cR[d - MENU_MIN_D][1]) domR = false;
            }
            if (domL || domR) { ok = true; break; }
        }
        if (ok) ++s6_dom;
        else AGY25_REQUIRE(g == "AAAABAAAA" || g == "AAAACAAAA");
    }
    AGY25_REQUIRE(s6_dom == 58);

    // 2C. Complete opposite-edge verification on C_38^6:
    int NG = 38;
    vector<int> cf9(NG), cap_p(NG);
    for (int i = 0; i < NG; ++i) {
        cf9[i] = f9_id(gs.c38[i]);
        cap_p[i] = static_cast<int>(std::count(gs.c38[i].begin(), gs.c38[i].end(), 'A')) % 2;
    }
    vector<vector<MenuRow>> pair_m(NG, vector<MenuRow>(NG));
    vector<vector<uint8_t>> in_E38(NG, vector<uint8_t>(NG, 0));
    vector<pair<int, int>> e38, e38_ge6;
    for (int i = 0; i < NG; ++i) {
        for (int j = 0; j < NG; ++j) {
            pair_m[i][j] = compute_menu(vb, "M" + gs.c38[i] + "M" + gs.c38[j]);
            if (pair_m[i][j][1 - MENU_MIN_D][1] > 0) {
                in_E38[i][j] = 1;
                e38.push_back({i, j});
                int cap = 3 * ((cap_p[i] + cap_p[j]) % 2);
                int v1_any = std::min(pair_m[i][j][1 - MENU_MIN_D][0], pair_m[i][j][1 - MENU_MIN_D][1]);
                if (v1_any > cap) e38_ge6.push_back({i, j});
            }
        }
    }

    auto chk3 = [](const MenuRow& rA, const MenuRow& rB, const MenuRow& rC, int cap) {
        for (int dA = -3; dA <= 5; ++dA)
            for (int dB = -3; dB <= 5; ++dB) {
                int dC = 3 - dA - dB;
                if (dC < MENU_MIN_D || dC > MENU_MAX_D) continue;
                for (int wA = 0; wA < 2; ++wA)
                    for (int wB = 0; wB < 2; ++wB)
                        for (int wC = 0; wC < 2; ++wC) {
                            if ((wA | wB | wC) == 0) continue;
                            int cA = rA[dA - MENU_MIN_D][wA];
                            int cB = rB[dB - MENU_MIN_D][wB];
                            int cC = rC[dC - MENU_MIN_D][wC];
                            if (cA < INF && cB < INF && cC < INF && cA + cB + cC <= cap) return true;
                        }
            }
        return false;
    };

    long long opp_tot = 0, opp_closed = 0, opp_open = 0;
    for (const auto& e01 : e38_ge6) {
        int y0 = e01.first, y1 = e01.second;
        for (const auto& e34 : e38_ge6) {
            int y3 = e34.first, y4 = e34.second;
            vector<int> vy2, vy5;
            for (int y2 = 0; y2 < NG; ++y2) if (!in_E38[y1][y2] && !in_E38[y2][y3]) vy2.push_back(y2);
            for (int y5 = 0; y5 < NG; ++y5) if (!in_E38[y4][y5] && !in_E38[y5][y0]) vy5.push_back(y5);
            for (int y2 : vy2) {
                for (int y5 : vy5) {
                    int fa = (cf9[y0]/3 + cf9[y1]/3 + cf9[y2]/3 + cf9[y3]/3 + cf9[y4]/3 + cf9[y5]/3) % 3;
                    int fd = (cf9[y0]%3 + cf9[y1]%3 + cf9[y2]%3 + cf9[y3]%3 + cf9[y4]%3 + cf9[y5]%3) % 3;
                    if (fa != 0 || fd != 0) continue;
                    ++opp_tot;
                    int cap = 3 * ((cap_p[y0] + cap_p[y1] + cap_p[y2] + cap_p[y3] + cap_p[y4] + cap_p[y5]) % 2);
                    if (chk3(pair_m[y0][y1], pair_m[y2][y3], pair_m[y4][y5], cap) ||
                        chk3(pair_m[y1][y2], pair_m[y3][y4], pair_m[y5][y0], cap)) {
                        ++opp_closed;
                    } else {
                        string c = "M" + gs.c38[y0] + "M" + gs.c38[y1] + "M" + gs.c38[y2] +
                                   "M" + gs.c38[y3] + "M" + gs.c38[y4] + "M" + gs.c38[y5];
                        AGY25_REQUIRE(solve_circle_bool(vb, c, cap));
                        ++opp_open;
                    }
                }
            }
        }
    }

    std::cout << "[Suite 2 PASS] Guarded within-gap transport algebra & C_38^6 opposite-edge theorem verified:\n"
              << "  - 11 unmarked natural-offset orbits (36 charts) reduce 124/144 gaps (100/100 two-sided, 60/60 split-6) with u,v <= 3\n"
              << "  - Dihedral reflection on 24 G_30 gaps, 28 pure-swap mark clouds (0<=v+u<=6), and 58/60 split-6 dominance verified\n"
              << "  - C_38 opposite edges: |E_38|=" << e38.size() << " -> |E_{38,>=6}|=" << e38_ge6.size()
              << " | " << opp_tot << " cores certified (" << opp_closed << " closed + " << opp_open << " open)\n";
    return gs;
}

// ============================================================================
// Suite 3: 334,770,724-Core Arbitrary Left/Right Seam-Choice Theorem (C_38^6)
// ============================================================================

void verify_suite3_c38_six_mark(const VerifiedBank& vb, const GapSets& gs) {
    const vector<string>& c38 = gs.c38;
    const int NG = 38;
    const int NH = NG * NG * NG; // 54,872

    struct LState { int u, de, wf, pr; };
    auto step_str = [&](const vector<LState>& st, const string& pc) {
        vector<LState> cur = st;
        for (char ch : pc) {
            int cid = ch_id(ch);
            vector<LState> nd;
            nd.reserve(cur.size() * 2 + 8);
            for (const auto& e : cur) {
                int v = vb.nodes[e.u].nxt[cid];
                if (v == -1) continue;
                for (const auto& sp : vb.nodes[v].specs) {
                    int nde = e.de + sp.de;
                    if (nde >= -9 && nde <= 12) {
                        int npr = std::max(-15, e.pr + sp.price);
                        if (npr <= 18) nd.push_back({0, nde, e.wf | sp.wide, npr});
                    }
                }
                if (vb.has_out[v]) nd.push_back({v, e.de, e.wf, e.pr});
            }
            std::sort(nd.begin(), nd.end(), [](const LState& a, const LState& b) {
                return std::make_tuple(a.u, a.de, a.wf, a.pr) < std::make_tuple(b.u, b.de, b.wf, b.pr);
            });
            cur.clear();
            for (const auto& x : nd)
                if (cur.empty() || cur.back().u != x.u || cur.back().de != x.de || cur.back().wf != x.wf)
                    cur.push_back(x);
            if (cur.empty()) break;
        }
        return cur;
    };

    vector<int> af9(NG), aap(NG);
    vector<uint8_t> in_c26(NG, 0), in_g30(NG, 0);
    for (int i = 0; i < NG; ++i) {
        af9[i] = f9_id(c38[i]);
        aap[i] = static_cast<int>(std::count(c38[i].begin(), c38[i].end(), 'A')) % 2;
        if (std::binary_search(gs.c26.begin(), gs.c26.end(), c38[i])) in_c26[i] = 1;
        size_t fbc = c38[i].find_first_of("BC"), lbc = c38[i].find_last_of("BC");
        if (fbc == string::npos || lbc + 1 == c38[i].size()) in_g30[i] = 1;
    }

    vector<string> half_s(NH);
    vector<vector<LState>> left_st(NH);
    vector<uint8_t> half_c26(NH, 0), half_g30(NH, 0);
    vector<int> grp_ids[18], pos_in_grp(NH);
    set<int> act_u;
    for (int i = 0; i < NG; ++i) {
        auto s1 = step_str({{0, 0, 0, 0}}, "M" + c38[i]);
        for (int j = 0; j < NG; ++j) {
            auto s2 = step_str(s1, "M" + c38[j]);
            for (int k = 0; k < NG; ++k) {
                int id = (i * NG + j) * NG + k;
                half_s[id] = "M" + c38[i] + "M" + c38[j] + "M" + c38[k];
                left_st[id] = step_str(s2, "M" + c38[k]);
                half_c26[id] = in_c26[i] & in_c26[j] & in_c26[k];
                half_g30[id] = in_g30[i] & in_g30[j] & in_g30[k];
                for (const auto& st : left_st[id]) act_u.insert(st.u);
                int f = 3 * ((af9[i]/3 + af9[j]/3 + af9[k]/3) % 3) + ((af9[i]%3 + af9[j]%3 + af9[k]%3) % 3);
                int ap = (aap[i] + aap[j] + aap[k]) % 2;
                int grp = 2 * f + ap;
                pos_in_grp[id] = static_cast<int>(grp_ids[grp].size());
                grp_ids[grp].push_back(id);
            }
        }
    }

    int max_r = 0;
    for (int g = 0; g < 18; ++g) max_r = std::max(max_r, static_cast<int>(grp_ids[g].size()));
    int nw = (max_r + 63) / 64;

    vector<int> u_list(act_u.begin(), act_u.end()), u_dense(vb.nodes.size(), -1);
    for (size_t i = 0; i < u_list.size(); ++i) u_dense[u_list[i]] = static_cast<int>(i);
    int NU = static_cast<int>(u_list.size());

    struct RemSpec { int uid, de, pr, wide; };
    unordered_map<string, vector<RemSpec>> rem_specs;
    int max_rem_len = 0;
    for (int uid = 0; uid < NU; ++uid) {
        int u0 = u_list[uid];
        if (u0 == 0) continue;
        auto dfs_rem = [&](auto& self, int u, const string& s) -> void {
            const char chs[4] = {'A', 'B', 'C', 'M'};
            for (int c = 0; c < 4; ++c) {
                int v = vb.nodes[u].nxt[c];
                if (v == -1) continue;
                string ns = s + chs[c];
                if (!vb.nodes[v].specs.empty()) {
                    max_rem_len = std::max(max_rem_len, static_cast<int>(ns.size()));
                    for (const auto& sp : vb.nodes[v].specs)
                        rem_specs[ns].push_back({uid, sp.de, sp.price, sp.wide});
                }
                self(self, v, ns);
            }
        };
        dfs_rem(dfs_rem, u0, "");
    }

    // Precompute suffix-shared right-to-left tail DP: tail1[g5] and tail2[g4][g5]!
    struct Tail { int d, f, v; };
    auto extend_tail = [&](const string& pref, const string& suf_str,
                           const vector<Tail>& suf_tail_0, const vector<vector<Tail>>& suf_tails) {
        int P = static_cast<int>(pref.size());
        string full = pref + suf_str;
        int R = static_cast<int>(full.size());
        vector<vector<Tail>> res(P + 1);
        res[P] = suf_tail_0;
        auto get_t = [&](int pos) -> const vector<Tail>& {
            return (pos <= P) ? res[pos] : suf_tails[pos - P];
        };
        for (int p = P - 1; p >= 0; --p) {
            int best_p[24][2];
            for (int d = 0; d < 24; ++d) best_p[d][0] = best_p[d][1] = INF;
            int u = 0;
            for (int q = p; q < R; ++q) {
                u = vb.nodes[u].nxt[ch_id(full[q])];
                if (u == -1) break;
                const auto& tl_vec = get_t(q + 1);
                if (vb.nodes[u].specs.empty() || tl_vec.empty()) continue;
                for (const auto& sp : vb.nodes[u].specs)
                    for (const auto& tl : tl_vec) {
                        int nd = tl.d + sp.de;
                        if (nd >= -10 && nd <= 13) {
                            int nv = std::max(-15, sp.price + tl.v);
                            if (nv <= 18 && nv < best_p[nd + 10][tl.f | sp.wide])
                                best_p[nd + 10][tl.f | sp.wide] = nv;
                        }
                    }
            }
            for (int d = 0; d < 24; ++d)
                for (int f = 0; f < 2; ++f)
                    if (best_p[d][f] < INF) res[p].push_back({d - 10, f, best_p[d][f]});
        }
        return res;
    };

    vector<string> mg_str(NG);
    for (int i = 0; i < NG; ++i) mg_str[i] = "M" + c38[i];
    vector<vector<Tail>> empty_tails(1, {{0, 0, 0}});
    vector<vector<vector<Tail>>> tail1(NG);
    for (int g5 = 0; g5 < NG; ++g5) {
        tail1[g5] = extend_tail(mg_str[g5], "", empty_tails[0], empty_tails);
    }
    vector<vector<vector<vector<Tail>>>> tail2(NG, vector<vector<vector<Tail>>>(NG));
    for (int g4 = 0; g4 < NG; ++g4) {
        for (int g5 = 0; g5 < NG; ++g5) {
            auto t45 = extend_tail(mg_str[g4], mg_str[g5], tail1[g5][0], tail1[g5]);
            // Flatten full tail vector on mg_str[g4] + mg_str[g5]:
            t45.pop_back();
            for (const auto& v : tail1[g5]) t45.push_back(v);
            tail2[g4][g5] = std::move(t45);
        }
    }

    int NST = NU * 22 * 2 * 12;
    auto st_idx = [](int uid, int de, int wf, int pidx) {
        return ((uid * 22 + (de + 9)) * 2 + wf) * 12 + pidx;
    };
    vector<vector<uint64_t>> left_win(static_cast<size_t>(NH) * 2, vector<uint64_t>(nw, 0ULL));
    long long pass_s0 = 0, c26_tot = 0, g30_tot = 0;
    vector<pair<int, int>> miss_s0;

    // Process one rgrp at a time for minimal cache footprint!
    for (int rgrp = 0; rgrp < 18; ++rgrp) {
        int apR = rgrp % 2, fR = rgrp / 2;
        int fL = 3 * ((3 - fR / 3) % 3) + ((3 - fR % 3) % 3);
        const auto& rids = grp_ids[rgrp];
        int NR = static_cast<int>(rids.size());
        vector<uint64_t> wm0(static_cast<size_t>(NST) * nw, 0ULL);
        vector<uint64_t> wm1(static_cast<size_t>(NST) * nw, 0ULL);

        for (size_t ri = 0; ri < rids.size(); ++ri) {
            int rid = rids[ri];
            int g3 = rid / (NG * NG), g4 = (rid / NG) % NG, g5 = rid % NG;
            const string& rs = half_s[rid];
            int R = static_cast<int>(rs.size());
            string s45 = mg_str[g4] + mg_str[g5];
            const auto& t45 = tail2[g4][g5];
            auto t3 = extend_tail(mg_str[g3], s45, t45[0], t45);
            int P3 = static_cast<int>(mg_str[g3].size());
            auto get_tail = [&](int pos) -> const vector<Tail>& {
                return (pos < P3) ? t3[pos] : t45[pos - P3];
            };

            size_t w_i = ri >> 6;
            uint64_t bit = 1ULL << (ri & 63);
            auto rec = [&](int uid, int r_de, int r_f, int r_pr) {
                int de_l = 3 - r_de;
                if (de_l < -9 || de_l > 12) return;
                for (int apL = 0; apL < 2; ++apL) {
                    int cap = 3 * ((apL + apR) % 2);
                    int max_l_pr = std::min(18, cap - r_pr);
                    if (max_l_pr < -15) continue;
                    int pidx = (max_l_pr + 15) / 3;
                    auto& wm = (apL == 0) ? wm0 : wm1;
                    if (r_f == 1) {
                        wm[static_cast<size_t>(st_idx(uid, de_l, 0, pidx)) * nw + w_i] |= bit;
                        wm[static_cast<size_t>(st_idx(uid, de_l, 1, pidx)) * nw + w_i] |= bit;
                    } else {
                        wm[static_cast<size_t>(st_idx(uid, de_l, 1, pidx)) * nw + w_i] |= bit;
                    }
                }
            };
            if (u_dense[0] != -1)
                for (const auto& tl : get_tail(0)) rec(u_dense[0], tl.d, tl.f, tl.v);
            int lim_q = std::min(R, max_rem_len);
            for (int q = 0; q < lim_q; ++q) {
                const auto& tl_vec = get_tail(q + 1);
                if (tl_vec.empty()) continue;
                auto it = rem_specs.find(rs.substr(0, q + 1));
                if (it == rem_specs.end()) continue;
                for (const auto& rsp : it->second)
                    for (const auto& tl : tl_vec) {
                        int nd = tl.d + rsp.de;
                        if (nd >= -10 && nd <= 13) {
                            int nv = std::max(-15, rsp.pr + tl.v);
                            if (nv <= 18) rec(rsp.uid, nd, tl.f | rsp.wide, nv);
                        }
                    }
            }
        }

        for (int apL = 0; apL < 2; ++apL) {
            auto& wm = (apL == 0) ? wm0 : wm1;
            for (int uid = 0; uid < NU; ++uid)
                for (int de = -9; de <= 12; ++de)
                    for (int wf = 0; wf < 2; ++wf)
                        for (int p = 10; p >= 0; --p) {
                            size_t dst = static_cast<size_t>(st_idx(uid, de, wf, p)) * nw;
                            size_t src = static_cast<size_t>(st_idx(uid, de, wf, p + 1)) * nw;
                            for (int w = 0; w < nw; ++w) wm[dst + w] |= wm[src + w];
                        }

            int lgrp = 2 * fL + apL;
            long long r_c26 = 0, r_g30 = 0;
            for (int rid : rids) { r_c26 += half_c26[rid]; r_g30 += half_g30[rid]; }
            for (int lid : grp_ids[lgrp]) {
                if (half_c26[lid]) c26_tot += r_c26;
                if (half_g30[lid]) g30_tot += r_g30;
                auto& m = left_win[static_cast<size_t>(lid) * 2 + apR];
                for (const auto& st : left_st[lid]) {
                    int pidx = (st.pr + 15) / 3;
                    size_t src = static_cast<size_t>(st_idx(u_dense[st.u], st.de, st.wf, pidx)) * nw;
                    for (int w = 0; w < nw; ++w) m[w] |= wm[src + w];
                }
                for (int w = 0; w * 64 < NR; ++w) {
                    uint64_t valid = (w * 64 + 64 <= NR) ? ~0ULL : ((1ULL << (NR - w * 64)) - 1ULL);
                    pass_s0 += __builtin_popcountll(m[w] & valid);
                    uint64_t bad = (~m[w]) & valid;
                    while (bad) {
                        int b = __builtin_ctzll(bad);
                        miss_s0.push_back({lid, rids[w * 64 + b]});
                        bad &= bad - 1;
                    }
                }
            }
        }
    }

    long long pass_mrot = 0, pass_irot = 0;
    for (const auto& kv : miss_s0) {
        int lid = kv.first, rid = kv.second;
        int g[6] = {lid / (NG * NG), (lid / NG) % NG, lid % NG,
                    rid / (NG * NG), (rid / NG) % NG, rid % NG};
        int ap_tot = (aap[g[0]] + aap[g[1]] + aap[g[2]] + aap[g[3]] + aap[g[4]] + aap[g[5]]) % 2;
        bool ok_m = false;
        for (int r = 1; r < 6; ++r) {
            int nl = (g[r] * NG + g[(r + 1) % 6]) * NG + g[(r + 2) % 6];
            int nr = (g[(r + 3) % 6] * NG + g[(r + 4) % 6]) * NG + g[(r + 5) % 6];
            int apR2 = (aap[g[(r + 3) % 6]] + aap[g[(r + 4) % 6]] + aap[g[(r + 5) % 6]]) % 2;
            int p2 = pos_in_grp[nr];
            if ((left_win[static_cast<size_t>(nl) * 2 + apR2][p2 >> 6] >> (p2 & 63)) & 1ULL) {
                ok_m = true;
                break;
            }
        }
        if (ok_m) ++pass_mrot;
        else {
            AGY25_REQUIRE(solve_circle_bool(vb, half_s[lid] + half_s[rid], 3 * ap_tot));
            ++pass_irot;
        }
    }
    long long tot_c38 = pass_s0 + pass_mrot + pass_irot;
    AGY25_REQUIRE(tot_c38 == 334770724LL);
    AGY25_REQUIRE(g30_tot == 81010368LL);
    AGY25_REQUIRE(c26_tot == 34325824LL);

    // Also verify the extremal two-sided circles outside C_38^6 directly:
    for (string hc : {"MAAMAMBMBMAAMBA",
                      "MAABAAAAMABAAMCCMAABAAAAMABAAMCC",
                      "MAAAABAAAAMBMCMBMCMB",
                      "MAAAACAAAAMBMCMBMCMC",
                      "MAAAAABBAAAAAMAAAAACCAAAAAMMMMM",
                      "MAABBAMCCAAMAAMAMAA"}) {
        int cap = 3 * (static_cast<int>(std::count(hc.begin(), hc.end(), 'A')) % 2);
        AGY25_REQUIRE(solve_circle_bool(vb, hc, cap));
    }

    std::cout << "[Suite 3 PASS] Exhaustive 334,770,724-core C_38^6 = (G_30 U R_8)^6 theorem verified:\n"
              << "  - Seam 0 open-seam bitset: " << pass_s0 << " | Mark-origin rotation: " << pass_mrot
              << " | Intra-gap origin: " << pass_irot << " (0 failures)\n"
              << "  - Certified subsets: all 81,010,368 G_30^6 cores + all 34,325,824 irreducible non-barrier C_26^6 cores\n";
}

// ============================================================================
// Suite 4: Linear-Time m(G) <= 1 Recognition (1111) & Two-Sided Raw Reduction
// ============================================================================

int min_triple_runs_1111(const string& g) {
    int n = static_cast<int>(g.size());
    vector<int> pf(n + 1, 0);
    int a = 0, d = 0;
    for (int i = 0; i < n; ++i) {
        if (g[i] == 'A') a = (a + 1) % 6;
        else if (g[i] == 'B') d = (d + 1) % 3;
        else if (g[i] == 'C') d = (d + 2) % 3;
        else AGY25_REQUIRE(false);
        pf[i + 1] = 3 * a + d;
    }
    constexpr int BIG = 999999;
    vector<array<int, 3>> dp(n + 1, {BIG, BIG, BIG});
    array<array<int, 3>, 18> best_fib;
    for (auto& arr : best_fib) arr = {BIG, BIG, BIG};
    dp[0][0] = 0;
    for (int i = 0; i <= n; ++i) {
        int f = pf[i];
        for (int k = 0; k < 3; ++k) {
            if (best_fib[f][k] < dp[i][k]) dp[i][k] = best_fib[f][k];
            if (dp[i][k] < best_fib[f][k]) best_fib[f][k] = dp[i][k];
        }
        if (i == n) break;
        int ck = (g[i] == 'A') ? 0 : (g[i] == 'B' ? 1 : 2);
        for (int pk = 0; pk < 3; ++pk) {
            if (dp[i][pk] == BIG) continue;
            int add_r = (ck != 0 && ck != pk) ? 1 : 0;
            if (dp[i][pk] + add_r < dp[i + 1][ck]) dp[i + 1][ck] = dp[i][pk] + add_r;
        }
    }
    return std::min({dp[n][0], dp[n][1], dp[n][2]});
}

int brute_min_pure_runs(const string& g) {
    int n = static_cast<int>(g.size());
    vector<int> pf(n + 1, 0);
    int a = 0, d = 0;
    for (int i = 0; i < n; ++i) {
        if (g[i] == 'A') a = (a + 1) % 6;
        else if (g[i] == 'B') d = (d + 1) % 3;
        else if (g[i] == 'C') d = (d + 2) % 3;
        pf[i + 1] = 3 * a + d;
    }
    int best = 999;
    for (int mask = 0; mask < (1 << n); ++mask) {
        int prev = 0;
        bool ok = true;
        string kept;
        for (int i = 0; i < n; ++i) {
            if ((mask >> i) & 1) {
                if (i > prev && pf[i] != pf[prev]) { ok = false; break; }
                kept.push_back(g[i]);
                prev = i + 1;
            }
        }
        if (ok && prev < n && pf[n] != pf[prev]) ok = false;
        if (!ok) continue;
        int r = 0, lk = 0;
        for (char c : kept) {
            int ck = (c == 'A') ? 0 : (c == 'B' ? 1 : 2);
            if (ck != 0 && ck != lk) ++r;
            lk = ck;
        }
        if (r < best) best = r;
    }
    return best;
}

// Constructive linear-time reduction of ANY m(G) <= 1 raw gap to P_{18}^{(<=1)} (`150` canonical gaps):
pair<string, vector<pair<int, string>>> reduce_to_p150_gap(const string& raw_gap, const vector<string>& p150) {
    int n = static_cast<int>(raw_gap.size());
    vector<pair<int, int>> pref_f(n + 1, {0, 0});
    for (int i = 0; i < n; ++i) {
        auto [a, d] = pref_f[i];
        if (raw_gap[i] == 'A') a = (a + 1) % 6;
        else if (raw_gap[i] == 'B') d = (d + 1) % 3;
        else if (raw_gap[i] == 'C') d = (d + 2) % 3;
        else AGY25_REQUIRE(false);
        pref_f[i + 1] = {a, d};
    }
    for (const string& tgt : p150) {
        if (fiber_f(tgt) != pref_f[n]) continue;
        int T = static_cast<int>(tgt.size());
        vector<vector<int>> dp(T + 1, vector<int>(n + 1, -2));
        dp[0][0] = -1;
        for (int t = 0; t <= T; ++t) {
            map<pair<int, int>, int> first_seen;
            for (int i = 0; i <= n; ++i) {
                if (dp[t][i] != -2 && !first_seen.count(pref_f[i])) first_seen[pref_f[i]] = i;
                else if (dp[t][i] == -2 && first_seen.count(pref_f[i])) dp[t][i] = first_seen[pref_f[i]];
            }
            if (t < T) {
                for (int i = 0; i < n; ++i)
                    if (dp[t][i] != -2 && raw_gap[i] == tgt[t] && dp[t + 1][i + 1] == -2)
                        dp[t + 1][i + 1] = i;
            }
        }
        if (dp[T][n] != -2) {
            vector<int> kept_pos;
            int ct = T, ci = n;
            while (ct > 0 || ci > 0) {
                if (ct > 0 && ci > 0 && raw_gap[ci - 1] == tgt[ct - 1] && dp[ct][ci] == ci - 1) {
                    kept_pos.push_back(ci - 1);
                    --ct; --ci;
                } else {
                    int pi = dp[ct][ci];
                    AGY25_REQUIRE(pi >= 0 && pi < ci && pref_f[pi] == pref_f[ci]);
                    ci = pi;
                }
            }
            std::reverse(kept_pos.begin(), kept_pos.end());
            vector<pair<int, string>> erasures;
            int prev = 0;
            for (int t = 0; t < T; ++t) {
                if (kept_pos[t] > prev) {
                    string er = raw_gap.substr(prev, kept_pos[t] - prev);
                    AGY25_REQUIRE(fiber_f(er) == std::make_pair(0, 0));
                    erasures.push_back({t, er});
                }
                prev = kept_pos[t] + 1;
            }
            if (prev < n) {
                string er = raw_gap.substr(prev, n - prev);
                AGY25_REQUIRE(fiber_f(er) == std::make_pair(0, 0));
                erasures.push_back({T, er});
            }
            return {tgt, erasures};
        }
    }
    AGY25_REQUIRE(false);
    return {"", {}};
}

void verify_suite4_recognizer_and_reduction(const GapSets& gs) {
    int checked = 0, m_le1 = 0;
    auto dfs = [&](auto& self, const string& s) -> void {
        int m_dp = min_triple_runs_1111(s);
        int m_bf = brute_min_pure_runs(s);
        AGY25_REQUIRE(m_dp == m_bf);
        ++checked;
        if (m_dp <= 1) {
            ++m_le1;
            auto [red, ers] = reduce_to_p150_gap(s, gs.p150);
            string rec;
            map<int, string> em(ers.begin(), ers.end());
            for (size_t i = 0; i < red.size(); ++i) {
                if (em.count(static_cast<int>(i))) rec += em[static_cast<int>(i)];
                rec.push_back(red[i]);
            }
            if (em.count(static_cast<int>(red.size()))) rec += em[static_cast<int>(red.size())];
            AGY25_REQUIRE(rec == s);
        }
        if (s.size() == 7) return;
        for (char c : {'A', 'B', 'C'}) self(self, s + c);
    };
    dfs(dfs, "");
    AGY25_REQUIRE(checked == 3280 && m_le1 == 1736);

    // Explicit check on split-six-swap & right-loaded raw gaps outside G_30:
    for (const auto& kv : vector<pair<string, string>>{
             {"BBBBAAAAAAA", "BA"},
             {"AAAABBBBAAAA", "AAAABAAAA"},
             {"ABBBBBA", "ABBA"},
             {"AAAAACCCCCAAAAA", "AAAAACCAAAAA"}}) {
        AGY25_REQUIRE(min_triple_runs_1111(kv.first) == 1);
        auto [red, ers] = reduce_to_p150_gap(kv.first, gs.p150);
        AGY25_REQUIRE(red == kv.second && !ers.empty());
    }

    std::cout << "[Suite 4 PASS] Linear-time m(G) <= 1 recognizer (1111) & constructive P_150 reduction verified:\n"
              << "  - Exact agreement with brute-force F=(0,0) erasure on all 3,280 words of length <= 7 (1,736 with m(G) <= 1)\n"
              << "  - Constructive splice reduction verified on all 1,736 m(G) <= 1 words + split-six-swap raw gaps\n";
}

// ============================================================================
// Suite 5: End-to-End Physical S_N Lifting Replays Across All Regimes
// ============================================================================

Chart191 build_neutral_loop_chart(const VerifiedBank& vb, const string& z) {
    AGY25_REQUIRE(fiber_f(z) == std::make_pair(0, 0));
    if (z.empty()) return {{}, 0, {}, {}};
    int qz = word_q(z);
    if (vb.unmarked_lift.count({z, qz})) return vb.unmarked_lift.at({z, qz});
    int L = static_cast<int>(z.size());
    for (int p = 1; p < L; ++p) {
        string a = z.substr(0, p), b = z.substr(p);
        if (fiber_f(a) == std::make_pair(0, 0) && vb.unmarked_lift.count({a, word_q(a)})) {
            auto ca = vb.unmarked_lift.at({a, word_q(a)});
            auto cb = build_neutral_loop_chart(vb, b);
            auto jt = join_two(ca, cb);
            AGY25_REQUIRE(verify_chart_191(jt) <= 0);
            return jt;
        }
    }
    AGY25_REQUIRE(false);
    return {};
}

void verify_lifted_physical_board(const VerifiedBank& vb, const string& core,
                                  const vector<pair<int, string>>& neutral_ins) {
    auto [fa, fd] = fiber_f(core);
    AGY25_REQUIRE((fa == 0 || fa == 3) && fd == 0);
    AGY25_REQUIRE(std::count(core.begin(), core.end(), 'M') == 6);
    int na_core = static_cast<int>(std::count(core.begin(), core.end(), 'A'));
    int cap = 3 * (na_core % 2);

    auto [rot_sites_core, tiles_spec] = reconstruct_circle_partition(vb, core, cap);
    int L = static_cast<int>(core.size());

    map<int, string> ins_by_letter;
    for (const auto& kv : neutral_ins) {
        AGY25_REQUIRE(0 <= kv.first && kv.first < L);
        AGY25_REQUIRE(fiber_f(kv.second) == std::make_pair(0, 0));
        ins_by_letter[kv.first] += kv.second;
    }

    int rot_let = 0, acc_s = 0;
    while (rot_let < L && acc_s != rot_sites_core) { acc_s += letter_w(core[rot_let]); ++rot_let; }
    AGY25_REQUIRE(acc_s == rot_sites_core);

    vector<Chart191> lifted_tiles;
    string raw_rot;
    int cur_let = 0;
    for (const auto& wp : tiles_spec) {
        const string& tw = wp.first;
        const FullChart& fc = wp.second;
        if (tw == "MMM" && (fc.e == 0 || fc.e == 3)) {
            int sub_e = fc.e / 3;
            for (int m_i = 0; m_i < 3; ++m_i) {
                int orig_idx = (rot_let + cur_let + m_i) % L;
                auto it = ins_by_letter.find(orig_idx);
                if (it != ins_by_letter.end() && !it->second.empty()) {
                    raw_rot += it->second;
                    lifted_tiles.push_back(build_neutral_loop_chart(vb, it->second));
                }
                raw_rot.push_back('M');
                lifted_tiles.push_back({{0}, sub_e, {}, {}});
            }
            cur_let += 3;
            continue;
        }
        auto t_cuts = boundaries(tw);
        vector<pair<int, Chart191>> tile_ins;
        for (size_t k = 0; k < tw.size(); ++k) {
            int orig_idx = (rot_let + cur_let + static_cast<int>(k)) % L;
            auto it = ins_by_letter.find(orig_idx);
            if (it != ins_by_letter.end() && !it->second.empty()) {
                raw_rot += it->second;
                if (k == 0) lifted_tiles.push_back(build_neutral_loop_chart(vb, it->second));
                else tile_ins.push_back({t_cuts[k], build_neutral_loop_chart(vb, it->second)});
            }
            raw_rot.push_back(tw[k]);
        }
        cur_let += static_cast<int>(tw.size());
        lifted_tiles.push_back(insert_many_191(fc.ch, std::move(tile_ins)));
    }
    AGY25_REQUIRE(cur_let == L);

    int N = word_w(raw_rot);
    int b = word_q(raw_rot) + 3;
    AGY25_REQUIRE(b % 3 == 0 && (N - b) % 3 == 0);
    auto moves = compose_circle_191(N, b, lifted_tiles);
    auto sig_raw = perm_word(raw_rot);
    vector<int> board(N);
    for (int i = 0; i < N; ++i) board[i] = mod_pos(sig_raw[i] + b, N);
    auto sorted = apply_circ(board, moves);
    for (int i = 0; i < N; ++i) AGY25_REQUIRE(sorted[i] == i);

    int J = static_cast<int>(moves.size());
    int charge = 3 * J - b * (N - b);
    int raw_na = static_cast<int>(std::count(raw_rot.begin(), raw_rot.end(), 'A'));
    AGY25_REQUIRE(raw_na % 2 == na_core % 2);
    AGY25_REQUIRE(charge <= cap);
    AGY25_REQUIRE(J <= cap_b_n(N));
}

void verify_suite5_physical_replays(const VerifiedBank& vb) {
    struct Case { string core; vector<pair<int, string>> ins; };
    const vector<Case> cases = {
        // 1. Right-loaded R_8 non-barrier gaps (BA, BAA, BAAA, BBA, CA, CAA, CAAA, CCA) & newly closed extremal orbits:
        {"MAAMAMBMBMAAMBA", {}},
        {"MAAMAMBMBMAAMBA", {{2, "BC"}, {8, "BBB"}, {13, "AAAAABAC"}}},
        {"MBAMCAMBAMCAMAMA", {{1, "BBB"}, {7, "CCC"}, {13, "BBCC"}}},
        {"MBAAMCAAMBAAMCAAMAM", {{2, "BCBC"}, {10, "AAAAAA"}}},
        {"MBAAAMCAAAMBAAAMCAAAMM", {{3, "BBB"}, {12, "AAAAABAC"}}},
        {"MBBAMCCAMBBAMCCAMAMA", {{2, "CB"}, {9, "BBCC"}}},
        {"MAMAMABMAMAMCA", {}},
        {"MAMAMABMAMAMCA", {{3, "BBB"}, {11, "AAAAABAC"}}},
        {"MMBMCAAAMAACCMBBAM", {{4, "BC"}, {13, "CCC"}}},
        {"MMBAMAAMCCMAAMAB", {{2, "BBCC"}, {10, "BCBC"}}},

        // 2. Newly discovered 8-move guarded ABBA@6 = 0 & ACCA@4 = 0 intra-gap absorption with interior neutral loops:
        {"MABBAMACCAMAAMMM", {}},
        {"MABBAMACCAMAAMMM", {{2, "BBB"}, {3, "BC"}, {7, "CCC"}, {8, "AAAAABAC"}}},
        {"MAABBAMACCAAMMMM", {{3, "BBCC"}, {9, "BCBC"}}},
        {"MABBAAAMACCAAAMAMMM", {{2, "AAAAAA"}, {10, "BBB"}}},
        {"MAABBAAAMAACCAAAMAAMMM", {{4, "BC"}, {12, "AAAAABAC"}}},
        {"MABBAMACCAMAAAMAAMM", {{2, "BBB"}, {8, "CCC"}}},

        // 3. Split-six-swap gaps (6 <= i+j <= 10, including AAAABAAAA/AAAACAAAA & MAABAAAAMABAAMCC^2):
        {"MAABAAAAMABAAMCCMAABAAAAMABAAMCC", {}},
        {"MAABAAAAMABAAMCCMAABAAAAMABAAMCC", {{3, "BC"}, {14, "BBB"}, {25, "AAAAABAC"}}},
        {"MAAAABAAAAMAAAACAAAAMAAMMM", {}},
        {"MAAAABAAAAMAAAACAAAAMAAMMM", {{5, "BBB"}, {6, "BCBC"}, {16, "CCC"}}},
        {"MAAAACAAAAMAAAABAAAAMAAMMM", {{5, "CCC"}, {16, "BBCC"}}},
        {"MAAAAABBAAAAAMAAAAACCAAAAAMAAAAMMM", {{6, "BBB"}, {7, "BC"}, {20, "AAAAABAC"}}},
        {"MAAAAABAAAAAMAAAAACAAAAAMAAAAMMM", {{6, "BCBC"}, {19, "AAAAAA"}}},
        {"MAAABAAAMAAACAAAMMMM", {{4, "BBB"}, {12, "CCC"}}},

        // 4. Two-sided pure-swap mark clouds (v+u in {3, 5, 6}) between natural-offset barriers:
        {"MABAAAMAAABAMAACCAAMMM", {{2, "BC"}, {9, "BBB"}}},
        {"MABAAAMAABAAMAACCAAMMM", {{3, "BBCC"}, {11, "CCC"}}},
        {"MABAAAAMAABAMAACCAAMMM", {{2, "AAAAABAC"}, {10, "BCBC"}}},
        {"MABAAAMAAABAMAACCAMAMM", {{4, "BBB"}, {13, "AAAAAA"}}},

        // 5. Mixed C_38^6 opposite-edge, 18/21/24-site cap boundary, & multi-loop stress tests:
        {"MBMCMBMCMBMC", {}},
        {"MBMCMBMCMBMC", {{1, "BC"}}},
        {"MBMCMBMCMBMC", {{1, "BBB"}}},
        {"MBMCMBMCMBMC", {{1, "BC"}, {4, "CB"}, {8, "BBB"}}},
        {"MMBAMMCAMAAMAA", {{3, "BCBC"}, {9, "BBCC"}}},
        {"MMBBAMMCCAMAAMAA", {{3, "BBB"}, {10, "AAAAABAC"}}},
        {"MAMBAAAMAABBMCCAMBBMAAAAA", {{3, "BC"}, {13, "CCC"}}},
        {"MAMBAAAMAABBMCCAMCAMAAAA", {{4, "BBB"}, {16, "BBCC"}}},
        {"MAAMAAMAAMAAABMMCAAA", {{2, "BCBC"}, {15, "AAAAABAC"}}},
        {"MMABMAACMMCAAMBA", {{3, "BBB"}, {12, "BC"}}},
        {"MMAAMABMMCAMAA", {{4, "CCC"}, {10, "AAAAAA"}}},
        {"MMBAAMAMAAMCCMAB", {{2, "BC"}, {9, "BBB"}, {14, "BBCC"}}},
    };
    AGY25_REQUIRE(cases.size() == 40);

    int max_n = 0;
    for (const auto& tc : cases) {
        verify_lifted_physical_board(vb, tc.core, tc.ins);
        int raw_n = word_w(tc.core);
        for (const auto& kv : tc.ins) raw_n += word_w(kv.second);
        max_n = std::max(max_n, raw_n);
    }

    // Explicit manuscript cap sanity check at N=21 (B_21=38) and N=24 (B_24=49):
    AGY25_REQUIRE(cap_b_n(21) == 38 && cap_b_n(24) == 49);

    std::cout << "[Suite 5 PASS] End-to-end physical S_N lifting replays verified:\n"
              << "  - All " << cases.size() << " lifted physical boards (up to N = " << max_n
              << ") sorted to identity within 3J - b(N-b) <= 3(#A mod 2) and J <= (N^2+15)//12\n";
}

} // namespace

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::cout << "========================================================================\n"
              << "Task AGY-25 Standalone C++17 Verifier: Within-Gap Triple-Interval Transport\n"
              << "========================================================================\n";

    VerifiedBank vb = build_verified_bank();
    std::cout << "[Init PASS] Verified 376 dihedral_4 seed orbits -> " << vb.guarded.size()
              << " boundary-protected (191) charts + " << vb.unmarked_lift.size()
              << " neutral loop lifting charts\n";

    verify_suite1_obstructions(vb);
    GapSets gs = verify_suite2_within_gap_transport(vb);
    verify_suite3_c38_six_mark(vb, gs);
    verify_suite4_recognizer_and_reduction(gs);
    verify_suite5_physical_replays(vb);

    auto t1 = std::chrono::steady_clock::now();
    double secs = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "========================================================================\n"
              << "ALL 5 AGY-25 VERIFICATION SUITES PASSED PERFECTLY in " << secs << "s!\n"
              << "========================================================================\n";
    return 0;
}
