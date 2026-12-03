// Standalone C++17 Verifier for Task AGY-24:
// Residual Marked-Gap Offset Transfer, Unconditional Equation (1108) Seam
// Obstructions, the 81,010,368-Core Single-Interval Six-Mark Theorem, and the
// 873,600-Core Separated Weak Odd-Factor Theorem.
//
// Compile & run:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror \
//       verify_residual_gap_offset_transfer.cpp -o verify_residual_gap_offset_transfer
//   ./verify_residual_gap_offset_transfer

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

#define AGY24_REQUIRE(cond)                                                     \
    do {                                                                        \
        if (!(cond)) {                                                          \
            std::cerr << "AGY-24 ASSERTION FAILED at line " << __LINE__ << ": " \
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

long long cap_b_n(int n) {
    AGY24_REQUIRE(n == 9 || n >= 11);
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
        else { AGY24_REQUIRE(false); }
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
    AGY24_REQUIRE(0 <= s && s + 4 <= n);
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
    AGY24_REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    for (int mv : ch.front) {
        AGY24_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        AGY24_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) AGY24_REQUIRE(q[i] == i);
    for (int dc : req_cuts) AGY24_REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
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
        AGY24_REQUIRE(false);
    }
    return out;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    AGY24_REQUIRE(((n - left.e) % 3 == 0 || right.e % 3 == 0) &&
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
            for (int i = 0; i < size; ++i) AGY24_REQUIRE(w[i] == i);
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
        AGY24_REQUIRE(0 <= d && d < n);
        AGY24_REQUIRE(pieces.empty() || pieces.back().d < d);
        AGY24_REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && 0 <= inner.e && inner.e <= h);
        AGY24_REQUIRE(is_common_cut_191(n, b, tile.front, tile.back, d));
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
                AGY24_REQUIRE(signs[j] * (goals[j] - ends[j]) >= 0);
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
    AGY24_REQUIRE(static_cast<int>(first.size() + second.size()) ==
                  static_cast<int>(tile.front.size() + tile.back.size()) + inside_len + cross_area / 3);
    Chart191 res{embedded, offset, first, second};
    int base_pr = verify_chart_191(tile);
    int new_pr = verify_chart_191(res);
    AGY24_REQUIRE(new_pr == base_pr + (3 * inside_len - inside_area));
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
        AGY24_REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        AGY24_REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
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
        AGY24_REQUIRE(prog);
    }
    return word;
}

vector<int> compose_circle_191(int n, int b, const vector<Chart191>& tiles) {
    AGY24_REQUIRE(!tiles.empty());
    if (tiles.size() == 1) {
        const auto& c = tiles[0];
        AGY24_REQUIRE(static_cast<int>(c.sig.size()) == n && c.e == b);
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
    AGY24_REQUIRE(off == n);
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
// Self-Contained 277-Orbit Irreducible Guarded Seed Bank + Neutral Loop Seeds
// ============================================================================

const char* const AGY24_SEEDS_277[] = {
    "AAAAA 3 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAAAB 7 -3 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAAMA 4 0 3 -6 3 2 8 -6 -7 4 -2 -3 -9 -6 -10",
    "AAAAAMA 6 0 3 2 -5 -6 -5 -2 -6 -3 9 -6 -3 9 -6 -7 -10",
    "AAAAAMMA 5 0 5 -6 -8 3 2 -5 8 -6 -7 4 -2 -3 -9 -6 -10 -11",
    "AAAAAMMMA 6 0 14 -4 10 -7 -8 1 11 6 -8 5 -10 4 1 -7 4 -7 -4 -8 11",
    "AAAAB 6 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAAABA 9 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AAAABB 9 0 3 7 6 -9 -4 -1 5 -3 8 6 -4 11 9 6 5 2",
    "AAAAMA 5 3 0 -4 -5 2 -1 8 -5 8 -5 3 2 -6",
    "AAAAMAA 6 0 4 4 -7 1 4 6 -4 -1 -5 -8 10 9 7 6 4",
    "AAAAMAMA 5 0 9 -7 -9 -10 8 -4 6 1 -4 -5 -7 -4 -1 10 -7 -4",
    "AAAAMB 6 0 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMM 4 0 1 2 -4 -6 3 -6 -7 4 2",
    "AAAAMMAMMA 7 0 5 -12 -9 2 6 5 -7 10 -8 -4 -5 -8 -9 -11 -12 7 -9 6 3 -9 2 6",
    "AAAAMMMAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 12 -9 6 -4 12 -9 6 5 2",
    "AAAB 3 3 3 1 -4 1 -4 6 -4 3",
    "AAAB 6 3 1 4 -1 3 -1 4 -5 6",
    "AAABA 5 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAABMA 6 0 2 5 4 -4 -1 7 -4 -1 7 -4 -5 -8 -9",
    "AAABMMB 9 -3 4 -9 -10 4 7 -4 -1 6 5 -2 -7 5 4 -8 -9",
    "AAAM 3 3 5 -2 4 -2 1 -3",
    "AAAMAA 3 3 9 -5 -7 -8 6 -2 4 -3 1 -3",
    "AAAMAAA 6 0 5 -9 3 2 -5 -6 -5 -2 -6 -3 9 8 -5 8 -5",
    "AAAMAAMA 5 0 2 2 -5 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAAMMA 6 0 4 -9 2 -5 -6 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2 -12",
    "AAAMAB 6 0 4 -7 -8 5 4 -4 -1 7 -4 -1 6 -4 -5",
    "AAAMAM 4 0 2 -5 2 -4 7 -5 2 -5 2",
    "AAAMAMA 6 3 1 4 -4 -1 -5 -6 3 -1 9 -6 9 -6 4 -7",
    "AAAMAMAA 5 0 2 2 -5 -7 -8 6 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAMB 9 0 6 3 6 2 5 -8 -9 -2 -3 -5 7 6 -8",
    "AAAMB 4 3 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMB 7 3 1 5 -1 3 -1 -4 7 5 3",
    "AAAMBA 6 0 9 8 -9 6 -2 -3 5 -8 5 4 6 5 -2",
    "AAAMBB 6 -3 9 -3 -5 -6 4 2 -8 -5 -9 -6 -5 8 -2 -5",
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
    "AABAMM 6 -3 7 -2 -3 -5 -7 -8 6 4 5 -2",
    "AABB 4 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 7 7 -2 -3 5 -6 5 4 -2",
    "AABBMA 6 -3 4 3 2 -5 -6 -5 -2 -6 -3 8 -6 -7 -9 -10",
    "AABC 6 0 7 7 4 3 6 2 -4 -5 -2",
    "AABMA 4 -3 4 3 -6 3 2 6 5 -2",
    "AABMA 6 -3 4 3 2 -5 -6 -2 -3 6",
    "AABMA 7 3 2 4 -7 -1 4 -1 7 4 -5",
    "AABMAA 6 0 2 3 -6 6 -3 6 -3 9 8 6 5 2 1",
    "AABMC 5 0 2 -6 3 -4 7 -4 2 -5 2 1 -6",
    "AAMA 3 3 5 -2 4 -3 1 -3",
    "AAMAAAMA 6 0 3 -10 -7 4 -6 9 -6 5 3 -1 -2 -7 -4 -8 -5 -10 -7",
    "AAMAAAMB 9 -3 7 11 -7 10 9 8 4 7 -5 7 6 3 -1 -2 -4 -5 10 -7",
    "AAMAAAMMA 6 0 15 11 8 7 5 4 -1 4 -6 3 -9 -10 -6 2 -7 5 -7 -8 11",
    "AAMAAB 6 0 2 -7 4 -5 6 9 6 3 -1 -2 -4 -5 -7",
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
    "AAMAMMA 5 0 6 -7 -8 5 3 2 -4 6 5 -2 -3",
    "AAMB 3 0 4 -1 -3 -4 2 -3",
    "AAMBA 4 3 1 2 -4 -6 3 2 7 -5 -6 3",
    "AAMBA 7 3 8 4 7 1 -4 5 1 4 -6",
    "AAMBAMA 9 0 5 6 2 5 -8 -9 -2 -4 6 5 3 9 -6",
    "AAMBB 6 0 3 -6 -7 4 5 4 -1 4 -6 -1 4",
    "AAMBBA 9 3 10 7 10 6 9 4 7 2 -5 6 -8 -2 5 4",
    "AAMBBMAMA 6 0 9 10 9 8 -4 -5 8 2 -5 -6 -9 -10 -11 8 -5 -2 13 -11 8 7 -4 -12 -14",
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
    "ABBMA 6 0 7 4 -1 3 -6 -7 2 5 -3 -4 7",
    "ABBMA 8 0 4 -8 2 5 -8 3 2 6 -3",
    "ABBMAB 11 0 3 -8 10 9 3 -1 6 3 2 9 6 -3",
    "ABBMAC 5 0 7 -2 -8 -9 6 -3 -4 -5 9 8 7 -10 6 4 -2 -3",
    "ABBMB 6 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "ABBMMMA 10 0 2 9 8 3 -1 6 3 2 9 6 -3",
    "ABC 3 3 4 -5 -2 4 -3 -3 2",
    "ABC 5 3 6 1 1 -4 -5 3 -5",
    "ABMA 3 0 3 1 -4 1 -4 -4",
    "ABMAAMA 9 0 8 9 8 -10 5 8 1 4 7 4 -1 7 4",
    "ABMAB 3 0 3 1 -4 1 7 6 -4 -5 -8",
    "ABMAB 8 0 4 -2 3 7 6 3 6 2 5",
    "ABMAC 3 0 3 -6 -2 -3 -6 -7 5 -2 -3",
    "ABMAC 8 0 6 1 8 5 4 -6 -7 -1 4",
    "ABMAMA 3 3 0 -6 8 -6 4 -2 -3 1 -7 -4",
    "ABMAMA 9 3 1 7 -1 3 -4 2 7 5",
    "ABMAMMA 6 -3 4 -8 5 1 4 -4 -1 -5 -6 -7 4 -8",
    "ABMB 6 -3 3 5 1 4 -1 4",
    "ABMC 3 -3 3 1 -4 1 -4 -5",
    "ABMC 6 3 5 1 4 -6 1 4 -3 4",
    "ABMMA 3 0 1 1 -4 -1 6 -4 -5",
    "ABMMA 6 0 6 5 1 4 -6 1 4",
    "ABMMAB 6 0 10 -4 -6 8 5 2 1 -4 -6 -7 5 -4 7",
    "ABMMB 9 3 4 -2 3 6 -7",
    "ABMMMA 6 0 3 5 1 4 4 -1 4 7 6",
    "ABMMMA 7 0 1 5 -1 4 -1 4 7 6",
    "AMAAAAMA 6 0 6 7 -2 -3 6 5 4 7 -5 -2 10 8 7 -4 -9 7 -11",
    "AMAAAB 6 0 4 -7 -8 5 4 -5 -2 7 6 -3 1 6 -3",
    "AMAAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 6 -8 5 4 9 8 -5 -2 12",
    "AMAAAMM 5 0 2 2 -5 -4 -5 2 8 7 -5 2 -5",
    "AMAAB 4 3 1 2 -4 -5 2 7 6 -5 2 -5",
    "AMAABMA 9 0 2 6 -9 -3 5 4 2 1 -6 9 8 5 4",
    "AMAAMAAMAM 7 0 8 5 3 -8 -12 -9 6 2 5 9 8 -10 -5 13 -2 -6 -7 12 5 10 -7 -8",
    "AMAAMAB 9 0 3 5 -8 -9 -2 5 -2 4 -7 4 1 -7 -8",
    "AMAAMAMA 4 3 0 -7 -8 5 -3 10 -8 -9 6 -3 2 -4 1 -5",
    "AMAAMAMA 6 3 0 -5 -2 8 -5 -2 8 -9 7 -4 1 6 -4 -5 -10 -7",
    "AMAAMAMB 9 0 2 -10 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10",
    "AMAAMB 5 3 2 2 -5 -4 -5 2 7 6 -5 2 -5 -8",
    "AMAAMB 9 3 4 7 -8 4 7 -1 3 2",
    "AMAAMBMA 9 0 1 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10 -11",
    "AMAAMMA 2 0 5 -7 4 -2 -3 1 -7",
    "AMAAMMA 5 0 8 7 -2 -3 6 5 1 4 3 -4 7",
    "AMAAMMMA 6 0 4 -8 5 1 4 -4 -1 7 6 -3 -8 6 5",
    "AMAB 2 0 4 4 -2 -3 1",
    "AMAB 6 0 1 4 -1 3 2",
    "AMABB 6 0 7 7 1 -4 6 5 1 4 -3 6 5",
    "AMAMA 3 3 0 -3 5 -3 1 -4 1",
    "AMAMAB 9 3 6 4 2 -5 8 6 -7 2",
    "AMAMABMA 9 0 6 7 6 -9 -10 4 7 -3 -4 -1 -5 -6 3 2 -7 10",
    "AMAMAMA 5 0 6 5 -2 5 -7 4 3 6 5 -2 -7",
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
    "AMBAMB 6 0 3 2 -5 -6 5 4 -2 -3 -6 -7 -8 5 -9",
    "AMBAMB 9 0 3 8 4 7 -2 4 3 1 7 -4",
    "AMBAMC 6 0 5 -3 4 1 -7 4 6 5 4 -7 -8 -1 4",
    "AMBAMM 6 0 8 -1 -2 -4 7 -4 3 -5 -6",
    "AMBB 6 3 3 2 -3 -6 3 2 6 5",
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
    "AMBMB 7 3 1 5 3 -1 6 3 2 -4 7",
    "AMBMB 9 3 4 2 -3 6 -7",
    "AMBMC 4 -3 5 -1 -2 -4 -5 3 6 5",
    "AMBMMC 8 -3 1 6 -2 4 3 1 7 6",
    "AMBMMMA 6 0 1 -6 5 -2 5 -2 8 7 5 4 1",
    "AMMAAB 8 -3 4 2 -5 7 6 3 2 6",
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
    "AMMMAMB 5 0 3 -7 4 3 -4 -1 6 -4 -1 -5 -7",
    "AMMMB 2 3 2 -5 -2 5 5 -2",
    "AMMMB 6 3 4 -5 2 -5 -5 2",
    "AMMMMA 3 0 2 -2 -3 5 -2 5",
    "AMMMMB 3 3 0 -5 -2 6 5 -3 -4 1",
    "AMMMMB 6 3 0 -1 4 -1 4 3 -5 -6",
    "AMMMMMB 6 -3 3 2 -5 -6 -2 -3 -4 -5",
    "AMMMMMMA 3 0 2 -2 -3 -5 -2 7 -5 -6",
    "BAAAMB 6 -3 9 -5 2 9 8 -5 2 8 -5 -6 -5 8 -2 -5",
    "BAAAMM 6 -3 6 -3 -5 -7 -8 6 4 5 -2 -3",
    "BAAB 7 0 2 6 5 -1 -2 5 4 -1",
    "BAAC 4 0 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAMAMB 9 -3 7 10 4 3 -6 9 8 7 -3 -4 -5 2 -6 9 -6",
    "BAAMB 8 0 6 7 -8 4 7 3 6 3 2",
    "BAB 5 -3 2 4 3 3 2",
    "BAC 3 -3 1 -3 -3 -4 2",
    "BAMAAMB 8 -3 7 10 -6 9 8 7 3 6 6 5 -2 4 9 -6 4 3",
    "BAMAMB 6 0 3 4 3 -6 -4 -5 -6 3 2 9 -6 9 8",
    "BAMAMC 6 0 3 4 3 -6 4 -3 -5 -6 -7 4 2 -8 -9",
    "BAMB 3 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 3 6 6 1 -2 5 3 -4 3",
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
    "BBMCMBM 9 0 11 7 -10 -10 -12 -5 -6 3 -6 9 8 7 6 -3 -4 2 -5 9 8",
    "BCB 6 0 4 6 5 3 -4 2 2",
    "BMAAAM 5 -3 2 -6 3 -4 -5 3 8 -5 2 -6",
    "BMAAMC 6 0 7 -9 6 -3 6 -8 5 4 6 5 -2 -3 -7",
    "BMAAMM 6 0 7 -2 -4 7 -4 3 -5 -6 -2",
    "BMAMAM 4 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "BMAMAM 6 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMB 4 3 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMC 4 -3 4 -2 -4 -5 3 6 5 -2",
    "BMAMM 6 3 2 5 4 -2 3 1",
    "BMB 3 0 1 -3 3 -2 -2",
    "BMB 6 0 2 3 -4",
    "BMBMC 6 -6 2 3 -6 5 4 3 -6 -7 2",
    "BMCMB 5 -6 4 -6 -7 4 3 6 5 -2 -3",
    "BMM 2 0 0 -2 -2",
    "BMMB 2 0 0 5 4 -2 -3",
    "BMMB 6 0 2 3 -5 2 5",
    "BMMC 3 0 4 -3 1 -5 -2 -3",
    "BMMMB 6 0 4 6 5 3 -4 3 2",
    "BMMMC 3 0 4 2 1 -4 1 -4 -5",
    "M 0 0 0",
    "MAAMBBM 9 0 10 9 5 8 3 6 -7 -10 2 5 8 4 -1",
    "MABMAM 6 0 6 -6 3 -6 -7 2 5 4 -1",
    "MBMAAMBM 8 0 10 -4 7 6 -9 -11 1 -4 6 5 -8 5 -3 -4 -6 9 8",
    "MBMAMBM 6 -3 8 7 -4 7 -9 6 5 1 4 6 -3 -4",
    "MMM 0 0 0",
};

// Unmarked F=(0,0) and odd-factor Stage-1 seeds for physical S_N lifting tests:
const char* const NEUTRAL_LIFT_SEEDS[] = {
    "BC 3 0 1 -1 -2 -3",
    "BBB 6 0 3 -6 3 -6 -2 -2 5",
    "BBCC 6 0 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 0 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAABAC 9 0 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
    "ABACA 6 3 8 -2 -9 6 -9 -3 -4 -5 -6 -4 -5 2 2 -6",
    "AABCA 6 -3 5 4 2 -5 -9 -6 6 9 -3 6 5 2",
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
    size_t seed_cnt = sizeof(AGY24_SEEDS_277) / sizeof(AGY24_SEEDS_277[0]);
    AGY24_REQUIRE(seed_cnt == 277);

    for (const char* raw : AGY24_SEEDS_277) {
        std::istringstream iss(raw);
        string w; int e, pr, fsz;
        iss >> w >> e >> pr >> fsz;
        vector<int> mvs; int m;
        while (iss >> m) mvs.push_back(m);
        AGY24_REQUIRE(0 <= fsz && fsz <= static_cast<int>(mvs.size()));
        int n = word_w(w), qw = word_q(w);
        AGY24_REQUIRE(e % 3 == 0 || (n - e) % 3 == 0);
        FullChart base{w, n, qw, e, e - qw, pr,
                       {perm_word(w), e,
                        vector<int>(mvs.begin(), mvs.begin() + fsz),
                        vector<int>(mvs.begin() + fsz, mvs.end())}};
        for (const auto& fc : dihedral_4_charts(base)) {
            int vpr = verify_chart_191(fc.ch, boundaries(fc.w));
            AGY24_REQUIRE(vpr == fc.price);
            auto k = std::make_pair(fc.w, fc.e);
            if (!vb.guarded.count(k) || fc.price < vb.guarded[k].price) {
                vb.guarded[k] = fc;
            }
        }
    }
    AGY24_REQUIRE(vb.guarded.size() == 1024);

    for (const auto& kv : vb.guarded) {
        const FullChart& fc = kv.second;
        int u = 0;
        for (char c : fc.w) {
            int cid = ch_id(c);
            if (vb.nodes[u].nxt[cid] == -1) {
                vb.nodes[u].nxt[cid] = static_cast<int>(vb.nodes.size());
                vb.nodes.emplace_back();
            }
            u = vb.nodes[u].nxt[cid];
        }
        vb.nodes[u].specs.push_back({fc.de, std::max(-15, fc.price), fc.e >= 3 ? 1 : 0, fc.w, fc.e});
    }
    vb.has_out.assign(vb.nodes.size(), 0);
    for (size_t u = 0; u < vb.nodes.size(); ++u)
        for (int c = 0; c < 4; ++c)
            if (vb.nodes[u].nxt[c] != -1) vb.has_out[u] = 1;

    // Also verify unmarked neutral/odd lifting seeds (unguarded interior cuts)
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
            AGY24_REQUIRE(verify_chart_191(fc.ch) == fc.price);
            vb.unmarked_lift[{fc.w, fc.e}] = fc.ch;
        }
    }
    return vb;
}

// ============================================================================
// Suite 1: Unconditional Equation (1108) All-Length Closed-Interface Obstructions
// ============================================================================

int inv_count(const vector<int>& r) {
    int c = 0;
    for (size_t i = 0; i < r.size(); ++i)
        for (size_t j = i + 1; j < r.size(); ++j)
            if (r[i] > r[j]) ++c;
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

struct LocalOrd { vector<int> s, t; int price; };

void verify_suite1_1108_obstructions(const VerifiedBank& vb) {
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
        vector<int> cands = (par == 0) ? vector<int>{-6, 0, 6} : vector<int>{-9, -3, 3, 9};
        for (int e = 0; e <= n; ++e) {
            if (e % 3 != 0 && (n - e) % 3 != 0) continue;
            int lb = par + 12;
            for (int cv : cands) {
                if (!prove_tile_lb_gt(u, e, cv)) { lb = cv; break; }
            }
            res[e] = lb;
        }
        return sub_lb_cache[u] = res;
    };

    auto partition_lb = [&](const string& W) -> tuple<int, int, int> {
        int L = static_cast<int>(W.size()), Q = word_q(W);
        vector<map<int, int>> dp(L + 1);
        dp[0][0] = 0;
        for (int i = 0; i < L; ++i) {
            for (int j = i + 1; j <= L; ++j) {
                const auto& m = get_sub_lb(W.substr(i, j - i));
                for (const auto& pe_pv : dp[i])
                    for (const auto& te_tv : m) {
                        int ne = pe_pv.first + te_tv.first;
                        int nv = pe_pv.second + te_tv.second;
                        if (!dp[j].count(ne) || nv < dp[j][ne]) dp[j][ne] = nv;
                    }
            }
        }
        int b_all = 999, b_d1 = 999, b_d12 = 999;
        for (const auto& ev : dp[L]) {
            b_all = std::min(b_all, ev.second);
            if (ev.first - Q == 1) b_d1 = std::min(b_d1, ev.second);
            if (ev.first - Q == 1 || ev.first - Q == 2) b_d12 = std::min(b_d12, ev.second);
        }
        return {b_all, b_d1, b_d12};
    };

    // 1A. 2 subgroup-impossible closed marked pairs (no closed phase-0 partition at ANY offset/length):
    for (string w : {"MAM", "MMA"}) {
        auto [b_all, b_d1, b_d12] = partition_lb(w);
        AGY24_REQUIRE(b_all == 999 && b_d1 == 999 && b_d12 == 999);
    }
    // 1B. 7 even-#A closed marked pairs with V_LB >= +6 > 0 across ALL discrepancies & endpoint lengths:
    for (string w : {"MBM", "MCM", "MAMA", "MAAM", "MMAA", "MAAAMA", "MAAAAM"}) {
        auto [b_all, b_d1, b_d12] = partition_lb(w);
        AGY24_REQUIRE(b_all == 6 && b_d1 >= 6 && b_d12 == 6);
        if (w == "MAAAMA") AGY24_REQUIRE(b_d1 == 12);
    }
    // 1C. 4 discrepancy-1 obstructed pairs resolved by closed pair-offset transfer (V_LB,d=1 = +6, V_all = 0):
    for (string w : {"MMB", "MMC", "BMCM", "CMBM"}) {
        auto [b_all, b_d1, b_d12] = partition_lb(w);
        AGY24_REQUIRE(b_all == 0 && b_d1 == 6);
        (void)b_d12;
    }
    AGY24_REQUIRE(vb.guarded.count({"MMB", 2}) && vb.guarded.at({"MMB", 2}).price == 0);
    AGY24_REQUIRE(vb.guarded.count({"MMC", 3}) && vb.guarded.at({"MMC", 3}).price == 0);

    // 1D. 3 closed 3-gap two-edge paths with V_LB = +6 > 0 across ALL discrepancies & endpoint lengths:
    for (string w : {"MAMAM", "MMAAM", "MAAMM"}) {
        auto [b_all, b_d1, b_d12] = partition_lb(w);
        AGY24_REQUIRE(b_all == 6 && b_d1 == 6 && b_d12 == 6);
    }

    std::cout << "[Suite 1 PASS] Equation (1108) all-length closed-interface obstructions verified:\n"
              << "  - 9 all-discrepancy closed marked-pair obstructions (MAM, MMA: INF; MBM, MCM, MAMA, MAAM, MMAA, MAAAMA, MAAAAM: V >= +6)\n"
              << "  - 4 discrepancy-1 pair-offset transfer witnesses (MMB, MMC, BMCM, CMBM: V_{d=1} >= +6, V_{d!=1} = 0)\n"
              << "  - 3 all-discrepancy closed 3-gap path obstructions (MAMAM, MMAAM, MAAMM: V >= +6 for all d, including d in {1,2})\n";
}

// ============================================================================
// Linear & Circular Menu Helpers over VerifiedBank
// ============================================================================

constexpr int MENU_MIN_D = -6, MENU_MAX_D = 9, MENU_ND = MENU_MAX_D - MENU_MIN_D + 1;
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
            for (const auto& sp : vb.nodes[u].specs) {
                for (int k = std::max(0, -sp.de); k < std::min(MENU_ND, MENU_ND - sp.de); ++k) {
                    for (int wf = 0; wf < 2; ++wf) {
                        int old = dp[i][k][wf];
                        if (old == INF) continue;
                        int nv = std::max(-15, old + sp.price);
                        auto& dst = dp[j + 1][k + sp.de][wf | sp.wide];
                        if (nv <= 21 && nv < dst) dst = static_cast<int8_t>(nv);
                    }
                }
            }
        }
    }
    return dp[n];
}

// Reconstruct an explicit circular partition (origin shift `rot_sites` + tiles) of `s` at discrepancy 3, price <= cap:
pair<int, vector<pair<string, FullChart>>> reconstruct_circle_partition(const VerifiedBank& vb, const string& s, int cap) {
    int L = static_cast<int>(s.size());
    int site_prefix = 0;
    for (int rot = 0; rot < L; ++rot) {
        string sr = s.substr(rot) + s.substr(0, rot);
        vector<MenuRow> dp(L + 1, empty_menu_row());
        struct BackPtr { int prev_i = -1, prev_k = -1, prev_wf = -1, e = -1; string w; };
        vector<array<array<BackPtr, 2>, MENU_ND>> par(L + 1);
        dp[0][-MENU_MIN_D][0] = 0;
        for (int i = 0; i < L; ++i) {
            int u = 0;
            for (int j = i; j < L; ++j) {
                u = vb.nodes[u].nxt[ch_id(sr[j])];
                if (u == -1) break;
                for (const auto& sp : vb.nodes[u].specs) {
                    for (int k = std::max(0, -sp.de); k < std::min(MENU_ND, MENU_ND - sp.de); ++k) {
                        for (int wf = 0; wf < 2; ++wf) {
                            int old = dp[i][k][wf];
                            if (old == INF) continue;
                            int nv = std::max(-15, old + sp.price);
                            int nk = k + sp.de, nwf = wf | sp.wide;
                            if (nv <= 21 && nv < dp[j + 1][nk][nwf]) {
                                dp[j + 1][nk][nwf] = static_cast<int8_t>(nv);
                                par[j + 1][nk][nwf] = {i, k, wf, sp.e, sp.w};
                            }
                        }
                    }
                }
            }
        }
        if (dp[L][3 - MENU_MIN_D][1] <= cap) {
            vector<pair<string, FullChart>> tiles;
            int ci = L, ck = 3 - MENU_MIN_D, cwf = 1;
            while (ci > 0) {
                const auto& bp = par[ci][ck][cwf];
                tiles.push_back({bp.w, vb.guarded.at({bp.w, bp.e})});
                ci = bp.prev_i; ck = bp.prev_k; cwf = bp.prev_wf;
            }
            std::reverse(tiles.begin(), tiles.end());
            return {site_prefix, tiles};
        }
        site_prefix += letter_w(s[rot]);
    }
    AGY24_REQUIRE(false);
    return {0, {}};
}

bool solve_circle_bool(const VerifiedBank& vb, const string& s, int cap) {
    int L = static_cast<int>(s.size());
    for (int pass = 0; pass < 2; ++pass) {
        for (int rot = 0; rot < L; ++rot) {
            if ((s[rot] == 'M') != (pass == 0)) continue;
            MenuRow r = compute_menu(vb, s.substr(rot) + s.substr(0, rot));
            if (r[3 - MENU_MIN_D][1] <= cap) return true;
        }
    }
    return false;
}

// ============================================================================
// Suite 2: Opposite-Edge Parity Elimination, Pair-Offset Transfer, & Open Seam
// ============================================================================

void verify_suite2_opposite_edges(const VerifiedBank& vb, const vector<string>& g30) {
    // 2A. Algebraic Parity Elimination Lemma across all parity/price residue classes mod 6:
    // Whenever P23, P45 notin E (so V1(P23) <= 0, V1(P45) <= 0, and V1(P) == 3*#A(P) mod 6),
    // if V1(P01) <= 3*(#A(P01) mod 2), then V1(P01) + V1(P23) + V1(P45) <= 3*(#A(sigma) mod 2).
    for (int a01 = 0; a01 < 2; ++a01)
        for (int a23 = 0; a23 < 2; ++a23)
            for (int a45 = 0; a45 < 2; ++a45) {
                int v01_max = 3 * a01;          // <= 0 if even, <= +3 if odd
                int v23_max = a23 ? -3 : 0;     // <= 0 and == 3*a23 (mod 6) => <= -3 when odd!
                int v45_max = a45 ? -3 : 0;
                int parent_cap = 3 * ((a01 + a23 + a45) % 2);
                AGY24_REQUIRE(v01_max + v23_max + v45_max <= parent_cap);
            }

    // 2B. Construct G_30 paired residual graph E_30 and verify all opposite-edge circles in G_30^6:
    vector<int> gf9(30), gap(30);
    for (int i = 0; i < 30; ++i) {
        gf9[i] = f9_id(g30[i]);
        gap[i] = static_cast<int>(std::count(g30[i].begin(), g30[i].end(), 'A')) % 2;
    }
    vector<vector<MenuRow>> pair_m(30, vector<MenuRow>(30));
    vector<vector<uint8_t>> in_E30(30, vector<uint8_t>(30, 0));
    vector<pair<int, int>> e30_all, e30_ge6;
    for (int i = 0; i < 30; ++i) {
        for (int j = 0; j < 30; ++j) {
            pair_m[i][j] = compute_menu(vb, "M" + g30[i] + "M" + g30[j]);
            if (pair_m[i][j][1 - MENU_MIN_D][1] > 0) {
                in_E30[i][j] = 1;
                e30_all.push_back({i, j});
                int cap = 3 * ((gap[i] + gap[j]) % 2);
                if (std::min(pair_m[i][j][1 - MENU_MIN_D][0], pair_m[i][j][1 - MENU_MIN_D][1]) > cap)
                    e30_ge6.push_back({i, j});
            }
        }
    }
    AGY24_REQUIRE(e30_all.size() == 463 && e30_ge6.size() == 178);

    long long opp_tot = 0, opp_closed_tr = 0, opp_open = 0;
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

    for (const auto& e01 : e30_ge6) {
        int y0 = e01.first, y1 = e01.second;
        for (const auto& e34 : e30_ge6) {
            int y3 = e34.first, y4 = e34.second;
            vector<int> vy2, vy5;
            for (int y2 = 0; y2 < 30; ++y2) if (!in_E30[y1][y2] && !in_E30[y2][y3]) vy2.push_back(y2);
            for (int y5 = 0; y5 < 30; ++y5) if (!in_E30[y4][y5] && !in_E30[y5][y0]) vy5.push_back(y5);
            for (int y2 : vy2) {
                for (int y5 : vy5) {
                    int fa = (gf9[y0]/3 + gf9[y1]/3 + gf9[y2]/3 + gf9[y3]/3 + gf9[y4]/3 + gf9[y5]/3) % 3;
                    int fd = (gf9[y0]%3 + gf9[y1]%3 + gf9[y2]%3 + gf9[y3]%3 + gf9[y4]%3 + gf9[y5]%3) % 3;
                    if (fa != 0 || fd != 0) continue;
                    ++opp_tot;
                    int cap = 3 * ((gap[y0] + gap[y1] + gap[y2] + gap[y3] + gap[y4] + gap[y5]) % 2);
                    if (chk3(pair_m[y0][y1], pair_m[y2][y3], pair_m[y4][y5], cap) ||
                        chk3(pair_m[y1][y2], pair_m[y3][y4], pair_m[y5][y0], cap)) {
                        ++opp_closed_tr;
                    } else {
                        string c = "M" + g30[y0] + "M" + g30[y1] + "M" + g30[y2] +
                                   "M" + g30[y3] + "M" + g30[y4] + "M" + g30[y5];
                        AGY24_REQUIRE(solve_circle_bool(vb, c, cap));
                        ++opp_open;
                    }
                }
            }
        }
    }
    AGY24_REQUIRE(opp_tot == 80560 && opp_closed_tr == 71270 && opp_open == 9290);

    std::cout << "[Suite 2 PASS] Opposite-edge parity elimination & pair-offset / open-seam transfer verified:\n"
              << "  - Algebraic parity elimination holds on all 8 parity tuples; E_30 shrinks 463 -> 178 edges\n"
              << "  - All 80,560 parity-surviving opposite-edge G_30^6 cores certified (71,270 closed transfer + 9,290 open seam)\n";
}

// ============================================================================
// Suite 3: 81,010,368-Core Single-Interval Six-Mark Theorem & Raw-Gap Reduction
// ============================================================================

// Linear-time erasure of unmarked F=(0,0) loops and A^6 blocks for a raw gap with <= 1 surviving {B,C}-interval:
pair<string, vector<pair<int, string>>> reduce_single_interval_gap(const string& raw_gap) {
    int n = static_cast<int>(raw_gap.size());
    vector<pair<int, int>> pref_f(n + 1, {0, 0});
    for (int i = 0; i < n; ++i) {
        auto [a, d] = pref_f[i];
        if (raw_gap[i] == 'A') a = (a + 1) % 6;
        else if (raw_gap[i] == 'B') d = (d + 1) % 3;
        else if (raw_gap[i] == 'C') d = (d + 2) % 3;
        else AGY24_REQUIRE(false);
        pref_f[i + 1] = {a, d};
    }

    // Find a subsequence matching A^r X (0 <= r <= 5, X in {"", "B", "BB", "C", "CC"}) whose complement is a disjoint union of F=(0,0) stretches!
    // DP state: (matched_prefix_of_target, f_a, f_d) -> predecessor
    for (int r = 0; r <= 5; ++r) {
        for (string x : {"", "B", "BB", "C", "CC"}) {
            string tgt = string(r, 'A') + x;
            if (fiber_f(tgt) != pref_f[n]) continue;
            int T = static_cast<int>(tgt.size());
            // Check if `tgt` embeds in `raw_gap` at indices p_0 < p_1 < ... < p_{T-1} such that every gap
            // [0, p_0), (p_0, p_1), ..., (p_{T-1}, n) has F = (0, 0)!
            vector<vector<int>> dp(T + 1, vector<int>(n + 1, -2));
            dp[0][0] = -1;
            for (int t = 0; t <= T; ++t) {
                // Propagate zero-fiber jumps i -> j (pref_f[i] == pref_f[j]):
                map<pair<int, int>, int> first_seen;
                for (int i = 0; i <= n; ++i) {
                    if (dp[t][i] != -2 && !first_seen.count(pref_f[i])) first_seen[pref_f[i]] = i;
                    else if (dp[t][i] == -2 && first_seen.count(pref_f[i])) dp[t][i] = first_seen[pref_f[i]];
                }
                if (t < T) {
                    for (int i = 0; i < n; ++i)
                        if (dp[t][i] != -2 && raw_gap[i] == tgt[t] && dp[t + 1][i + 1] == -2)
                            dp[t + 1][i + 1] = i; // kept raw_gap[i]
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
                        AGY24_REQUIRE(pi >= 0 && pi < ci && pref_f[pi] == pref_f[ci]);
                        ci = pi;
                    }
                }
                std::reverse(kept_pos.begin(), kept_pos.end());
                AGY24_REQUIRE(static_cast<int>(kept_pos.size()) == T);
                vector<pair<int, string>> erasures;
                int prev = 0;
                for (int t = 0; t < T; ++t) {
                    if (kept_pos[t] > prev) {
                        string er = raw_gap.substr(prev, kept_pos[t] - prev);
                        AGY24_REQUIRE(fiber_f(er) == std::make_pair(0, 0));
                        erasures.push_back({t, er});
                    }
                    prev = kept_pos[t] + 1;
                }
                if (prev < n) {
                    string er = raw_gap.substr(prev, n - prev);
                    AGY24_REQUIRE(fiber_f(er) == std::make_pair(0, 0));
                    erasures.push_back({T, er});
                }
                return {tgt, erasures};
            }
        }
    }
    AGY24_REQUIRE(false);
    return {"", {}};
}

void verify_suite3_81M_single_interval(const VerifiedBank& vb, const vector<string>& g30) {
    vector<int> gf9(30), gap(30);
    for (int i = 0; i < 30; ++i) {
        gf9[i] = f9_id(g30[i]);
        gap[i] = static_cast<int>(std::count(g30[i].begin(), g30[i].end(), 'A')) % 2;
    }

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

    vector<string> half_s(27000);
    vector<vector<LState>> left_st(27000);
    vector<int> grp_ids[18];
    vector<int> pos_in_grp(27000);
    set<int> act_u;
    for (int i = 0; i < 30; ++i) {
        auto s1 = step_str({{0, 0, 0, 0}}, "M" + g30[i]);
        for (int j = 0; j < 30; ++j) {
            auto s2 = step_str(s1, "M" + g30[j]);
            for (int k = 0; k < 30; ++k) {
                int id = (i * 30 + j) * 30 + k;
                half_s[id] = "M" + g30[i] + "M" + g30[j] + "M" + g30[k];
                left_st[id] = step_str(s2, "M" + g30[k]);
                for (const auto& st : left_st[id]) act_u.insert(st.u);
                int f = 3 * ((gf9[i]/3 + gf9[j]/3 + gf9[k]/3) % 3) + ((gf9[i]%3 + gf9[j]%3 + gf9[k]%3) % 3);
                int ap = (gap[i] + gap[j] + gap[k]) % 2;
                int grp = 2 * f + ap;
                pos_in_grp[id] = static_cast<int>(grp_ids[grp].size());
                grp_ids[grp].push_back(id);
            }
        }
    }

    vector<int> u_list(act_u.begin(), act_u.end());
    vector<int> u_dense(vb.nodes.size(), -1);
    for (size_t i = 0; i < u_list.size(); ++i) u_dense[u_list[i]] = static_cast<int>(i);
    int NU = static_cast<int>(u_list.size());
    AGY24_REQUIRE(NU == 323);

    // Precompute outgoing suffix completions `rem_specs[suf]` from all active non-root Trie states `u_st != 0`:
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

    int NST = NU * 22 * 2 * 12;
    auto st_idx = [](int uid, int de, int wf, int pidx) {
        return ((uid * 22 + (de + 9)) * 2 + wf) * 12 + pidx;
    };
    constexpr int NW = 25;
    using Mask = array<uint64_t, NW>;
    Mask zero_m{};
    vector<vector<Mask>> win_m(36, vector<Mask>(NST, zero_m));

    for (int rgrp = 0; rgrp < 18; ++rgrp) {
        int apR = rgrp % 2;
        const auto& rids = grp_ids[rgrp];
        for (size_t ri = 0; ri < rids.size(); ++ri) {
            int rid = rids[ri];
            const string& rs = half_s[rid];
            int R = static_cast<int>(rs.size());
            struct Tail { int d, f, v; };
            vector<vector<Tail>> sp_tail(R + 1);
            sp_tail[R].push_back({0, 0, 0});
            for (int p = R - 1; p >= 0; --p) {
                int best_p[24][2];
                for (int d = 0; d < 24; ++d) best_p[d][0] = best_p[d][1] = INF;
                int u = 0;
                for (int q = p; q < R; ++q) {
                    u = vb.nodes[u].nxt[ch_id(rs[q])];
                    if (u == -1) break;
                    if (vb.nodes[u].specs.empty() || sp_tail[q + 1].empty()) continue;
                    for (const auto& sp : vb.nodes[u].specs)
                        for (const auto& tl : sp_tail[q + 1]) {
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
                        if (best_p[d][f] < INF) sp_tail[p].push_back({d - 10, f, best_p[d][f]});
            }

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
                    auto& wm = win_m[2 * rgrp + apL];
                    if (r_f == 1) {
                        wm[st_idx(uid, de_l, 0, pidx)][w_i] |= bit;
                        wm[st_idx(uid, de_l, 1, pidx)][w_i] |= bit;
                    } else {
                        wm[st_idx(uid, de_l, 1, pidx)][w_i] |= bit;
                    }
                }
            };

            if (u_dense[0] != -1)
                for (const auto& tl : sp_tail[0]) rec(u_dense[0], tl.d, tl.f, tl.v);

            int lim_q = std::min(R, max_rem_len);
            for (int q = 0; q < lim_q; ++q) {
                if (sp_tail[q + 1].empty()) continue;
                auto it = rem_specs.find(rs.substr(0, q + 1));
                if (it == rem_specs.end()) continue;
                for (const auto& rsp : it->second) {
                    for (const auto& tl : sp_tail[q + 1]) {
                        int nd = tl.d + rsp.de;
                        if (nd >= -10 && nd <= 13) {
                            int nv = std::max(-15, rsp.pr + tl.v);
                            if (nv <= 18) rec(rsp.uid, nd, tl.f | rsp.wide, nv);
                        }
                    }
                }
            }
        }
        for (int apL = 0; apL < 2; ++apL) {
            auto& wm = win_m[2 * rgrp + apL];
            for (int uid = 0; uid < NU; ++uid)
                for (int de = -9; de <= 12; ++de)
                    for (int wf = 0; wf < 2; ++wf)
                        for (int p = 10; p >= 0; --p) {
                            int dst = st_idx(uid, de, wf, p), src = st_idx(uid, de, wf, p + 1);
                            for (int w = 0; w < NW; ++w) wm[dst][w] |= wm[src][w];
                        }
        }
    }

    vector<array<Mask, 2>> left_win(27000, {zero_m, zero_m});
    long long pass_seam0 = 0;
    vector<pair<int, int>> miss_seam0;
    for (int lgrp = 0; lgrp < 18; ++lgrp) {
        int fL = lgrp / 2, apL = lgrp % 2;
        int fR = 3 * ((3 - fL / 3) % 3) + ((3 - fL % 3) % 3);
        for (int apR = 0; apR < 2; ++apR) {
            int rgrp = 2 * fR + apR;
            int NR = static_cast<int>(grp_ids[rgrp].size());
            const auto& wm = win_m[2 * rgrp + apL];
            for (int lid : grp_ids[lgrp]) {
                Mask m = zero_m;
                for (const auto& st : left_st[lid]) {
                    int pidx = (st.pr + 15) / 3;
                    const auto& sm = wm[st_idx(u_dense[st.u], st.de, st.wf, pidx)];
                    for (int w = 0; w < NW; ++w) m[w] |= sm[w];
                }
                left_win[lid][apR] = m;
                int cnt = 0;
                for (int w = 0; w * 64 < NR; ++w) {
                    uint64_t valid = (w * 64 + 64 <= NR) ? ~0ULL : ((1ULL << (NR - w * 64)) - 1ULL);
                    uint64_t ok_bits = m[w] & valid;
                    cnt += __builtin_popcountll(ok_bits);
                    uint64_t bad = (~m[w]) & valid;
                    while (bad) {
                        int b = __builtin_ctzll(bad);
                        miss_seam0.push_back({lid, grp_ids[rgrp][w * 64 + b]});
                        bad &= bad - 1;
                    }
                }
                pass_seam0 += cnt;
            }
        }
    }

    long long pass_mark_rot = 0, pass_intragap = 0;
    for (const auto& pr : miss_seam0) {
        int lid = pr.first, rid = pr.second;
        int g[6] = {lid / 900, (lid / 30) % 30, lid % 30, rid / 900, (rid / 30) % 30, rid % 30};
        bool rot_ok = false;
        for (int s = 1; s < 6; ++s) {
            int nl = (g[s] * 30 + g[(s + 1) % 6]) * 30 + g[(s + 2) % 6];
            int nr = (g[(s + 3) * 1 % 6] * 30 + g[(s + 4) % 6]) * 30 + g[(s + 5) % 6];
            int apR = (gap[g[(s + 3) % 6]] + gap[g[(s + 4) % 6]] + gap[g[(s + 5) % 6]]) % 2;
            int rpos = pos_in_grp[nr];
            if ((left_win[nl][apR][rpos >> 6] >> (rpos & 63)) & 1ULL) { rot_ok = true; break; }
        }
        if (rot_ok) ++pass_mark_rot;
        else {
            int cap = 3 * ((gap[g[0]] + gap[g[1]] + gap[g[2]] + gap[g[3]] + gap[g[4]] + gap[g[5]]) % 2);
            string c = "M" + g30[g[0]] + "M" + g30[g[1]] + "M" + g30[g[2]] +
                       "M" + g30[g[3]] + "M" + g30[g[4]] + "M" + g30[g[5]];
            AGY24_REQUIRE(solve_circle_bool(vb, c, cap));
            ++pass_intragap;
        }
    }
    AGY24_REQUIRE(pass_seam0 == 80169764 && pass_mark_rot == 839823 && pass_intragap == 781);
    AGY24_REQUIRE(pass_seam0 + pass_mark_rot + pass_intragap == 81010368);

    // Verify raw-gap neutral erasure & exact splice reconstruction on multi-loop test gaps:
    auto check_raw_red = [](const string& raw, const string& exp_red) {
        auto [red, ers] = reduce_single_interval_gap(raw);
        AGY24_REQUIRE(red == exp_red && fiber_f(red) == fiber_f(raw));
        map<int, string> by_cut;
        for (const auto& kv : ers) {
            AGY24_REQUIRE(fiber_f(kv.second) == std::make_pair(0, 0));
            by_cut[kv.first] += kv.second;
        }
        string rec;
        for (int i = 0; i <= static_cast<int>(red.size()); ++i) {
            if (by_cut.count(i)) rec += by_cut[i];
            if (i < static_cast<int>(red.size())) rec.push_back(red[i]);
        }
        AGY24_REQUIRE(rec == raw);
    };
    check_raw_red("BCAAAAAABACABBBB", "AAB");
    check_raw_red("AAAAABACAAAACCCCC", "AAAACC");

    std::cout << "[Suite 3 PASS] Exhaustive 81,010,368-core single-interval six-mark theorem verified:\n"
              << "  - Seam 0 open-seam bitset: 80,169,764 | Mark-origin rotation: 839,823 | Intra-gap origin: 781\n"
              << "  - Total certified: 81,010,368 / 81,010,368 (0 failures), plus raw F=(0,0) gap reduction\n";
}

// ============================================================================
// Suite 4: Exhaustive 873,600-Core Separated Weak Odd-Factor Theorem
// ============================================================================

void verify_suite4_separated_weak_factors(const VerifiedBank& vb, const vector<string>& g30) {
    vector<string> w10, g30_nonh;
    for (const string& g : g30) if (f9_id(g) != 0) g30_nonh.push_back(g);
    {
        string s = "AAABC";
        std::sort(s.begin(), s.end());
        do {
            int ib = static_cast<int>(s.find('B')), ic = static_cast<int>(s.find('C'));
            int t = std::abs(ib - ic) - 1;
            if (t == 1 || t == 2) w10.push_back(s);
        } while (std::next_permutation(s.begin(), s.end()));
    }
    AGY24_REQUIRE(w10.size() == 10 && g30_nonh.size() == 28);

    using Prof = array<int8_t, 13>;
    map<Prof, vector<string>> bw[7][9];
    for (int m1 = 0; m1 <= 6; ++m1) {
        for (int m2 = 0; m1 + m2 <= 6; ++m2) {
            int ms = m1 + m2;
            for (const string& w : w10) {
                for (const string& u : g30_nonh) {
                    string h = string(m1, 'M') + w + string(m2, 'M') + u;
                    MenuRow r = compute_menu(vb, h);
                    Prof pf;
                    for (int d = -1; d <= 4; ++d) {
                        pf[(d + 1) * 2] = r[d - MENU_MIN_D][0];
                        pf[(d + 1) * 2 + 1] = r[d - MENU_MIN_D][1];
                    }
                    pf[12] = static_cast<int8_t>((3 + std::count(u.begin(), u.end(), 'A')) % 2);
                    bw[ms][f9_id(u)][pf].push_back(h);
                }
            }
        }
    }

    long long wk_closed = 0, wk_open = 0;
    for (int ms = 0; ms <= 6; ++ms) {
        int nms = 6 - ms;
        for (int f = 1; f < 9; ++f) {
            int nf = 3 * ((3 - f / 3) % 3) + ((3 - f % 3) % 3);
            for (const auto& kvL : bw[ms][f]) {
                const Prof& pfL = kvL.first;
                const vector<string>& vL = kvL.second;
                for (const auto& kvR : bw[nms][nf]) {
                    const Prof& pfR = kvR.first;
                    const vector<string>& vR = kvR.second;
                    int cap = 3 * ((pfL[12] + pfR[12]) % 2);
                    bool ok = false;
                    for (int dL = -1; dL <= 4 && !ok; ++dL) {
                        int dR = 3 - dL;
                        for (int wL = 0; wL < 2 && !ok; ++wL)
                            for (int wR = 0; wR < 2 && !ok; ++wR) {
                                if ((wL | wR) == 0) continue;
                                int cL = pfL[(dL + 1) * 2 + wL], cR = pfR[(dR + 1) * 2 + wR];
                                if (cL < INF && cR < INF && cL + cR <= cap) ok = true;
                            }
                    }
                    if (ok) {
                        wk_closed += static_cast<long long>(vL.size()) * static_cast<long long>(vR.size());
                    } else {
                        for (const string& sL : vL)
                            for (const string& sR : vR) {
                                AGY24_REQUIRE(solve_circle_bool(vb, sL + sR, cap));
                                ++wk_open;
                            }
                    }
                }
            }
        }
    }
    AGY24_REQUIRE(wk_closed == 790648 && wk_open == 82952 && wk_closed + wk_open == 873600);

    std::cout << "[Suite 4 PASS] Exhaustive 873,600-core separated weak odd-factor theorem verified:\n"
              << "  - 10 weak AAABC factors x 10 weak AAABC factors x 104 non-H G_30 pairs x 84 mark placements\n"
              << "  - Closed half-seams: 790,648 | Open/rotated mark seams: 82,952 | Total: 873,600 / 873,600\n";
}

// ============================================================================
// Suite 5: End-to-End Physical S_N Lifting Replays Across All Structural Regimes
// ============================================================================

Chart191 build_neutral_loop_chart(const VerifiedBank& vb, const string& z) {
    AGY24_REQUIRE(fiber_f(z) == std::make_pair(0, 0));
    if (z.empty()) return {{}, 0, {}, {}};
    int qz = word_q(z);
    if (vb.unmarked_lift.count({z, qz})) return vb.unmarked_lift.at({z, qz});
    // Factor z greedily into verified F=(0,0) chunks in unmarked_lift:
    int L = static_cast<int>(z.size());
    for (int p = 1; p < L; ++p) {
        string a = z.substr(0, p), b = z.substr(p);
        if (fiber_f(a) == std::make_pair(0, 0) && vb.unmarked_lift.count({a, word_q(a)})) {
            auto ca = vb.unmarked_lift.at({a, word_q(a)});
            auto cb = build_neutral_loop_chart(vb, b);
            auto jt = join_two(ca, cb);
            AGY24_REQUIRE(verify_chart_191(jt) <= 0);
            return jt;
        }
    }
    AGY24_REQUIRE(false);
    return {};
}

void verify_lifted_physical_board(const VerifiedBank& vb, const string& core,
                                  const vector<pair<int, string>>& neutral_ins) {
    auto [fa, fd] = fiber_f(core);
    AGY24_REQUIRE((fa == 0 || fa == 3) && fd == 0);
    AGY24_REQUIRE(std::count(core.begin(), core.end(), 'M') == 6);
    int na_core = static_cast<int>(std::count(core.begin(), core.end(), 'A'));
    int cap = 3 * (na_core % 2); // F=(0,0) insertions have #A == 0 (mod 6), preserving #A mod 2!

    auto [rot_sites_core, tiles_spec] = reconstruct_circle_partition(vb, core, cap);
    int L = static_cast<int>(core.size());

    // Build raw string by inserting `neutral_ins` before letter index `cut_letter_idx` in [0..L-1]:
    map<int, string> ins_by_letter;
    for (const auto& kv : neutral_ins) {
        AGY24_REQUIRE(0 <= kv.first && kv.first < L);
        AGY24_REQUIRE(fiber_f(kv.second) == std::make_pair(0, 0));
        ins_by_letter[kv.first] += kv.second;
    }

    // Find which rotation index `rot_let` gave `rot_sites_core`:
    int rot_let = 0, acc_s = 0;
    while (rot_let < L && acc_s != rot_sites_core) { acc_s += letter_w(core[rot_let]); ++rot_let; }
    AGY24_REQUIRE(acc_s == rot_sites_core);

    // Build lifted tiles via simultaneous multi-cut insertion (121) and raw rotated string `raw_rot`:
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
    AGY24_REQUIRE(cur_let == L);

    int N = word_w(raw_rot);
    int b = word_q(raw_rot) + 3;
    AGY24_REQUIRE(b % 3 == 0 && (N - b) % 3 == 0);
    auto moves = compose_circle_191(N, b, lifted_tiles);
    auto sig_raw = perm_word(raw_rot);
    vector<int> board(N);
    for (int i = 0; i < N; ++i) board[i] = mod_pos(sig_raw[i] + b, N);
    auto sorted = apply_circ(board, moves);
    for (int i = 0; i < N; ++i) AGY24_REQUIRE(sorted[i] == i);

    int J = static_cast<int>(moves.size());
    int charge = 3 * J - b * (N - b);
    int raw_na = static_cast<int>(std::count(raw_rot.begin(), raw_rot.end(), 'A'));
    AGY24_REQUIRE(raw_na % 2 == na_core % 2);
    AGY24_REQUIRE(charge <= cap);
    AGY24_REQUIRE(J <= cap_b_n(N));
}

void verify_suite5_physical_replays(const VerifiedBank& vb) {
    struct Case { string core; vector<pair<int, string>> ins; };
    const vector<Case> cases = {
        // 1. Opposite-edge closed pair-offset transfer (MMB @ d=0, MMC @ d=2):
        {"MMBMAABMMCMAAAABB", {{0, "BBB"}, {4, "AAAAABAC"}, {9, "BCBC"}}},
        // 2. Opposite-edge (1108)-obstructed MAM / MMA / MAMA / MBM resolved by cross-mark seam:
        {"MAMMABMMAMAAABB", {{1, "BBCC"}, {5, "AAAAAA"}, {10, "BBBCCC"}}},
        {"MAMAMBMAMAMAABB", {{0, "AAAAABAC"}, {6, "BC"}, {11, "CB"}}},
        {"MBMMAABMCMMAAAABB", {{2, "AAAAABACBBB"}, {8, "BBCC"}}},
        // 3. Adjacent-edge (1108)-obstructed 3-gap paths (MAMAM, MMAAM, MAAMM) + complementary 3 gaps:
        {"MAMAMMABMACMAA", {{0, "BBB"}, {3, "BCBC"}, {7, "AAAAABAC"}, {12, "AAAAAA"}}},
        {"MMAAMMBBMABMAAA", {{2, "AAAAABAC"}, {6, "CCC"}, {10, "BC"}}},
        {"MAAMMMABMACMAA", {{1, "BBCC"}, {5, "AAAAAA"}, {9, "AAAAABAC"}}},
        // 4. Hard extremal G_30^6 orbits (MBMCMBBMCMBMB, (MAAMB)^3, MBMAMBMBMAAAAMA, MAMAAMCCMABMAAMCC):
        {"MBMCMBBMCMBMB", {{1, "BBB"}, {5, "BBCC"}, {10, "AAAAABAC"}}},
        {"MAAMBMAAMBMAAMB", {{0, "AAAAAA"}, {5, "AAAAABAC"}, {10, "BBCC"}}},
        {"MBMAMBMBMAAAAMA", {{2, "BBB"}, {8, "AAAAABAC"}, {13, "BCBC"}}},
        {"MAMAAMCCMABMAAMCC", {{0, "BC"}, {6, "AAAAABAC"}, {12, "BBB"}}},
        // 5. Separated weak AAABC odd factors (W1, W2 in W_10 from W=BAACABACACAAB, V_min(W_i,6)=+3):
        {"MBAACAMMBMACABAMMBB", {{1, "BBB"}, {7, "AAAAABAC"}, {11, "BBCC"}}},
        {"MABACAMABMACAABMMMAAAAABB", {{0, "AAAAAA"}, {6, "BCBC"}, {13, "AAAAABAC"}}},
        {"MMBACAAMAAACMMCAABAMAAAB", {{2, "BBBCCC"}, {9, "AAAAABAC"}, {17, "BC"}}},
        {"AABACMMMBBAACABMMMB", {{4, "AAAAABACAAAAAA"}, {11, "BBCC"}, {16, "CB"}}},
        // 6. Odd-#A parent instances (allowance = +3) verifying strict parent parity budget:
        {"MAMAMMBMCMA", {{0, "AAAAABAC"}, {8, "BBB"}}},
        {"MBAACAMMABMACABAMMAABB", {{3, "BBCC"}, {10, "AAAAABAC"}}},
    };

    int total_replayed = 0, max_sites = 0;
    for (const auto& tc : cases) {
        verify_lifted_physical_board(vb, tc.core, tc.ins);
        ++total_replayed;
        // Also replay un-inflated core directly:
        verify_lifted_physical_board(vb, tc.core, {});
        ++total_replayed;
        int sz = word_w(tc.core);
        for (const auto& kv : tc.ins) sz += word_w(kv.second);
        max_sites = std::max(max_sites, sz);
    }

    // Also test paired strong + weak odd-factor insertion (AABCA @ -3 + ABACA @ +3 = 0) at protected cuts:
    {
        string core = "MAMAMBMAMAMAABB";
        auto [rot_s, tiles_sp] = reconstruct_circle_partition(vb, core, 0);
        (void)rot_s;
        Chart191 strong_odd = vb.unmarked_lift.at({"AABCA", 6});
        Chart191 weak_odd = vb.unmarked_lift.at({"ABACA", 6});
        AGY24_REQUIRE(verify_chart_191(strong_odd) == -3 && verify_chart_191(weak_odd) == 3);
        vector<Chart191> lifted;
        string raw;
        for (size_t ti = 0; ti < tiles_sp.size(); ++ti) {
            const string& tw = tiles_sp[ti].first;
            const FullChart& fc = tiles_sp[ti].second;
            if (ti == 0) {
                raw += "AABCA" + tw;
                lifted.push_back(strong_odd);
                lifted.push_back(fc.ch);
            } else if (ti == 1) {
                raw += "ABACA" + tw;
                lifted.push_back(weak_odd);
                lifted.push_back(fc.ch);
            } else {
                raw += tw;
                lifted.push_back(fc.ch);
            }
        }
        int N = word_w(raw), b = word_q(raw) + 3;
        auto moves = compose_circle_191(N, b, lifted);
        auto sig = perm_word(raw);
        vector<int> brd(N);
        for (int i = 0; i < N; ++i) brd[i] = mod_pos(sig[i] + b, N);
        auto out = apply_circ(brd, moves);
        for (int i = 0; i < N; ++i) AGY24_REQUIRE(out[i] == i);
        AGY24_REQUIRE(3 * static_cast<int>(moves.size()) - b * (N - b) <= 0);
        AGY24_REQUIRE(static_cast<int>(moves.size()) <= cap_b_n(N));
        ++total_replayed;
        max_sites = std::max(max_sites, N);
    }

    std::cout << "[Suite 5 PASS] " << total_replayed << " end-to-end physical S_N boards (up to N="
              << max_sites << ") sorted within B_N & parent allowance.\n";
}

} // namespace

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::cout << "=== AGY-24 Standalone C++17 Verifier ===\n";
    VerifiedBank vb = build_verified_bank();
    std::cout << "[Seed Bank PASS] 277 canonical dihedral_4 seeds -> " << vb.guarded.size()
              << " verified boundary-protected (191) charts.\n";

    vector<string> g30;
    for (int r = 0; r <= 5; ++r)
        for (string x : {"", "B", "BB", "C", "CC"})
            g30.push_back(string(r, 'A') + x);

    verify_suite1_1108_obstructions(vb);
    verify_suite2_opposite_edges(vb, g30);
    verify_suite3_81M_single_interval(vb, g30);
    verify_suite4_separated_weak_factors(vb, g30);
    verify_suite5_physical_replays(vb);

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "=== ALL 5 AGY-24 SUITES PASSED CLEANLY in " << sec << "s ===\n";
    return 0;
}
