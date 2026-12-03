// Standalone C++17 verifier for AGY-22: Three-Swap, Six-Mark Residue Transfer.
//
// Theorem (Three-Swap, Six-Mark Nonzero Residue Circuits & Even-Neutral Substitutions):
//   Let sigma be any circular word formed from three distinguished swaps A = 10
//   and six marks M = 0 in any of the 10 circular arrangements of {A}^3 {M}^6,
//   separated by nine unmarked pure-triple gaps G_0, ..., G_8 in {B, C}^* with
//   equal total counts #B(sigma) = #C(sigma) across the circle (and more generally,
//   any reduced pure-triple gaps g_i in {eps, B, BB, C, CC} with
//   sum_{i=0}^8 (#B(g_i) - #C(g_i)) === 0 (mod 3), decorated at every letter
//   boundary of the reduced core by arbitrary even-neutral unmarked words Z in {A,B,C}^*
//   satisfying F(Z) = (#A(Z) mod 6, (#B(Z) - #C(Z)) mod 3) = (0, 0)).
//   Let N = w(sigma) and b = q(sigma) + 3. Then
//       d_4(R_b sigma) <= B_N,    with physical charge  3*J - b*(N - b) <= +3.
//   In particular, when #B(sigma) = #C(sigma), b = N / 2 and 3*B_N - b*(N - b) = +3,
//   proving the sharp central upper bound J <= B_N while retaining the original
//   parent's +3 allowance across imbalanced reduced cores.
//
// Verification Suites:
//   [Suite 1] Equation (1100) Reduced-Endpoint Criterion & Unconditional All-Chart
//             Single-Letter Transfer Obstructions (BM, BMC, BMCM, BA, BAM)
//   [Suite 2] Pure-Triple 3-State Gap Reduction, Even-Neutral Extension &
//             Original Parent Allowance Invariance
//   [Suite 3] Mirror-Closed 159-Orbit (318-Chart) Cut-Protected Residue-Transfer
//             Bank (288 Reduced + 30 Non-Reduced, Width <= 13, All Boundaries Protected)
//   [Suite 4] Complete Residue-Circuit Verification Across All 10 {A}^3 {M}^6
//             Circular Necklaces (6,510,410 / 6,510,410 Reduced Cores = 100%)
//   [Suite 5] Simultaneous Multi-Cut Neutral Reinsertion (insert_many_191) &
//             End-to-End Physical S_N Wrapped 4-Cycle Board Replays
//
// Compile:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_three_swap_residue_transfer.cpp -o verify_three_swap_residue_transfer

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace agy22 {

using std::array;
using std::cout;
using std::istringstream;
using std::map;
using std::max;
using std::min;
using std::pair;
using std::queue;
using std::set;
using std::string;
using std::to_string;
using std::tuple;
using std::unordered_map;
using std::vector;

#define AGY22_REQUIRE(cond)                                                                      \
    do {                                                                                         \
        if (!(cond)) {                                                                           \
            std::cerr << "AGY22_REQUIRE failed at line " << __LINE__ << ": " << #cond << "\n";   \
            std::exit(1);                                                                        \
        }                                                                                        \
    } while (0)

inline int mod_pos(int a, int m) {
    int r = a % m;
    return r < 0 ? r + m : r;
}

inline int floor_div(int a, int b) {
    int q = a / b, r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) --q;
    return q;
}

inline int b_cap(int n) { return (n * n + 15) / 12; }

inline int letter_w(char c) {
    switch (c) {
        case 'A': return 2;
        case 'B':
        case 'C': return 3;
        case 'M': return 1;
        default: AGY22_REQUIRE(false); return 0;
    }
}

inline int letter_q(char c) {
    switch (c) {
        case 'A': return 1;
        case 'B': return 2;
        case 'C': return 1;
        case 'M': return 0;
        default: AGY22_REQUIRE(false); return 0;
    }
}

inline int ch_id(char c) {
    switch (c) {
        case 'A': return 0;
        case 'B': return 1;
        case 'C': return 2;
        case 'M': return 3;
        default: AGY22_REQUIRE(false); return 0;
    }
}

vector<int> perm_word(const string& w) {
    vector<int> p;
    for (char c : w) {
        int s = static_cast<int>(p.size());
        if (c == 'A') {
            p.push_back(s + 1);
            p.push_back(s);
        } else if (c == 'B') {
            p.push_back(s + 1);
            p.push_back(s + 2);
            p.push_back(s);
        } else if (c == 'C') {
            p.push_back(s + 2);
            p.push_back(s);
            p.push_back(s + 1);
        } else if (c == 'M') {
            p.push_back(s);
        } else {
            AGY22_REQUIRE(false);
        }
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
    AGY22_REQUIRE(0 <= s && s + 4 <= n);
    if (mv > 0) {
        int t = p[s];
        p[s] = p[s + 1];
        p[s + 1] = p[s + 2];
        p[s + 2] = p[s + 3];
        p[s + 3] = t;
    } else {
        int t = p[s + 3];
        p[s + 3] = p[s + 2];
        p[s + 2] = p[s + 1];
        p[s + 1] = p[s];
        p[s] = t;
    }
}

inline void rot_circ_inplace(vector<int>& p, int mv) {
    int n = static_cast<int>(p.size());
    int s = mod_pos(std::abs(mv) - 1, n);
    int i0 = s, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
    if (mv > 0) {
        int t = p[i0];
        p[i0] = p[i1];
        p[i1] = p[i2];
        p[i2] = p[i3];
        p[i3] = t;
    } else {
        int t = p[i3];
        p[i3] = p[i2];
        p[i2] = p[i1];
        p[i1] = p[i0];
        p[i0] = t;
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

int inv_count(const vector<int>& p) {
    int c = 0, n = static_cast<int>(p.size());
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (p[i] > p[j]) ++c;
    return c;
}

// ============================================================================
// Two-Part (191) Charts, Simultaneous Multi-Cut Insertion (121), & (1091)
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
    AGY22_REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    for (int mv : ch.front) {
        AGY22_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        AGY22_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) AGY22_REQUIRE(q[i] == i);
    for (int dc : req_cuts) AGY22_REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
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
        AGY22_REQUIRE(false);
    }
    return out;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    bool c1 = (n - left.e == 0) || (right.e == 0) || ((n - left.e) % 3 == 0) || (right.e % 3 == 0);
    bool c2 = (h - right.e == 0) || (left.e == 0) || ((h - right.e) % 3 == 0) || (left.e % 3 == 0);
    AGY22_REQUIRE(c1 && c2);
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
            return tuple<int, int, int>(-cuts[a], packets[a].second, a) <
                   tuple<int, int, int>(-cuts[b], packets[b].second, b);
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
    int a[4];
    for (int k = 0; k < 4; ++k) {
        int j = i + k;
        a[k] = w[j % n] + (j / n) * n;
    }
    int res[4];
    if (mv > 0) {
        res[0] = a[1]; res[1] = a[2]; res[2] = a[3]; res[3] = a[0];
    } else {
        res[0] = a[3]; res[1] = a[0]; res[2] = a[1]; res[3] = a[2];
    }
    for (int k = 0; k < 4; ++k) {
        int j = i + k;
        w[j % n] = res[k] - (j / n) * n;
    }
}

vector<int> stage_one_interval(
    int n, const vector<pair<int, int>>& packets, const vector<int>& before, const vector<int>& after, int mv = 0) {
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
        if (mv != 0 && k < 4) {
            if (mv > 0) tgt += (k == 0 ? 3 : -1);
            else        tgt += (k == 3 ? -3 : 1);
        }
        assign(old_src[i], old_dst[mod_pos(tgt, n)] + floor_div(tgt, n) * size, 1);
    }
    for (size_t j = 0; j < p_src.size(); ++j) assign(p_src[j], p_dst[j], 3);

    vector<int> res;
    auto emit = [&](int at, int sign) {
        int letter = sign * (mod_pos(at, size) + 1);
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
            for (int i = 0; i < size; ++i) AGY22_REQUIRE(w[i] == i);
            return res;
        }
    }
}

// Simultaneous multi-cut packet insertion (Equation (121), matching Codex's insert_many)
Chart191 insert_many_191(const Chart191& tile, vector<pair<int, Chart191>> intervals) {
    std::sort(intervals.begin(), intervals.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
    });
    vector<pair<int, Chart191>> non_empty;
    for (auto& kv : intervals) {
        if (!kv.second.sig.empty()) non_empty.push_back(std::move(kv));
    }
    if (non_empty.empty()) return tile;

    int n = static_cast<int>(tile.sig.size());
    int b = tile.e;
    struct Piece {
        int d;
        int at;
        Chart191 ch;
    };
    vector<Piece> pieces;
    vector<pair<int, int>> packets;
    int extra = 0, added_left = 0, inside_area = 0, inside_len = 0;
    for (const auto& [d, inner] : non_empty) {
        int h = static_cast<int>(inner.sig.size());
        AGY22_REQUIRE(0 <= d && d < n);
        AGY22_REQUIRE(pieces.empty() || pieces.back().d < d);
        AGY22_REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && 0 <= inner.e && inner.e <= h);
        AGY22_REQUIRE(is_common_cut_191(n, b, tile.front, tile.back, d));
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
    for (const auto& [d, sgn] : packets) {
        signs.push_back(sgn);
        cuts.push_back(d);
        goals.push_back(d + (sgn > 0 ? b : b - n));
    }

    auto advance = [&](const vector<int>& word) {
        vector<int> out;
        for (int m : word) {
            vector<int> ends(cuts.size()), outside(cuts.size());
            for (size_t j = 0; j < cuts.size(); ++j) {
                ends[j] = step_cut(n, cuts[j], signs[j], m);
                AGY22_REQUIRE(signs[j] * (goals[j] - ends[j]) >= 0);
                outside[j] = (signs[j] * m > 0) ? ends[j] : cuts[j];
            }
            if (cuts != outside) {
                auto st = stage_one_interval(n, packets, cuts, outside);
                out.insert(out.end(), st.begin(), st.end());
            }
            auto st2 = stage_one_interval(n, packets, outside, ends, m);
            out.insert(out.end(), st2.begin(), st2.end());
            cuts = ends;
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
    for (size_t j = 0; j < cuts.size(); ++j) mid[j] = (signs[j] > 0) ? max(cuts[j], b) : min(cuts[j], b);
    if (mid != cuts) {
        auto st = stage_one_interval(n, packets, cuts, mid);
        first.insert(first.end(), st.begin(), st.end());
        cuts = mid;
    }

    auto second = advance(shift_word(n, b, tile.back));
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
    AGY22_REQUIRE(static_cast<int>(first.size() + second.size()) ==
                  static_cast<int>(tile.front.size() + tile.back.size()) + inside_len + cross_area / 3);
    Chart191 res{embedded, offset, first, second};
    verify_chart_191(res);
    return res;
}

struct Atom1069 {
    int start_pos = 0;
    int width = 0;
    int travel_d = 0;
};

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
        AGY22_REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        AGY22_REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
    }
    vector<int> word;
    while (true) {
        bool any_left = false;
        for (int d : rem_d)
            if (d > 0) any_left = true;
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
        AGY22_REQUIRE(prog);
    }
    return word;
}

vector<int> compose_circle_191(int n, int b, const vector<Chart191>& tiles) {
    AGY22_REQUIRE(!tiles.empty());
    if (tiles.size() == 1) {
        const auto& c = tiles[0];
        AGY22_REQUIRE(static_cast<int>(c.sig.size()) == n && c.e == b);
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
        auto sh_b = shift_word(n, (off + b) % n, c.back);
        V_all.insert(V_all.end(), sh_b.begin(), sh_b.end());
        off += nt;
    }
    AGY22_REQUIRE(off == n);
    auto mid = schedule_1069(n, atoms);
    vector<int> res = std::move(U_all);
    res.insert(res.end(), mid.begin(), mid.end());
    res.insert(res.end(), V_all.begin(), V_all.end());
    return res;
}

// ============================================================================
// Canonical 159 Mirror-Orbit Seeds -> Exact 318-Chart Irreducible Bank
// ============================================================================

struct CoreChart {
    string w;
    int n = 0;
    int qw = 0;
    int e = 0;
    int de = 0;
    int price = 0;
    Chart191 tile;
};

static const char* const kOrbit159Seeds[] = {
    "AAAB 3 3 1 -4 1 -4 6 -4 3",
    "AAAC 6 4 -3 4 -6 4 -1 4 -1",
    "AAAM 4 0 3 -1 2 -4 2",
    "AAAMB 4 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMC 6 1 4 2 -1 5 4 -1 -6 4 -7",
    "AAB 3 3 3 -2 -2 -2",
    "AABA 6 7 -4 5 1 4 -6 1 4",
    "AABB 6 7 7 -2 -3 5 -6 5 4 -2",
    "AABMB 6 7 5 2 1 -4 -6 -7 5 -3 6 -3",
    "AABMC 6 8 3 2 -5 -6 -8 1 4 -5 -3 6",
    "AAC 4 1 2 2 2 -3",
    "AACA 6 5 5 4 -6 1 4 -1 4",
    "AACC 4 2 -5 2 6 5 -2 -3 4 -3",
    "AACMB 6 8 6 -1 -2 5 -2 4 -7 4 -3 6",
    "AACMC 6 7 2 -5 -6 -8 1 4 -5 -3 6 -3",
    "AAMA 4 0 3 -1 3 -4 2",
    "AAMAB 3 7 -3 -5 -7 4 1 -3 1 7",
    "AAMAC 7 8 4 2 1 -3 -6 -7 5 -7",
    "AAMB 3 4 -1 -3 -4 2 -3",
    "AAMC 5 1 3 -2 4 3 1",
    "AAMMA 5 5 -1 2 -5 2 -5 3",
    "AAMMAB 8 9 4 2 -5 8 1 4 7 5 -6",
    "AAMMAC 3 4 -1 -3 -4 2 -6 -3 7 -6 -8",
    "AAMMB 6 1 4 -1 3 -1 6 4",
    "AAMMC 3 5 -4 -6 1 -3 1 -4",
    "AAMMMA 6 4 3 -6 3 -6 -1 4 -1",
    "AAMMMB 6 4 -3 6 5 4 -2 5 -2 1",
    "AB 3 3 1 -2 1",
    "ABA 3 3 1 -4 1 4",
    "ABAB 6 3 2 -5 -6 -2 5 3 -4 3",
    "ABB 3 3 -3 -4 1 -3 -2 -1",
    "ABB 6 4 -2 5 3 -4 2",
    "ABBA 4 5 -3 -4 -6 5 2 6 -3 2",
    "ABBMA 8 4 -8 2 5 -8 3 2 6 -3",
    "ABBMC 9 10 -5 2 1 -4 7 6 -8 -9 5 8",
    "ABBMMB 9 7 -5 2 -5 -6 9 8 7 -2 5 4 8",
    "ABMA 3 3 1 -4 1 -4 -4",
    "ABMB 3 3 -6 -2 -3 6 5 -2 -3",
    "ABMB 6 3 5 1 4 -1 4",
    "ABMC 3 3 1 -4 1 -4 -5",
    "ABMC 6 5 1 4 -6 1 4 -3 4",
    "ABMMA 6 6 5 1 4 -6 1 4",
    "ABMMB 9 4 -2 3 6 -7",
    "ABMMMA 3 4 -7 1 -4 1 7 -4 -5",
    "AC 2 0 -1 2 -1",
    "AC 3 2 -2 -2 2",
    "ACAC 4 5 -2 1 -4 -5 2 -4 -5 -6",
    "ACC 2 2 -5 -2 5 -3 2",
    "ACC 6 2 3 -5 -1 3 2",
    "ACCMA 3 5 -4 -7 1 -4 1 -6 -7 5",
    "ACCMB 3 8 3 -6 -9 -2 -3 -6 1 -3 9 8",
    "ACCMB 9 8 7 -9 3 2 -4 7 6 -9 3 2",
    "ACCMC 6 7 8 7 5 4 -6 1 4 -4 -1 -5 8",
    "ACCMMC 4 5 -7 -8 -4 -5 2 9 8 -5 -2 -6 5",
    "ACMA 5 2 4 4 -1 4 -1",
    "ACMB 3 4 3 -6 -2 -3 6 5 -2",
    "ACMB 6 2 5 4 -1 4 -1",
    "ACMC 3 2 -4 1 -4 -1 -5",
    "ACMMA 3 0 -4 -1 6 -4 -1 -5",
    "AMAAMB 9 4 7 -8 4 7 -1 3 2",
    "AMAAMC 2 3 -2 -3 1 -7 -4 8 -7",
    "AMAB 6 1 4 -1 3 2",
    "AMAC 2 3 -2 -3 1 -4",
    "AMAMA 3 0 -3 5 -3 1 -4 1",
    "AMAMAB 9 6 4 2 -5 8 6 -7 2",
    "AMAMAC 2 4 4 -2 -3 1 7 -6 -8",
    "AMAMCM 6 3 4 -7 4 -3 5 4 2 1",
    "AMAMM 3 4 -1 -3 -4 2",
    "AMAMMA 6 7 -1 4 -1 3 -6 3 -6",
    "AMB 3 0 3 -1 3 2",
    "AMBB 6 3 2 -3 -6 3 2 6 5",
    "AMBBMB 9 8 -6 3 2 -5 -6 9 8 7 -2 5 8",
    "AMBBMC 4 6 -8 -1 -2 -4 -5 3 9 -6 -7 5 -8",
    "AMBMA 6 3 -6 3 -6 -1 4 -1",
    "AMBMB 3 6 4 -7 -1 -3 -4 2 7 6",
    "AMBMB 9 4 2 -3 6 -7",
    "AMBMC 4 5 -1 -2 -4 -5 3 6 5",
    "AMBMM 6 2 5 4 -1 3 2",
    "AMBMMC 8 1 6 -2 4 3 1 7 6",
    "AMC 3 4 -2 -3 1 -3",
    "AMCC 3 6 4 -1 -3 -6 -3 2 -4",
    "AMCC 6 4 4 -6 1 4 -1 4 3",
    "AMCCMB 9 6 8 2 -5 7 6 -9 4 3 -5 2 8",
    "AMCCMC 4 7 4 -7 -8 5 4 3 2 9 8 -5 -2",
    "AMCMB 6 5 5 -2 4 3 -6 -2 5",
    "AMCMC 3 7 -7 4 -2 -3 -6 1 -3 -5",
    "AMCMC 7 5 -3 -6 -7 4 -7 -1 4 -1",
    "AMCMM 2 3 -2 -3 1 -4 -5",
    "AMCMMB 3 6 -6 -7 -1 -3 -4 2 -6",
    "AMMAB 6 3 5 1 4 -1 4 3",
    "AMMAC 3 4 -1 -3 -4 2 -4 -5",
    "AMMAMB 6 7 6 -7 -2 -3 6 5 4 -2",
    "AMMAMC 4 6 4 3 -1 2 -5 2 6 5",
    "AMMAMMA 3 3 -6 -2 -3 -5 -2 -6",
    "AMMAMMAMM 6 0 -4 -1 -5 -6 4 -1 -7 -8 -9 6 4 3 -5",
    "AMMB 3 2 -2 -3 -2",
    "AMMB 4 4 4 3 1 -2 -1",
    "AMMBM 6 5 1 -4 5 1 4",
    "AMMC 3 5 -3 -4 1 -4 1",
    "AMMC 4 1 2 3 2",
    "AMMCM 2 0 -4 -1 -5 4 -1",
    "AMMMB 2 2 -5 -2 5 5 -2",
    "AMMMB 6 4 -5 2 -5 -5 2",
    "AMMMC 2 1 -2 5 5 -2 5",
    "AMMMC 5 6 3 2 -4 -5 1 4",
    "AMMMC 6 4 5 2 4 4 2",
    "AMMMMA 3 2 -2 -3 5 -2 5",
    "BAB 5 2 4 3 3 2",
    "BAC 3 1 -3 -3 -4 2",
    "BAMB 6 6 6 1 -2 5 3 -4 3",
    "BAMBMB 10 3 9 5 8 -1 -2 5 4 -1 8",
    "BAMC 3 6 -2 -4 -6 3 1 -2 -4",
    "BAMCMC 3 6 -8 -1 -4 -5 3 2 -8 -5 -9",
    "BAMM 6 1 4 -1 2",
    "BAMMMB 8 4 4 7 3 6 3 2 6",
    "BAMMMC 8 2 3 6 3 2 -4 7 6",
    "BB 3 1 -3 3 2",
    "BBM 6 2 -3 4",
    "BBMB 7 2 6 5 -1 -2 5 3 -1",
    "BBMC 4 4 1 -3 -5 2 -4 -5 -6 3",
    "BBMC 7 4 -3 5 4 -6 3 2 6",
    "BMAB 6 1 4 -3 4 2 1 -5 6",
    "BMAMB 4 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMB 7 4 7 6 4 -5 -3 4 2 1",
    "BMAMB 9 2 6 -7 -1 2",
    "BMAMBB 6 5 -5 -6 -9 3 -6 6 -4 -5 2 9 8 -5 2",
    "BMAMC 4 4 -2 -4 -5 3 6 5 -2",
    "BMB 3 1 -3 3 -2 -2",
    "BMB 4 2 -3 -3 -2 -2",
    "BMBB 7 5 -7 5 3 -6 -7 3 2",
    "BMBMAB 10 6 -10 7 3 6 -9 -10 3 2 6",
    "BMBMB 8 3 7 3 6 3 2 6",
    "BMBMC 9 3 3 6 -8 2 -5 6",
    "BMCMB 5 4 -6 -7 4 3 6 5 -2 -3",
    "BMCMB 9 3 3 -4 7 2 -5 6",
    "BMM 2 0 -2 -2",
    "BMMB 2 0 5 4 -2 -3",
    "BMMB 6 2 3 -5 2 5",
    "BMMBAM 5 2 4 3 6 4 -2 -3 -5 -7 -8",
    "BMMC 3 4 -3 1 -5 -2 -3",
    "BMMCAM 5 1 3 6 5 -2 5 -7 4 3 -8",
    "BMMMAB 8 3 7 3 6 3 2 6 5",
    "BMMMB 6 4 6 5 3 -4 3 2",
    "BMMMC 3 4 2 1 -4 1 -4 -5",
    "CAB 3 3 4 -2 -3 -3",
    "CAMB 6 1 4 2 -1 -3 6 4 2",
    "CAMBMB 10 3 9 5 8 -2 -3 5 4 1 8",
    "CAMMMB 8 5 -2 4 7 3 6 3 6",
    "CCMB 3 3 -6 -2 -3 6 -4 -5 3",
    "CCMB 7 4 1 -3 6 5 -1 -2 5",
    "CMAMAM 4 5 -6 -7 5 3 2 6 -3 -4",
    "CMAMB 4 4 -5 -6 3 2 -4 -5 3",
    "CMBMB 6 6 7 -2 -3 6 5 4 -3 6",
    "CMM 3 2 2 2",
    "CMMB 3 4 -4 -4 2 2 -3",
    "CMMBAM 6 8 8 -3 -4 7 -5 2 -5 -6 -3",
    "CMMCAM 6 7 8 7 5 3 2 -4 -6 -3 -4",
    "CMMMB 3 5 1 -4 -5 2 1 -4",
    "M 0 0",
};

CoreChart mirror_core_chart(const CoreChart& cc) {
    string rw = cc.w;
    std::reverse(rw.begin(), rw.end());
    for (char& c : rw) {
        if (c == 'B') c = 'C';
        else if (c == 'C') c = 'B';
    }
    int n = cc.n;
    int qw = 0;
    for (char c : rw) qw += letter_q(c);
    auto mir = [&](const vector<int>& seq) {
        vector<int> out;
        out.reserve(seq.size());
        for (int m : seq) out.push_back((m > 0 ? -1 : 1) * (n - std::abs(m) - 2));
        return out;
    };
    int ne = n - cc.e;
    Chart191 mtile{perm_word(rw), ne, mir(cc.tile.front), mir(cc.tile.back)};
    int pr = verify_chart_191(mtile, boundaries(rw));
    AGY22_REQUIRE(pr == cc.price);
    return {rw, n, qw, ne, ne - qw, pr, std::move(mtile)};
}

vector<CoreChart> build_318_bank() {
    map<pair<string, int>, CoreChart> mp;
    for (const char* line : kOrbit159Seeds) {
        istringstream iss(line);
        string w;
        int e, fsz;
        iss >> w >> e >> fsz;
        vector<int> mvs;
        int m;
        while (iss >> m) mvs.push_back(m);
        vector<int> front(mvs.begin(), mvs.begin() + fsz);
        vector<int> back(mvs.begin() + fsz, mvs.end());
        int n = 0, qw = 0;
        for (char c : w) {
            n += letter_w(c);
            qw += letter_q(c);
        }
        Chart191 tile{perm_word(w), e, std::move(front), std::move(back)};
        int pr = verify_chart_191(tile, boundaries(w));
        CoreChart cc{w, n, qw, e, e - qw, pr, std::move(tile)};
        CoreChart mc = mirror_core_chart(cc);
        mp[{cc.w, cc.e}] = std::move(cc);
        mp[{mc.w, mc.e}] = std::move(mc);
    }
    vector<CoreChart> out;
    out.reserve(mp.size());
    for (auto& kv : mp) out.push_back(std::move(kv.second));
    AGY22_REQUIRE(out.size() == 318);
    return out;
}

// ============================================================================
// Pure-Triple 3-State Gap Reduction & Universal Neutral Synthesizer
// ============================================================================

pair<string, vector<string>> reduce_pure_triple_gap(const string& word) {
    int m = static_cast<int>(word.size());
    vector<int> states(m + 1, 0);
    int d = 0;
    for (int i = 0; i < m; ++i) {
        char c = word[i];
        AGY22_REQUIRE(c == 'B' || c == 'C');
        d = mod_pos(d + (c == 'B' ? 1 : -1), 3);
        states[i + 1] = d;
    }
    int last_pos[3] = {-1, -1, -1};
    for (int i = 0; i <= m; ++i) last_pos[states[i]] = i;

    int pos = 0;
    vector<int> kept;
    while (true) {
        int end = last_pos[states[pos]];
        if (end == m) break;
        kept.push_back(end);
        pos = end + 1;
    }
    string core;
    vector<string> blocks;
    int prev = -1;
    for (int idx : kept) {
        blocks.push_back(word.substr(prev + 1, idx - prev - 1));
        core.push_back(word[idx]);
        prev = idx;
    }
    blocks.push_back(word.substr(prev + 1, m - prev - 1));
    AGY22_REQUIRE(core.empty() || core == "B" || core == "BB" || core == "C" || core == "CC");
    for (const string& blk : blocks) {
        int bd = 0;
        for (char c : blk) bd += (c == 'B' ? 1 : -1);
        AGY22_REQUIRE(bd % 3 == 0);
    }
    return {core, blocks};
}

// Construct an exact V(Z, q(Z)) = 0 chart for ANY pure-triple neutral word Z in {B, C}^*
// using ONLY the 4 elementary seeds BC@3, CB@3, BBB@6 (protecting c=6), CCC@3 (protecting c=6),
// join_two, and insert_many_191 at cut c=6!
Chart191 build_pure_triple_neutral_chart(const string& z) {
    if (z.empty()) return {{}, 0, {}, {}};
    int m = static_cast<int>(z.size());
    int d = 0, split_idx = -1;
    for (int i = 0; i < m; ++i) {
        AGY22_REQUIRE(z[i] == 'B' || z[i] == 'C');
        d = mod_pos(d + (z[i] == 'B' ? 1 : -1), 3);
        if (d == 0 && i + 1 < m) {
            split_idx = i + 1;
            break;
        }
    }
    AGY22_REQUIRE(d == 0);
    if (split_idx != -1) {
        return join_two(build_pure_triple_neutral_chart(z.substr(0, split_idx)),
                        build_pure_triple_neutral_chart(z.substr(split_idx)));
    }
    static const Chart191 kBC3{perm_word("BC"), 3, {-1}, {-2, -3}};
    static const Chart191 kCB3{perm_word("CB"), 3, {3, 2}, {1}};
    static const Chart191 kBB3{perm_word("BB"), 3, {-3}, {3, 2}};
    static const Chart191 kCC3{perm_word("CC"), 3, {-2, -3}, {3}};
    static const Chart191 kBBB6{perm_word("BBB"), 6, {-6, 3, -6}, {-2, -2, 5}};
    static const Chart191 kCCC3{perm_word("CCC"), 3, {1, -4, 1}, {5, 5, -2}};

    if (z == "BC") return kBC3;
    if (z == "CB") return kCB3;
    if (z[0] == 'B') {
        AGY22_REQUIRE(m >= 3 && z[1] == 'B');
        if (m % 2 == 1) {
            // Odd length: BB (CB)^k B
            int k = (m - 3) / 2;
            AGY22_REQUIRE(z.back() == 'B');
            for (int j = 0; j < k; ++j) AGY22_REQUIRE(z[2 + 2 * j] == 'C' && z[3 + 2 * j] == 'B');
            if (k == 0) return kBBB6;
            Chart191 mid = kCB3;
            for (int j = 1; j < k; ++j) mid = join_two(mid, kCB3);
            return insert_many_191(kBBB6, {{6, mid}});
        } else {
            // Even length >= 4: BB (CB)^k CC
            int k = (m - 4) / 2;
            AGY22_REQUIRE(z[m - 2] == 'C' && z[m - 1] == 'C');
            for (int j = 0; j < k; ++j) AGY22_REQUIRE(z[2 + 2 * j] == 'C' && z[3 + 2 * j] == 'B');
            Chart191 cur = kBB3;
            for (int j = 0; j < k; ++j) cur = join_two(cur, kCB3);
            return join_two(cur, kCC3);
        }
    } else {
        AGY22_REQUIRE(m >= 3 && z[1] == 'C');
        if (m % 2 == 1) {
            // Odd length: CC (BC)^k C
            int k = (m - 3) / 2;
            AGY22_REQUIRE(z.back() == 'C');
            for (int j = 0; j < k; ++j) AGY22_REQUIRE(z[2 + 2 * j] == 'B' && z[3 + 2 * j] == 'C');
            if (k == 0) return kCCC3;
            Chart191 mid = kBC3;
            for (int j = 1; j < k; ++j) mid = join_two(mid, kBC3);
            return insert_many_191(kCCC3, {{6, mid}});
        } else {
            // Even length >= 4: CC (BC)^k BB
            int k = (m - 4) / 2;
            AGY22_REQUIRE(z[m - 2] == 'B' && z[m - 1] == 'B');
            for (int j = 0; j < k; ++j) AGY22_REQUIRE(z[2 + 2 * j] == 'B' && z[3 + 2 * j] == 'C');
            Chart191 cur = kCC3;
            for (int j = 0; j < k; ++j) cur = join_two(cur, kBC3);
            return join_two(cur, kBB3);
        }
    }
}

// ============================================================================
// Suite 1: Equation (1100) & Unconditional All-Chart Single-Letter Obstructions
// ============================================================================

uint64_t pack_perm_small(const vector<int>& p) {
    uint64_t r = 0;
    for (int x : p) r = (r << 4) | static_cast<uint64_t>(x);
    return r;
}

void run_suite_1() {
    cout << "[Suite 1] Equation (1100) Criterion & Unconditional All-Chart Transfer Obstructions...\n";

    // 1A. Exhaustive Equation (1100) reduced-endpoint test across widths 4..6
    long long pairs = 0, pos_cuts = 0, neg_cuts = 0;
    for (int n = 4; n <= 6; ++n) {
        vector<int> id(n);
        std::iota(id.begin(), id.end(), 0);
        map<vector<int>, vector<int>> paths;
        queue<vector<int>> q;
        paths[id] = {};
        q.push(id);
        while (!q.empty()) {
            auto row = q.front();
            q.pop();
            const auto cur_p = paths[row];
            for (int i = 0; i <= n - 4; ++i) {
                int mn = min({row[i], row[i + 1], row[i + 2], row[i + 3]});
                int mx = max({row[i], row[i + 1], row[i + 2], row[i + 3]});
                if (row[i] == mn) {
                    auto nxt = row;
                    rot_linear_inplace(nxt, i + 1);
                    if (!paths.count(nxt)) {
                        auto np = cur_p;
                        np.push_back(i + 1);
                        paths[nxt] = std::move(np);
                        q.push(std::move(nxt));
                    }
                }
                if (row[i + 3] == mx) {
                    auto nxt = row;
                    rot_linear_inplace(nxt, -(i + 1));
                    if (!paths.count(nxt)) {
                        auto np = cur_p;
                        np.push_back(-(i + 1));
                        paths[nxt] = std::move(np);
                        q.push(std::move(nxt));
                    }
                }
            }
        }
        for (const auto& [src, front] : paths) {
            vector<int> rank_of(n);
            for (int i = 0; i < n; ++i) rank_of[src[i]] = i;
            for (const auto& [dst, fwd] : paths) {
                vector<int> back = invert_word(fwd);
                for (int e = 0; e <= n; ++e) {
                    vector<int> sig(n);
                    for (int k = 0; k < n - e; ++k) sig[src[e + k]] = dst[k];
                    for (int k = 0; k < e; ++k) sig[src[k]] = dst[n - e + k];
                    int x = 0, y = 0, invs = 0;
                    for (int j = 0; j < n; ++j) {
                        for (int i = 0; i < j; ++i) {
                            if (sig[i] > sig[j]) {
                                ++invs;
                                if (rank_of[i] < e && rank_of[j] >= e) ++x;
                            } else if ((rank_of[i] < e) == (rank_of[j] < e) && rank_of[i] > rank_of[j]) {
                                ++y;
                            }
                        }
                    }
                    AGY22_REQUIRE(3 * static_cast<int>(front.size() + back.size()) - e * (n - e) ==
                                  invs - 2 * x + 2 * y);
                    ++pairs;
                    for (int c = 0; c <= n; ++c) {
                        bool direct_sum = true;
                        for (int i = 0; i < c; ++i)
                            if (sig[i] >= c) { direct_sum = false; break; }
                        if (!direct_sum) continue;
                        bool ord_s = true, ord_t = true;
                        for (int i = 0; i + 1 < e; ++i)
                            if (src[i] >= c && src[i + 1] < c) ord_s = false;
                        for (int i = e; i + 1 < n; ++i)
                            if (src[i] >= c && src[i + 1] < c) ord_t = false;
                        bool ordered = ord_s && ord_t;
                        AGY22_REQUIRE(ordered == is_common_cut_191(n, e, front, back, c));
                        if (ordered) ++pos_cuts;
                        else ++neg_cuts;
                    }
                }
            }
        }
    }
    AGY22_REQUIRE(pairs == 39391 && pos_cuts == 83394 && neg_cuts == 16558);

    // 1B. Width-4 Single-Mark Obstruction (BM, MB, CM, MC): subgroup |(0 1 2 3)| = 4
    {
        set<vector<int>> sub4;
        vector<int> cur = {0, 1, 2, 3};
        for (int k = 0; k < 4; ++k) {
            sub4.insert(cur);
            rot_linear_inplace(cur, 1);
        }
        AGY22_REQUIRE(sub4.size() == 4);
        for (const string& w4 : {"BM", "MB", "CM", "MC"}) {
            vector<int> sig = perm_word(w4);
            for (int e = 0; e <= 4; ++e) {
                for (const auto& u : sub4) {
                    for (const auto& v : sub4) {
                        vector<int> aft(4), q(4);
                        for (int i = 0; i < 4; ++i) aft[i] = sig[u[i]];
                        int idx = 0;
                        for (int i = e; i < 4; ++i) q[idx++] = aft[i];
                        for (int i = 0; i < e; ++i) q[idx++] = aft[i];
                        vector<int> fin(4);
                        for (int i = 0; i < 4; ++i) fin[i] = q[v[i]];
                        AGY22_REQUIRE(fin != vector<int>({0, 1, 2, 3}));
                    }
                }
            }
        }
    }

    // 1C. Unconditional Pareto Cut-Frontier All-Chart BFS (Reduced + Non-Reduced)
    auto exact_min_cut_protected_price = [](const string& w, int max_moves) -> map<int, int> {
        vector<int> sig = perm_word(w);
        int n = static_cast<int>(sig.size());
        vector<int> cuts = boundaries(w);
        int nc = static_cast<int>(cuts.size());
        struct PEntry {
            int dist;
            vector<int> la, ra;
        };
        unordered_map<uint64_t, vector<PEntry>> tab;
        vector<int> id(n);
        std::iota(id.begin(), id.end(), 0);
        struct QNode {
            int d;
            vector<int> p, la, ra;
        };
        queue<QNode> q;
        tab[pack_perm_small(id)].push_back({0, cuts, cuts});
        q.push({0, id, cuts, cuts});
        while (!q.empty()) {
            auto cur = q.front();
            q.pop();
            if (cur.d >= max_moves) continue;
            for (int i = 1; i <= n - 3; ++i) {
                for (int sgn : {1, -1}) {
                    int mv = sgn * i;
                    vector<int> np = cur.p;
                    rot_linear_inplace(np, mv);
                    vector<int> nla(nc), nra(nc);
                    for (int c = 0; c < nc; ++c) {
                        nla[c] = step_cut(n, cur.la[c], -1, mv);
                        nra[c] = step_cut(n, cur.ra[c], 1, mv);
                    }
                    uint64_t k = pack_perm_small(np);
                    auto& vec = tab[k];
                    bool dom = false;
                    for (const auto& ex : vec) {
                        if (ex.dist <= cur.d + 1) {
                            bool ok = true;
                            for (int c = 0; c < nc; ++c)
                                if (ex.la[c] < nla[c] || ex.ra[c] > nra[c]) { ok = false; break; }
                            if (ok) { dom = true; break; }
                        }
                    }
                    if (!dom) {
                        vec.push_back({cur.d + 1, nla, nra});
                        q.push({cur.d + 1, std::move(np), std::move(nla), std::move(nra)});
                    }
                }
            }
        }
        map<int, int> best;
        for (int e = 0; e <= n; ++e) {
            if (e % 3 != 0 && (n - e) % 3 != 0) continue;
            int bv = 1000;
            for (const auto& [pk, flist] : tab) {
                vector<int> p_src(n);
                uint64_t tmp = pk;
                for (int i = n - 1; i >= 0; --i) { p_src[i] = static_cast<int>(tmp & 15); tmp >>= 4; }
                vector<int> y(n);
                int idx = 0;
                for (int i = e; i < n; ++i) y[idx++] = sig[p_src[i]];
                for (int i = 0; i < e; ++i) y[idx++] = sig[p_src[i]];
                auto it = tab.find(pack_perm_small(y));
                if (it == tab.end()) continue;
                for (const auto& f : flist) {
                    for (const auto& b : it->second) {
                        if (f.dist + b.dist > max_moves) continue;
                        int v = 3 * (f.dist + b.dist) - e * (n - e);
                        if (v >= bv) continue;
                        bool ok = true;
                        for (int c = 0; c < nc; ++c)
                            if (!(f.ra[c] <= e + b.la[c] && f.la[c] >= e - n + b.ra[c])) { ok = false; break; }
                        if (ok) bv = v;
                    }
                }
            }
            best[e] = bv;
        }
        return best;
    };

    // Single-mark neutralizing pairs BMC, CMB (w=7): exact minimum price at (1091) offsets is +6!
    for (const string& w : {"BMC", "CMB"}) {
        auto mp = exact_min_cut_protected_price(w, 6);
        AGY22_REQUIRE(mp[3] == 6 && mp[4] == 6);
        for (const auto& [e, v] : mp) AGY22_REQUIRE(v >= 6);
    }
    // Two-mark BMCM, CMBM, MBMC, MCMB (w=8): max_moves=5 covers all V <= +5 (parity forces |U|+|V| odd at e=3,5)!
    for (const string& w : {"BMCM", "CMBM", "MBMC", "MCMB"}) {
        auto mp = exact_min_cut_protected_price(w, 5);
        for (const auto& [e, v] : mp) AGY22_REQUIRE(v > 5);
    }
    // One-sided single-swap BA, AB, CA, AC (w=5) & BAM, MAB, CAM, MAC (w=6): exact min price is +3!
    for (const string& w : {"BA", "AB", "CA", "AC"}) {
        auto mp = exact_min_cut_protected_price(w, 4);
        AGY22_REQUIRE(mp[2] == 3 && mp[3] == 3);
        for (const auto& [e, v] : mp) AGY22_REQUIRE(v >= 3);
    }
    for (const string& w : {"BAM", "MAB", "CAM", "MAC"}) {
        auto mp = exact_min_cut_protected_price(w, 4);
        AGY22_REQUIRE(mp[3] == 3);
        for (const auto& [e, v] : mp) AGY22_REQUIRE(v >= 3);
    }

    cout << "  PASS: Eq (1100) verified on 39,391 reduced charts (83,394 protected, 16,558 unprotected cuts);\n"
         << "        Unconditional all-chart obstructions proved: BM/MB/CM/MC impossible on w=4;\n"
         << "        min V_prot(BMC,CMB) = +6; min V_prot(BMCM,MBMC) >= +6; min V_prot(BA,BAM) = +3.\n";
}

// ============================================================================
// Suite 2: Pure-Triple 3-State Gap Reduction & Parent Allowance Invariance
// ============================================================================

void run_suite_2() {
    cout << "[Suite 2] Pure-Triple 3-State Gap Reduction & Parent Allowance Invariance...\n";

    int total_words = 0, neutral_words = 0;
    map<string, int> core_counts;
    for (int len = 0; len <= 10; ++len) {
        for (int mask = 0; mask < (1 << len); ++mask) {
            string w;
            w.reserve(len);
            int d = 0;
            for (int i = 0; i < len; ++i) {
                char c = ((mask >> i) & 1) ? 'C' : 'B';
                w.push_back(c);
                d += (c == 'B' ? 1 : -1);
            }
            auto [core, blocks] = reduce_pure_triple_gap(w);
            AGY22_REQUIRE(blocks.size() == core.size() + 1);
            string rec;
            for (size_t i = 0; i < core.size(); ++i) {
                rec += blocks[i];
                rec.push_back(core[i]);
            }
            rec += blocks.back();
            AGY22_REQUIRE(rec == w);
            if (core.size() == 2) AGY22_REQUIRE(blocks[2].empty());
            core_counts[core]++;
            ++total_words;

            // Verify universal 4-seed pure-triple neutral chart builder on every neutral word len <= 8!
            if (mod_pos(d, 3) == 0 && len <= 8) {
                auto ch = build_pure_triple_neutral_chart(w);
                int qw = 0;
                for (char c : w) qw += letter_q(c);
                AGY22_REQUIRE(ch.e == qw && ch.sig == perm_word(w));
                AGY22_REQUIRE(verify_chart_191(ch) == 0);
                ++neutral_words;
            }
        }
    }
    AGY22_REQUIRE(total_words == 2047 && core_counts.size() == 5);

    // Verify exact parent allowance 3*B_N - b*(N - b) at b = q(sigma) + 3
    for (int r = 0; r <= 6; ++r) {
        int na = 6 * r + 3;
        for (int nb = 0; nb <= 20; ++nb) {
            for (int nc = 0; nc <= 20; ++nc) {
                if (mod_pos(nb - nc, 3) != 0) continue;
                int n = 6 + 2 * na + 3 * (nb + nc);
                int b = na + 2 * nb + nc + 3;
                AGY22_REQUIRE(n % 3 == 0 && b % 3 == 0 && 0 < b && b < n);
                int allow = 3 * b_cap(n) - b * (n - b);
                if (nb == nc) AGY22_REQUIRE(b == n / 2 && allow == 3);
                else AGY22_REQUIRE(allow >= 6);
            }
        }
    }

    cout << "  PASS: All " << total_words << " pure-triple words (len<=10) reduce to {eps, B, BB, C, CC};\n"
         << "        all " << neutral_words << " neutral {B,C}^* words (len<=8) synthesized at V=0 from {BC,CB,BBB,CCC};\n"
         << "        parent allowance 3*B_N - b*(N-b) == +3 at #B=#C (and >= +6 for #B!=#C, #B===#C mod 3).\n";
}

// ============================================================================
// Suite 3: 159-Orbit (318-Chart) Cut-Protected Residue-Transfer Bank
// ============================================================================

void run_suite_3(const vector<CoreChart>& bank) {
    cout << "[Suite 3] Mirror-Closed 159-Orbit (318-Chart) Cut-Protected Transfer Bank...\n";
    int red_cnt = 0, nonred_cnt = 0, max_w = 0, max_bc_len = 0;
    map<int, int> price_hist;

    for (const auto& cc : bank) {
        vector<int> cuts = boundaries(cc.w);
        AGY22_REQUIRE(!cuts.empty() && cuts[0] == 0);
        int pr = verify_chart_191(cc.tile, cuts);
        AGY22_REQUIRE(pr == cc.price && pr <= 3);
        AGY22_REQUIRE(cc.e % 3 == 0 || (cc.n - cc.e) % 3 == 0);

        // Verify exact congruence of offset discrepancy delta = e - q(W)
        int na = 0, nm = 0, dw = 0;
        bool has_bc = false;
        for (char c : cc.w) {
            if (c == 'A') ++na;
            else if (c == 'M') ++nm;
            else if (c == 'B') { ++dw; has_bc = true; }
            else if (c == 'C') { --dw; has_bc = true; }
        }
        int d_mod = mod_pos(dw, 3);
        bool c_e = (mod_pos(cc.de, 3) == mod_pos(d_mod - na, 3));
        bool c_we = (mod_pos(cc.de, 3) == mod_pos(na + nm + d_mod, 3));
        AGY22_REQUIRE(c_e == (cc.e % 3 == 0));
        AGY22_REQUIRE(c_we == ((cc.n - cc.e) % 3 == 0));

        // Check reduced vs non-reduced endpoint status
        vector<int> p(cc.n);
        std::iota(p.begin(), p.end(), 0);
        for (int mv : cc.tile.front) rot_linear_inplace(p, mv);
        vector<int> y(cc.n);
        int idx = 0;
        for (int i = cc.e; i < cc.n; ++i) y[idx++] = cc.tile.sig[p[i]];
        for (int i = 0; i < cc.e; ++i) y[idx++] = cc.tile.sig[p[i]];
        if (inv_count(p) == 3 * static_cast<int>(cc.tile.front.size()) &&
            inv_count(y) == 3 * static_cast<int>(cc.tile.back.size())) {
            ++red_cnt;
        } else {
            ++nonred_cnt;
        }
        max_w = max(max_w, cc.n);
        if (has_bc) max_bc_len = max(max_bc_len, static_cast<int>(cc.w.size()));
        price_hist[cc.price]++;
    }
    AGY22_REQUIRE(red_cnt == 288 && nonred_cnt == 30 && max_w == 13 && max_bc_len == 6);
    AGY22_REQUIRE(price_hist[-6] == 6 && price_hist[-3] == 72 && price_hist[0] == 114 && price_hist[3] == 126);

    cout << "  PASS: All 318 charts (159 mirror orbits) verified on all letter boundaries (incl. c=0);\n"
         << "        288 Eq-(1100) reduced + 30 non-reduced; max_w=13, max_bc_len=6;\n"
         << "        prices: V=-6 (6), V=-3 (72), V=0 (114), V=+3 (126).\n";
}

// ============================================================================
// Suite 4: Complete 10-Skeleton Residue-Circuit Recognizer & Partition Solver
// ============================================================================

struct CoreSolver {
    struct Node {
        int nxt[4] = {-1, -1, -1, -1};
        vector<int> chart_ids;
    };
    const vector<CoreChart>& bank;
    vector<Node> trie;
    vector<bool> has_out;

    explicit CoreSolver(const vector<CoreChart>& b) : bank(b), trie(1) {
        for (int i = 0; i < static_cast<int>(bank.size()); ++i) {
            int u = 0;
            for (char c : bank[i].w) {
                int id = ch_id(c);
                if (trie[u].nxt[id] == -1) {
                    trie[u].nxt[id] = static_cast<int>(trie.size());
                    trie.emplace_back();
                }
                u = trie[u].nxt[id];
            }
            trie[u].chart_ids.push_back(i);
        }
        has_out.resize(trie.size(), false);
        for (size_t u = 0; u < trie.size(); ++u) {
            for (int k = 0; k < 4; ++k)
                if (trie[u].nxt[k] != -1) has_out[u] = true;
        }
    }

    bool check_linear_fast(const string& s) const {
        int L = static_cast<int>(s.size());
        if (L <= 9) {
            int u = 0;
            bool ok = true;
            for (char c : s) {
                u = trie[u].nxt[ch_id(c)];
                if (u == -1) { ok = false; break; }
            }
            if (ok) {
                for (int cid : trie[u].chart_ids)
                    if (bank[cid].de == 3 && bank[cid].price <= 3) return true;
            }
        }
        constexpr int INF = 1000, DE_SHIFT = 12, DE_MAX = 25;
        int dp[28][DE_MAX][2];
        for (int i = 0; i <= L; ++i)
            for (int d = 0; d < DE_MAX; ++d)
                dp[i][d][0] = dp[i][d][1] = INF;
        dp[0][DE_SHIFT][0] = 0;

        for (int i = 0; i < L; ++i) {
            bool live = false;
            for (int d = 0; d < DE_MAX; ++d)
                if (dp[i][d][0] <= 12 || dp[i][d][1] <= 12) { live = true; break; }
            if (!live) continue;
            int u = 0;
            for (int j = i; j < L; ++j) {
                u = trie[u].nxt[ch_id(s[j])];
                if (u == -1) break;
                for (int cid : trie[u].chart_ids) {
                    int sde = bank[cid].de, spr = bank[cid].price;
                    int sge = bank[cid].e >= 3 ? 1 : 0;
                    for (int d = 0; d < DE_MAX; ++d) {
                        int nd = d + sde;
                        if (nd < 0 || nd >= DE_MAX) continue;
                        for (int f = 0; f < 2; ++f) {
                            int cur = dp[i][d][f];
                            if (cur > 12) continue;
                            int nv = cur + spr;
                            int nf = f | sge;
                            if (nv < dp[j + 1][nd][nf]) dp[j + 1][nd][nf] = nv;
                        }
                    }
                }
            }
        }
        return dp[L][DE_SHIFT + 3][1] <= 3;
    }

    bool check_circle_fast(const string& core) const {
        if (check_linear_fast(core)) return true;
        int L = static_cast<int>(core.size());
        int lim = min(L - 1, 6);
        for (int r = 1; r <= lim; ++r)
            if (check_linear_fast(core.substr(r) + core.substr(0, r))) return true;
        return false;
    }

    // Reconstruct an explicit cyclic partition (origin_letter_index, list of chart_ids)
    pair<int, vector<int>> solve_circle_partition(const string& core) const {
        int L = static_cast<int>(core.size());
        auto try_lin = [&](const string& s, vector<int>& out_ids) -> bool {
            if (L <= 9) {
                int u = 0;
                bool ok = true;
                for (char c : s) {
                    u = trie[u].nxt[ch_id(c)];
                    if (u == -1) { ok = false; break; }
                }
                if (ok) {
                    for (int cid : trie[u].chart_ids) {
                        if (bank[cid].de == 3 && bank[cid].price <= 3) {
                            out_ids = {cid};
                            return true;
                        }
                    }
                }
            }
            constexpr int INF = 1000, DE_SHIFT = 12, DE_MAX = 25;
            int dp[28][DE_MAX][2], pi[28][DE_MAX][2], pd[28][DE_MAX][2], pf[28][DE_MAX][2], pc[28][DE_MAX][2];
            for (int i = 0; i <= L; ++i)
                for (int d = 0; d < DE_MAX; ++d)
                    dp[i][d][0] = dp[i][d][1] = INF;
            dp[0][DE_SHIFT][0] = 0;
            for (int i = 0; i < L; ++i) {
                int u = 0;
                for (int j = i; j < L; ++j) {
                    u = trie[u].nxt[ch_id(s[j])];
                    if (u == -1) break;
                    for (int cid : trie[u].chart_ids) {
                        int sde = bank[cid].de, spr = bank[cid].price;
                        int sge = bank[cid].e >= 3 ? 1 : 0;
                        for (int d = 0; d < DE_MAX; ++d) {
                            int nd = d + sde;
                            if (nd < 0 || nd >= DE_MAX) continue;
                            for (int f = 0; f < 2; ++f) {
                                int cur = dp[i][d][f];
                                if (cur > 12) continue;
                                int nv = cur + spr;
                                int nf = f | sge;
                                if (nv < dp[j + 1][nd][nf]) {
                                    dp[j + 1][nd][nf] = nv;
                                    pi[j + 1][nd][nf] = i;
                                    pd[j + 1][nd][nf] = d;
                                    pf[j + 1][nd][nf] = f;
                                    pc[j + 1][nd][nf] = cid;
                                }
                            }
                        }
                    }
                }
            }
            if (dp[L][DE_SHIFT + 3][1] > 3) return false;
            out_ids.clear();
            int ci = L, cd = DE_SHIFT + 3, cf = 1;
            while (ci > 0) {
                out_ids.push_back(pc[ci][cd][cf]);
                int ni = pi[ci][cd][cf], nd = pd[ci][cd][cf], nf = pf[ci][cd][cf];
                ci = ni; cd = nd; cf = nf;
            }
            std::reverse(out_ids.begin(), out_ids.end());
            return true;
        };

        vector<int> ids;
        for (int r = 0; r < L; ++r) {
            if (try_lin(core.substr(r) + core.substr(0, r), ids)) return {r, ids};
        }
        AGY22_REQUIRE(false);
        return {0, {}};
    }
};

// Bitset 256-bit helper for 208/209 right-half candidates in Meet-in-the-Middle
struct Mask256 {
    uint64_t w[4] = {0, 0, 0, 0};
    inline void set_bit(int idx) { w[idx >> 6] |= (1ULL << (idx & 63)); }
    inline void or_with(const Mask256& o) {
        w[0] |= o.w[0]; w[1] |= o.w[1]; w[2] |= o.w[2]; w[3] |= o.w[3];
    }
    inline bool equals(const Mask256& o) const {
        return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3];
    }
};

void run_suite_4(const CoreSolver& solver) {
    cout << "[Suite 4] Complete 10-Skeleton Residue-Circuit Verification (6,510,410 Cores)...\n";

    // All 10 circular necklaces of {A}^3 {M}^6 (oriented to end in AM for minimum seam fallback)
    const vector<pair<string, string>> skeletons10 = {
        {"(6,0,0)", "MMMMMMAAA"},
        {"(5,1,0)", "MMMMMAAMA"},
        {"(5,0,1)", "AAMMMMMAM"},
        {"(4,2,0)", "MMMMAAMMA"},
        {"(4,0,2)", "AAMMMMAMM"},
        {"(4,1,1)", "MMMMAMAMA"},
        {"(3,3,0)", "AAMMMAMMM"},
        {"(3,2,1)", "AMAMMAMMM"},
        {"(3,1,2)", "AMAMMMAMM"},
        {"(2,2,2)", "AMMAMMAMM"},
    };
    const string gaps[5] = {"", "B", "BB", "C", "CC"};
    const int gdel[5] = {0, 1, 2, 2, 1};

    long long grand_total = 0, grand_fb = 0;

    struct StateEntry {
        int u, de, f, pr;
    };
    auto step_piece = [&](const vector<StateEntry>& st, const string& piece) -> vector<StateEntry> {
        map<tuple<int, int, int>, int> cur;
        for (const auto& e : st) cur[{e.u, e.de, e.f}] = e.pr;
        for (char ch : piece) {
            int cid = ch_id(ch);
            map<tuple<int, int, int>, int> nd;
            for (const auto& [k, pr] : cur) {
                auto [u, de, f] = k;
                int v = solver.trie[u].nxt[cid];
                if (v == -1) continue;
                for (int chart_i : solver.trie[v].chart_ids) {
                    int nde = de + solver.bank[chart_i].de;
                    if (nde < -12 || nde > 12) continue;
                    int npr = pr + solver.bank[chart_i].price;
                    if (npr > 15) continue;
                    if (npr < -12) npr = -12;
                    auto k0 = std::make_tuple(0, nde, f | (solver.bank[chart_i].e >= 3 ? 1 : 0));
                    auto it = nd.find(k0);
                    if (it == nd.end() || npr < it->second) nd[k0] = npr;
                }
                if (solver.has_out[v]) {
                    auto kv = std::make_tuple(v, de, f);
                    auto it = nd.find(kv);
                    if (it == nd.end() || pr < it->second) nd[kv] = pr;
                }
            }
            cur = std::move(nd);
            if (cur.empty()) break;
        }
        vector<StateEntry> out;
        out.reserve(cur.size());
        for (const auto& [k, pr] : cur) out.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k), pr});
        return out;
    };

    for (const auto& kv_skel : skeletons10) {
        const string& skel = kv_skel.second;
        vector<string> left_strs;
        vector<int> left_rems;
        vector<vector<StateEntry>> left_states;
        left_strs.reserve(3125);
        left_rems.reserve(3125);
        left_states.reserve(3125);
        set<int> active_u;

        auto dfs_l = [&](auto& self, int idx, int rem, const string& s, const vector<StateEntry>& st) -> void {
            if (idx == 5) {
                left_strs.push_back(s);
                left_rems.push_back(rem);
                left_states.push_back(st);
                for (const auto& e : st) active_u.insert(e.u);
                return;
            }
            for (int v = 0; v < 5; ++v) {
                string pc = gaps[v] + skel[idx];
                self(self, idx + 1, (rem + gdel[v]) % 3, s + pc, step_piece(st, pc));
            }
        };
        dfs_l(dfs_l, 0, 0, "", {{0, 0, 0, 0}});

        vector<string> right_by_rem[3];
        for (int a = 0; a < 5; ++a)
            for (int b = 0; b < 5; ++b)
                for (int c = 0; c < 5; ++c)
                    for (int d = 0; d < 5; ++d) {
                        int rr = (gdel[a] + gdel[b] + gdel[c] + gdel[d]) % 3;
                        right_by_rem[rr].push_back(gaps[a] + skel[5] + gaps[b] + skel[6] +
                                                   gaps[c] + skel[7] + gaps[d] + skel[8]);
                    }

        map<tuple<int, int, int, int>, Mask256> win_mask[3];
        for (int rr = 0; rr < 3; ++rr) {
            for (int u : active_u) {
                int r_cnt = 0;
                auto dfs_r = [&](auto& self, int idx, int racc, const vector<StateEntry>& st) -> void {
                    if (idx == 9) {
                        if (racc != rr) return;
                        int bit_idx = r_cnt++;
                        for (const auto& e : st) {
                            if (e.u != 0) continue;
                            int de_L = 3 - e.de;
                            if (de_L < -12 || de_L > 12) continue;
                            int max_pr_L = 3 - e.pr;
                            if (max_pr_L < -12) continue;
                            int top = min(12, max_pr_L);
                            for (int f_L = 0; f_L < 2; ++f_L) {
                                if ((f_L | e.f) != 1) continue;
                                for (int pr_L = -12; pr_L <= top; pr_L += 3) {
                                    win_mask[rr][{u, de_L, f_L, pr_L}].set_bit(bit_idx);
                                }
                            }
                        }
                        return;
                    }
                    for (int v = 0; v < 5; ++v) {
                        string pc = gaps[v] + skel[idx];
                        self(self, idx + 1, (racc + gdel[v]) % 3, step_piece(st, pc));
                    }
                };
                dfs_r(dfs_r, 5, 0, {{u, 0, 0, 0}});
            }
        }

        long long skel_ok = 0, skel_fb = 0;
        for (int li = 0; li < 3125; ++li) {
            int rr = (3 - left_rems[li]) % 3;
            int nr = static_cast<int>(right_by_rem[rr].size());
            Mask256 full_m;
            for (int b = 0; b < nr; ++b) full_m.set_bit(b);
            Mask256 solved;
            const auto& wm = win_mask[rr];
            for (const auto& e : left_states[li]) {
                auto it = wm.find({e.u, e.de, e.f, e.pr});
                if (it != wm.end()) solved.or_with(it->second);
            }
            if (solved.equals(full_m)) {
                skel_ok += nr;
            } else {
                for (int ri = 0; ri < nr; ++ri) {
                    bool bit_set = ((solved.w[ri >> 6] >> (ri & 63)) & 1ULL) != 0;
                    if (bit_set) {
                        ++skel_ok;
                    } else {
                        ++skel_fb;
                        string core = left_strs[li] + right_by_rem[rr][ri];
                        AGY22_REQUIRE(solver.check_circle_fast(core));
                        ++skel_ok;
                    }
                }
            }
        }
        AGY22_REQUIRE(skel_ok == 651041);
        grand_total += skel_ok;
        grand_fb += skel_fb;
    }
    AGY22_REQUIRE(grand_total == 6510410);

    // Physical circle replays on representative reduced cores (including maximally imbalanced ones!)
    const vector<string> showcase_cores = {
        "AMBBMAMBBMAMBBM",         // #B=6, #C=0 imbalanced core!
        "ABBMCCMABBMCCMABBMCCM",   // double-triple alternating core!
        "MBACMMBACMMBACM",         // nonzero residue +1 across all 3 swaps!
        "AAAMBMCMBMCMM",           // clustered swaps + mark-separated B/C!
        "AAMAMMBBMBBMCM",          // (5,1,0) mixed single/double residues (#B=4,#C=1)!
        "AAMMMMMBBABM",            // reflected (5,0,1) skeleton (#B=3,#C=0)!
        "AMAMAMMMBBMBM",           // (4,1,1) skeleton (#B=3,#C=0)!
        "AAMMMAMCMCCM",            // (3,3,0) skeleton (#B=0,#C=3)!
        "AMAMMAMBBMCCM",           // (3,2,1) skeleton!
        "AMAMMMABBMCCM",           // reflected (3,1,2) skeleton!
    };
    for (const string& core : showcase_cores) {
        auto [orig_r, cids] = solver.solve_circle_partition(core);
        string rot_core = core.substr(orig_r) + core.substr(0, orig_r);
        string concat_w;
        vector<Chart191> tiles;
        int sum_e = 0, sum_pr = 0, max_e = 0;
        for (int cid : cids) {
            concat_w += solver.bank[cid].w;
            tiles.push_back(solver.bank[cid].tile);
            sum_e += solver.bank[cid].e;
            sum_pr += solver.bank[cid].price;
            max_e = max(max_e, solver.bank[cid].e);
        }
        int q_core = 0;
        for (char c : core) q_core += letter_q(c);
        int b_core = q_core + 3;
        AGY22_REQUIRE(concat_w == rot_core && sum_e == b_core && sum_pr <= 3);
        AGY22_REQUIRE(tiles.size() == 1 || max_e >= 3);
        vector<int> sig = perm_word(core);
        int n = static_cast<int>(sig.size());
        auto mvs = compose_circle_191(n, b_core, tiles);
        AGY22_REQUIRE(3 * static_cast<int>(mvs.size()) - b_core * (n - b_core) == sum_pr);
        int site_shift = static_cast<int>(perm_word(core.substr(0, orig_r)).size());
        mvs = shift_word(n, site_shift, mvs);
        vector<int> start_board(n), id(n);
        std::iota(id.begin(), id.end(), 0);
        for (int i = 0; i < n; ++i) start_board[i] = (sig[i] + b_core) % n;
        AGY22_REQUIRE(apply_circ(start_board, mvs) == id);
    }

    cout << "  PASS: Certified all " << grand_total << " / 6,510,410 reduced cores across all 10 {A}^3 {M}^6 necklaces\n"
         << "        (seam-0 hits: " << (grand_total - grand_fb) << ", cyclic-seam<=6 fallbacks: " << grand_fb << ", 0 failures);\n"
         << "        physically replayed " << showcase_cores.size() << " showcase reduced cores on S_N.\n";
}

// ============================================================================
// Suite 5: Simultaneous Multi-Cut Reinsertion & End-to-End S_N Board Replays
// ============================================================================

// Reconstruct and physically verify a full parent circular word specified by:
// - `core` (a valid #A=3, #M=6 reduced core), and
// - `insertions` (one neutral chart per letter of `core`, placed immediately BEFORE core[idx]!)
int verify_inflated_circle_board(
    const CoreSolver& solver,
    const string& core,
    const vector<pair<string, Chart191>>& insertions,
    bool require_equal_bc = false) {

    int L = static_cast<int>(core.size());
    AGY22_REQUIRE(static_cast<int>(insertions.size()) == L);

    string full_word;
    for (int i = 0; i < L; ++i) {
        full_word += insertions[i].first;
        full_word.push_back(core[i]);
    }
    int n_full = 0, q_full = 0, nb = 0, nc = 0;
    for (char c : full_word) {
        n_full += letter_w(c);
        q_full += letter_q(c);
        if (c == 'B') ++nb;
        else if (c == 'C') ++nc;
    }
    if (require_equal_bc) AGY22_REQUIRE(nb == nc);
    int b_full = q_full + 3;

    auto [orig_r, cids] = solver.solve_circle_partition(core);
    vector<Chart191> inflated_tiles;
    int cur_pos = 0;
    for (int cid : cids) {
        const auto& cc = solver.bank[cid];
        int k = static_cast<int>(cc.w.size());
        vector<int> cuts = boundaries(cc.w);
        vector<pair<int, Chart191>> tile_ins;
        for (int j = 0; j < k; ++j) {
            int orig_idx = (orig_r + cur_pos + j) % L;
            if (!insertions[orig_idx].first.empty()) {
                tile_ins.push_back({cuts[j], insertions[orig_idx].second});
            }
        }
        inflated_tiles.push_back(insert_many_191(cc.tile, std::move(tile_ins)));
        cur_pos += k;
    }
    AGY22_REQUIRE(cur_pos == L);

    auto mvs = compose_circle_191(n_full, b_full, inflated_tiles);

    // Site offset of rotated full word `Z_{orig_r} core[orig_r] ...` relative to `Z_0 core[0] ...`
    int site_shift = 0;
    for (int i = 0; i < orig_r; ++i) {
        for (char c : insertions[i].first) site_shift += letter_w(c);
        site_shift += letter_w(core[i]);
    }
    mvs = shift_word(n_full, site_shift, mvs);

    vector<int> sig = perm_word(full_word);
    vector<int> start_board(n_full), id(n_full);
    std::iota(id.begin(), id.end(), 0);
    for (int i = 0; i < n_full; ++i) start_board[i] = (sig[i] + b_full) % n_full;
    AGY22_REQUIRE(apply_circ(start_board, mvs) == id);

    int charge = 3 * static_cast<int>(mvs.size()) - b_full * (n_full - b_full);
    AGY22_REQUIRE(charge <= 3);
    AGY22_REQUIRE(static_cast<int>(mvs.size()) <= b_cap(n_full));
    return static_cast<int>(mvs.size());
}

// Decompose an arbitrary pure-triple circular parent (skel[0..8], raw_gaps[0..8]) into (core, insertions)
int solve_and_verify_pure_triple_parent(
    const CoreSolver& solver,
    const string& skel,
    const array<string, 9>& raw_gaps,
    bool require_equal_bc = true) {

    string core;
    vector<pair<string, Chart191>> insertions;
    string expected_parent;
    for (int i = 0; i < 9; ++i) {
        expected_parent += raw_gaps[i];
        expected_parent.push_back(skel[i]);
        auto [g_core, blocks] = reduce_pure_triple_gap(raw_gaps[i]);
        for (size_t j = 0; j < g_core.size(); ++j) {
            core.push_back(g_core[j]);
            insertions.push_back({blocks[j], build_pure_triple_neutral_chart(blocks[j])});
        }
        core.push_back(skel[i]);
        insertions.push_back({blocks.back(), build_pure_triple_neutral_chart(blocks.back())});
    }
    string rebuilt;
    for (size_t i = 0; i < core.size(); ++i) {
        rebuilt += insertions[i].first;
        rebuilt.push_back(core[i]);
    }
    AGY22_REQUIRE(rebuilt == expected_parent);
    return verify_inflated_circle_board(solver, core, insertions, require_equal_bc);
}

void run_suite_5(const CoreSolver& solver) {
    cout << "[Suite 5] Simultaneous Multi-Cut Neutral Reinsertion & Physical S_N Board Replays...\n";

    // 5A. Family R_t^(1) = (M B^{3t+1} A C^{3t+1} M)^3 for t = 0..3 (nonzero residue +1 across every A)
    vector<int> r1_turns;
    for (int t = 0; t <= 3; ++t) {
        string b_gap(3 * t + 1, 'B'), c_gap(3 * t + 1, 'C');
        // Skeleton: M A M M A M M A M -> gaps before: M(""), A(B^{3t+1}), M(C^{3t+1}) repeated 3x!
        string skel = "MAMMAMMAM";
        array<string, 9> rg = {"", b_gap, c_gap, "", b_gap, c_gap, "", b_gap, c_gap};
        r1_turns.push_back(solve_and_verify_pure_triple_parent(solver, skel, rg, true));
    }

    // 5B. Family R_t^(2) = M B^{3t+2} M A M B^{3t+2} M A M B^{3t+2} M A C^{9t+6} for t = 0..2:
    // Balanced parent (#B = #C = 9t + 6, allowance +3) whose reduced core is (M BB M A)^3 (#B=6, #C=0)!
    vector<int> r2_turns;
    for (int t = 0; t <= 2; ++t) {
        string b_gap(3 * t + 2, 'B'), c_gap(9 * t + 6, 'C');
        string skel = "MMAMMAMMA";
        // Gaps: before M_0 is C^{9t+6}; before M_1 is B^{3t+2}; before A_0 is ""; etc.
        array<string, 9> rg = {c_gap, b_gap, "", "", b_gap, "", "", b_gap, ""};
        int n_exp = 12 + 6 * (9 * t + 6);
        int turns = solve_and_verify_pure_triple_parent(solver, skel, rg, true);
        AGY22_REQUIRE(turns == b_cap(n_exp)); // Exact tight +3 bound!
        r2_turns.push_back(turns);
    }

    // 5C. Family R_t^(3): Interior BB/CC split cuts occupied simultaneously on (A BB M CC M)^3
    vector<int> r3_turns;
    for (int t = 0; t <= 2; ++t) {
        string bc_t, cb_t;
        for (int k = 0; k < t; ++k) { bc_t += "BC"; cb_t += "CB"; }
        string g_bb = bc_t + "B" + cb_t + "B";
        string g_cc = cb_t + "C" + bc_t + "C";
        string skel = "AMMAMMAMM";
        array<string, 9> rg = {"", g_bb, g_cc, "", g_bb, g_cc, "", g_bb, g_cc};
        r3_turns.push_back(solve_and_verify_pure_triple_parent(solver, skel, rg, true));
    }

    // 5D. Mixed even-neutral F(Z) = (0, 0) substitutions (including swaps inside neutral packets!)
    // Build AAAAAA@6 (V=0, all 6 boundaries {0,2,4,6,8,10} protected!) + interior BC/BBB/CCC insertions!
    Chart191 ch_a6{perm_word("AAAAAA"), 6, {-8, 5, 4}, {-4, -1, 7, -4, -1, 6, -4, -5, -8}};
    AGY22_REQUIRE(verify_chart_191(ch_a6, {0, 2, 4, 6, 8, 10}) == 0);
    Chart191 ch_mixed_1 = insert_many_191(
        ch_a6, {{2, build_pure_triple_neutral_chart("BC")}, {8, build_pure_triple_neutral_chart("CB")}});
    string w_mixed_1 = "AABCAACBA"; // wait: cut 2 is after A_0, cut 8 is after A_3 -> A + BC + AAA + CB + AA
    w_mixed_1 = "ABCAAACBAA";
    AGY22_REQUIRE(ch_mixed_1.sig == perm_word(w_mixed_1) && verify_chart_191(ch_mixed_1) == 0);

    Chart191 ch_mixed_2 = insert_many_191(
        ch_a6, {{4, build_pure_triple_neutral_chart("BBB")}, {6, build_pure_triple_neutral_chart("CCC")}});
    string w_mixed_2 = "AABBBACCCAAA";
    AGY22_REQUIRE(ch_mixed_2.sig == perm_word(w_mixed_2) && verify_chart_191(ch_mixed_2) == 0);

    // Fill ALL 15 boundaries of core "MBACMMBACMMBACM" simultaneously with unequal mixed even-neutral packets!
    {
        string core = "MBACMMBACMMBACM";
        vector<pair<string, Chart191>> ins = {
            {"AAAAAA", ch_a6},
            {w_mixed_1, ch_mixed_1},
            {"BC", build_pure_triple_neutral_chart("BC")},
            {"BBB", build_pure_triple_neutral_chart("BBB")},
            {"CCC", build_pure_triple_neutral_chart("CCC")},
            {w_mixed_2, ch_mixed_2},
            {"CB", build_pure_triple_neutral_chart("CB")},
            {"BBCBB", build_pure_triple_neutral_chart("BBCBB")},
            {"CCBCC", build_pure_triple_neutral_chart("CCBCC")},
            {"AAAAAA", ch_a6},
            {"BCBC", build_pure_triple_neutral_chart("BCBC")},
            {"BBB", build_pure_triple_neutral_chart("BBB")},
            {"CCC", build_pure_triple_neutral_chart("CCC")},
            {w_mixed_1, ch_mixed_1},
            {"CBCB", build_pure_triple_neutral_chart("CBCB")},
        };
        int turns = verify_inflated_circle_board(solver, core, ins, true);
        AGY22_REQUIRE(turns > 0);
    }

    // 5E. 100 deterministic pseudo-random balanced (#A=3, #M=6, #B=#C) circular parents across all 10 skeletons!
    const vector<string> skels10 = {
        "AAAMMMMMM", "AAMAMMMMM", "AAMMMMMAM", "AAMMAMMMM", "AAMMMMAMM",
        "AMAMAMMMM", "AAMMMAMMM", "AMAMMAMMM", "AMAMMMAMM", "AMMAMMAMM"
    };
    std::mt19937 rng(20261201);
    int rand_boards = 0, max_rand_n = 0;
    for (int trial = 0; trial < 100; ++trial) {
        const string& skel = skels10[trial % 10];
        array<string, 9> rg;
        int nb = 0, nc = 0;
        for (int i = 0; i < 9; ++i) {
            int len = static_cast<int>(rng() % 7); // 0..6 letters per gap
            for (int k = 0; k < len; ++k) {
                char c = (rng() & 1) ? 'B' : 'C';
                rg[i].push_back(c);
                if (c == 'B') ++nb;
                else ++nc;
            }
        }
        // Balance #B == #C by appending to a randomly chosen gap
        int target_g = static_cast<int>(rng() % 9);
        if (nb > nc) rg[target_g] += string(nb - nc, 'C');
        else if (nc > nb) rg[target_g] += string(nc - nb, 'B');

        int n_sites = 12 + 6 * max(nb, nc);
        max_rand_n = max(max_rand_n, n_sites);
        solve_and_verify_pure_triple_parent(solver, skel, rg, true);
        ++rand_boards;
    }

    cout << "  PASS: Replayed R_t^(1) turns=[" << r1_turns[0] << "," << r1_turns[1] << "," << r1_turns[2] << "," << r1_turns[3]
         << "], imbalanced-core R_t^(2) turns=[" << r2_turns[0] << "," << r2_turns[1] << "," << r2_turns[2]
         << "] (exact B_N),\n"
         << "        interior-split R_t^(3) turns=[" << r3_turns[0] << "," << r3_turns[1] << "," << r3_turns[2]
         << "], 15-cut mixed F=(0,0) board, and " << rand_boards
         << " random balanced boards (up to N=" << max_rand_n << ").\n";
}

}  // namespace agy22

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::cout << "========================================================================\n";
    std::cout << "AGY-22 Verifier: Three-Swap, Six-Mark Residue Transfer & Neutral Circuits\n";
    std::cout << "========================================================================\n";

    agy22::run_suite_1();
    agy22::run_suite_2();
    auto bank = agy22::build_318_bank();
    agy22::run_suite_3(bank);
    agy22::CoreSolver solver(bank);
    agy22::run_suite_4(solver);
    agy22::run_suite_5(solver);

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "========================================================================\n";
    std::cout << "ALL 5 SUITES PASSED SUCCESSFULLY in " << sec << "s.\n";
    std::cout << "========================================================================\n";
    return 0;
}
