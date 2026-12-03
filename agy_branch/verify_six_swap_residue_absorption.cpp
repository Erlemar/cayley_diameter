// Standalone C++17 verifier for AGY-23: Open Boundary States, Twelve-Interval
// (MA)^6 Residue Closure, and Two-Stage Six-Swap Absorption.
//
// Main Theorems Certified:
//   [Theorem 1] Open Half-Circle Boundary-State Law & Closed 3+3 Obstruction:
//     Every phase-0 ordinary (191) chart (W, e) satisfies V(W, e) === 3 * #A(W) (mod 6).
//     On Codex's benchmark (B^{3t+1}A, A, A, C^{3t+1}A, A, A) (reduced core MBAMAMAMCAMAMA),
//     every one of the 34 cyclic 3+3 closed swap splits (P_L, P_R) has exact minimum
//     V(P_L) + V(P_R) = +6 > 0 across all 34 splits. Enlarging the half-circle seam state to
//     B_open = (u_mid, Delta_L, delta_L, wide_L, V_L) with an unfinished cross-seam tile prefix
//     u_mid shifts 3+3 odd swap parities to 2+4 even swap parities (MBAMA@3 + MAMCAMAMA@9),
//     achieving charge 0 (48, 147, 300, 507 = B_{24+18t} - 1 turns for t = 0, 1, 2, 3).
//
//   [Theorem 2] Complete Twelve-Interval Nonzero-Residue Closure on (MA)^6 (Upgrading (1101a)):
//     A 45-orbit (158-chart) dihedral_4-closed all-boundary-protected (191) bank closes ALL
//     81,380,209 / 81,380,209 (100%) residue-balanced 12-tuples (g_0, ..., g_{11}) in
//     {eps, B, BB, C, CC}^{12} (covering 0, 2, 3, ..., 12 nonzero residues), plus arbitrary
//     even-neutral F = (0,0) decorations at every letter boundary, at charge <= 0 (d_4(R_b sigma) <= B_N)
//     at the central rotation b = q(sigma) + 3.
//
//   [Theorem 3] 9-State H-Coset Reduction, AAA@3 Two-Cut Obstruction, & Two-Stage Six-Swap Absorption:
//     (a) Projecting (1099) prefix fibers to (Z_6 x Z_3)/H =~ Z_3 x Z_3 (9 states) reduces all
//         H-coset-simple gap paths to 249 paths (max length 8, max #A = 6, max width 22); every
//         longer path yields a contiguous F in H = {(0,0), (3,0)} factor preserving gap residues.
//     (b) On AAA@3 (w = 6, e = 3), cuts {0, 2} alone and {0, 4} alone achieve V = +3 (4 moves),
//         whereas exhaustive Pareto cut-frontier BFS proves {0, 2, 4} simultaneously has NO chart
//         of <= 6 moves (hence V >= +15). Meanwhile, a 47-orbit (160-chart) unmarked bank proves
//         528 / 528 non-AAA simple odd F = (3,0) paths admit an all-boundary-protected aligned
//         (3 | e_t) or co-aligned (3 | (n_t - e_t)) partition at V <= +3, with 460 strong paths at V <= -3.
//     (c) Whenever two excised F = (3,0) factors (removing 6 swaps) contain at least one strong
//         reduced path Y_1 (460 paths), guarded internal (121) restoration inside Y_1 (V <= -3)
//         paired with direct raw (1096) synthesis on Y_2_tilde (V <= +3 even when Y_2 = AAA has
//         BOTH interior cuts occupied!) reinserts at any two protected cuts with net charge <= 0.
//     (d) When both F = (3,0) factors are weak (e.g. M B A^{3k+1} M A M A M C A^{3m+1} M A M A,
//         where black-box reinsertion into MBAMAMAMCAMAMA pays 0 + 3 + 3 = +6 > 0, giving
//         110 > 109 = B_36 at k = m = 1), all 18 local 2-swap words {A,A,B}@3, {A,A,C}@4,
//         {A,A,B,B}, {A,A,C,C} achieve V = 0 with all boundaries protected, and cross-gap parity
//         absorption closes the entire (k, m) >= (0, 0) family within parent allowance.
//
// Compile:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_six_swap_residue_absorption.cpp -o verify_six_swap_residue_absorption

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace agy23 {

using std::array;
using std::cout;
using std::istringstream;
using std::map;
using std::max;
using std::min;
using std::pair;
using std::set;
using std::string;
using std::tuple;
using std::unordered_map;
using std::vector;

#define AGY23_REQUIRE(cond)                                                                      \
    do {                                                                                         \
        if (!(cond)) {                                                                           \
            std::cerr << "AGY23_REQUIRE failed at line " << __LINE__ << ": " << #cond << "\n";   \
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
        default: AGY23_REQUIRE(false); return 0;
    }
}

inline int letter_q(char c) {
    switch (c) {
        case 'A': return 1;
        case 'B': return 2;
        case 'C': return 1;
        case 'M': return 0;
        default: AGY23_REQUIRE(false); return 0;
    }
}

inline int ch_id(char c) {
    switch (c) {
        case 'A': return 0;
        case 'B': return 1;
        case 'C': return 2;
        case 'M': return 3;
        default: AGY23_REQUIRE(false); return 0;
    }
}

int word_w(const string& w) {
    int s = 0;
    for (char c : w) s += letter_w(c);
    return s;
}

int word_q(const string& w) {
    int s = 0;
    for (char c : w) s += letter_q(c);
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
            AGY23_REQUIRE(false);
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
    AGY23_REQUIRE(0 <= s && s + 4 <= n);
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

// ============================================================================
// Two-Part (191) Charts, Simultaneous Multi-Cut Insertion (121), & (1069)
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
    AGY23_REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    for (int mv : ch.front) {
        AGY23_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        AGY23_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) AGY23_REQUIRE(q[i] == i);
    for (int dc : req_cuts) AGY23_REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
    return 3 * static_cast<int>(ch.front.size() + ch.back.size()) - ch.e * (n - ch.e);
}

bool can_join_strict(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    bool c1 = (n - left.e == 0) || (right.e == 0) || ((n - left.e) % 3 == 0) || (right.e % 3 == 0);
    bool c2 = (h - right.e == 0) || (left.e == 0) || ((h - right.e) % 3 == 0) || (left.e % 3 == 0);
    return c1 && c2;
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
        AGY23_REQUIRE(false);
    }
    return out;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
    AGY23_REQUIRE(can_join_strict(left, right));
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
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
            for (int i = 0; i < size; ++i) AGY23_REQUIRE(w[i] == i);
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
    for (const auto& [d, inner] : non_empty) {
        int h = static_cast<int>(inner.sig.size());
        AGY23_REQUIRE(0 <= d && d < n);
        AGY23_REQUIRE(pieces.empty() || pieces.back().d < d);
        AGY23_REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && 0 <= inner.e && inner.e <= h);
        AGY23_REQUIRE(is_common_cut_191(n, b, tile.front, tile.back, d));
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
                AGY23_REQUIRE(signs[j] * (goals[j] - ends[j]) >= 0);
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
    AGY23_REQUIRE(static_cast<int>(first.size() + second.size()) ==
                  static_cast<int>(tile.front.size() + tile.back.size()) + inside_len + cross_area / 3);
    Chart191 res{embedded, offset, first, second};
    verify_chart_191(res);
    return res;
}

struct Atom1069 { int start_pos = 0, width = 0, travel_d = 0; };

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
        AGY23_REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        AGY23_REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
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
        AGY23_REQUIRE(prog);
    }
    return word;
}

vector<int> compose_circle_191(int n, int b, const vector<Chart191>& tiles) {
    AGY23_REQUIRE(!tiles.empty());
    if (tiles.size() == 1) {
        const auto& c = tiles[0];
        AGY23_REQUIRE(static_cast<int>(c.sig.size()) == n && c.e == b);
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
    AGY23_REQUIRE(off == n);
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
// Self-Contained Certificate Seed Tables (Identical to Python Verifier)
// ============================================================================

// 1. 45 dihedral_4 seed orbits (expanding to 158 all-boundary-protected charts)
//    closing ALL 81,380,209 twelve-interval (MA)^6 residue circuits at charge <= 0.
//    Format: "word e de price fsz m_1 ... m_k"
static const char* const kMA6Seeds45[] = {
    "M 0 0 0 0",
    "AB 3 0 3 3 1 -2 1",
    "BB 3 -1 0 1 -3 3 2",
    "AMB 3 0 3 0 3 -1 3 2",
    "BBM 6 2 0 2 -3 4",
    "BAB 5 0 -3 2 4 3 3 2",
    "BAC 3 -1 -3 1 -3 -3 -4 2",
    "ABB 2 -3 3 3 -2 -3 1 5 -3",
    "ABB 5 0 3 3 -5 3 -5 -1 4 -1",
    "BAB 6 1 3 0 -2 3 1 -4 5",
    "ABMA 3 -1 0 3 1 -4 1 -4 -4",
    "AMAB 2 -2 0 4 4 -2 -3 1",
    "AMAB 6 2 0 1 4 -1 3 2",
    "ABMB 6 1 -3 3 5 1 4 -1 4",
    "ABMC 3 -1 -3 3 1 -4 1 -4 -5",
    "BAMB 3 -2 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 1 3 6 6 1 -2 5 3 -4 3",
    "BAMC 6 2 3 2 -5 -6 3 -2 6 3 1",
    "BAMC 3 -1 3 6 -2 -4 -6 3 1 -2 -4",
    "BBMC 7 2 0 4 -3 5 4 -6 3 2 6",
    "AMAMA 3 0 3 0 -3 5 -3 1 -4 1",
    "BMAMB 9 4 3 2 6 -7 -1 2",
    "ABBMA 8 2 0 4 -8 2 5 -8 3 2 6 -3",
    "ABMAB 8 2 0 4 -2 3 7 6 3 6 2 5",
    "ABMAB 6 0 0 7 -8 5 2 1 4 -7 4 5 8 4",
    "ABMAC 5 0 0 5 6 -2 5 4 3 6 5 -2 -3 -7",
    "ABMBA 6 0 0 2 5 4 5 -2 5 8 7 4 -1 2",
    "ABMCA 5 0 0 7 1 -4 1 -6 -3 -8 -5 -4 -5 8",
    "AMABB 5 -1 0 8 7 5 -1 4 -2 3 -6 3 6 5",
    "AMABB 8 2 0 6 8 4 7 2 5 -6 3 2",
    "AMBAB 5 -1 0 9 4 -1 -3 7 6 -3 2 -4 -5 6",
    "AMBAC 5 0 0 3 -5 -6 3 6 5 4 -7 -1 3 -1",
    "BAMAB 5 -1 0 8 6 5 -3 5 -7 4 1 4 6 -3",
    "BAMAB 8 2 0 5 8 6 3 -7 6 3 2 -4",
    "BAMAC 5 0 0 2 4 3 4 -3 -5 -6 -7 4 2 -8",
    "ABBMB 6 -1 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "BMAMAM 6 2 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMAM 4 0 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "ABBMAB 9 1 0 6 -5 -6 10 -7 -8 -9 -4 6 9 5 8 -1 -2 5 4",
    "ABBMAC 8 1 0 4 3 -8 -9 6 6 9 5 4 -6 -2 4 -7 -8 -10 3 1",
    "ABBMCC 9 2 -3 13 -11 8 -11 -12 5 8 1 4 7 -9 1 4 7 -4 -5 8 7",
    "AMAMAMAM 6 2 0 8 9 8 7 5 3 2 -4 -6 6 5 -2 5",
    "ABMAMAMAM 6 0 0 4 -8 5 1 4 -7 -4 -1 -8 -5 11 10 -7 10 -12 9 8 6 4",
    "AMBAMAMAM 6 0 0 3 2 -5 -6 -7 -8 -9 6 5 -2 -3 12 -9 6 11 -9 -10 7 5",
    "AMAMAMAMAMAM 9 3 0 15 -4 8 7 1 -4 -5 -10 -13 7 -10 -15 7 -12 6 -9 -7 10 -4 9 13 -1 12 -6 -3 9 8 -10",
};

// 2. 47 dihedral_4 unmarked seed orbits (160 all-boundary-protected charts)
//    certifying 528 / 528 non-AAA simple odd F=(3,0) paths (460 strong at V <= -3)
//    AND all 18 zero-price 2-swap {A,A,B}, {A,A,C}, {A,A,B,B}, {A,A,C,C} tiles.
static const char* const kOdd528Seeds47[] = {
    "AB 2 -1 3 1 -2 2 2",
    "AB 3 0 3 3 1 -2 1",
    "BB 3 -1 0 1 -3 3 2",
    "AAB 3 -1 0 3 3 -2 -2 -2",
    "ABA 3 -1 0 3 1 -4 1 4",
    "ABA 4 0 0 0 -1 4 -1 4",
    "BAB 5 0 -3 2 4 3 3 2",
    "BAC 3 -1 -3 1 -3 -3 -4 2",
    "ABB 5 0 3 3 -5 3 -5 -1 4 -1",
    "ABB 6 1 3 4 -2 5 3 -4 2",
    "BAB 3 -2 3 3 -5 2 1 5 4 -1",
    "BAB 6 1 3 0 -2 3 1 -4 5",
    "AAAB 6 1 3 1 4 -1 3 -1 4 -5 6",
    "AAAB 3 -2 3 3 1 -4 1 -4 6 -4 3",
    "AABA 6 1 3 7 -4 5 1 4 -6 1 4",
    "AABB 4 -2 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 0 7 7 -2 -3 5 -6 5 4 -2",
    "ABAB 6 0 0 3 2 -5 -6 -2 5 3 -4 3",
    "ABAC 4 -1 0 2 -5 3 6 5 4 -1 4 -1",
    "ABBA 4 -2 0 5 -3 -4 -6 5 2 6 -3 2",
    "BAAB 6 0 0 6 7 -3 5 -6 5 4 -2 -3",
    "BAAB 3 -3 0 6 6 -1 -4 -5 3 2 -5",
    "BAAB 7 1 0 5 -7 4 3 -6 -7 3 2",
    "BAAC 3 -2 0 3 -5 2 1 -5 -6 4 -1",
    "BABB 5 -2 -3 5 -4 7 -5 -6 3 6 -3 -4 2",
    "BACC 6 1 -3 3 4 3 -6 -3 6 5 -7 4 2",
    "AAAAB 6 0 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAABA 5 -1 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AABAA 6 0 0 4 3 2 -5 -6 4 -2 -3 7 6 -8",
    "AABAA 5 -1 0 3 -7 4 3 -5 -2 7 6 -3 1 6",
    "ABACC 7 1 -6 4 5 2 -8 5 6 9 5 8 -2 5 4 -6",
    "ABABB 10 2 0 4 6 9 5 8 -1 4 -1 7 4 -8",
    "ABBAB 10 2 0 5 1 4 -7 9 8 -1 -4 5 3 8",
    "BAABB 7 -1 0 10 -3 8 -5 -10 -7 -8 6 4 -10 -7 6 5 -2 -3",
    "BBABB 9 0 -3 7 7 6 -9 -10 1 4 7 -4 -1 6 -3 9 6 5",
    "AAAAAB 6 -1 -3 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAABA 9 2 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AABAAB 9 1 0 4 -9 -10 4 7 -4 -1 6 5 -2 5 -7 4 -8 -5 -9",
    "ABAAAB 9 1 0 3 -9 -10 7 -3 -4 -1 -5 8 6 -5 3 2 -5 -7 -9",
    "ABAAAC 9 2 0 4 2 5 -8 -9 -3 -4 7 6 -4 2 -8 6 5 -9 -10",
    "BAAAAB 9 1 0 3 -9 -10 7 -3 -4 -5 2 -1 8 6 -5 2 -5 -7 -9",
    "BAAAAC 5 -2 0 3 -7 4 3 -7 -4 -8 -5 11 10 -7 -8 6 3 2 11",
    "AABBAB 9 0 -3 8 11 10 2 -5 -6 9 8 7 -4 7 -5 2 -5 2 -6 10 9",
    "ABAAACA 6 -2 -3 8 -9 -12 6 -9 6 5 1 4 -8 -9 12 6 -4 -1 -9 -10 7 -4 -5",
    "AABACAB 9 0 -6 15 -11 13 -2 -3 -5 -7 12 10 9 8 6 4 -11 9 7 8 7 6 -9 12 5 -2",
    "ABAABAB 8 -2 -6 11 -5 2 -12 9 8 -5 -13 8 -10 7 6 9 8 -5 8 -2 -10 7 -4 -11 -12 -5",
    "ABACAAB 9 0 -6 9 5 -8 2 5 13 -11 -12 -8 -9 8 11 -5 8 7 6 -2 5 4 -9 -6 -10 -12",
};

// 3. Benchmark & (k, m) weak+weak cross-gap absorption seeds (all boundaries protected)
//    Format: "word e price fsz m_1 ... m_k"
static const char* const kBenchmarkCrossGapSeeds[] = {
    "MBAMA 3 0 0 -4 6 -1 -4 -5 3",
    "MAMCAMAMA 9 0 7 3 -6 11 10 -7 -8 -9 -4 7 -1 -4 -5 -8 11 9 7 6 3",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAAMAM 6 0 3 2 -5 -6 8 -5 -2 -6 -3 11 9 -6 -3 9 -6 -7 -10",
    "AAAAMAMA 8 0 12 11 8 -4 7 -10 1 -4 -5 8 -10 7 6 -4 -1 7 -4",
    "AAMAMA 4 0 4 -5 -6 3 2 6 4 -2 -3",
    "AAMAMA 6 0 4 3 2 -4 -6 -2 -3 6 5",
    "AMCAA 6 -3 4 -5 2 -5 -6 -2 -3 6",
    "MAMAMC 4 0 3 -4 -5 2 6 5 3 -1 -2",
    "MBAAAA 6 0 9 8 5 4 2 1 -6 5 -7 4 -4 -5 8",
    "MBAAAAA 6 -3 7 -8 -10 5 4 -7 1 4 -6 -7 5 10 -7 4 3 -8",
    "MCAAAAA 8 -3 8 8 -3 -4 7 -10 -5 7 6 -4 -1 7 -4 -5 10 8",
};

// 4. Unmarked Stage-1 seeds & bridges for general raw F=(0,0) (V<=0) and raw F=(3,0) (V<=+3)
//    synthesis (Equation (1096), including A Z_1 A Z_2 A with both interior cuts occupied!).
//    Format: "word e fsz m_1 ... m_k"
static const char* const kStage1UnmarkedSeeds[] = {
    "A 1 0",
    "B 2 0",
    "AB 0 3 1 2 2",
    "AB 1 5 1 -2 1 2 1",
    "AB 2 1 -2 2 2",
    "AB 3 2 1 1 -2",
    "AB 4 1 -2 -1 2",
    "AB 5 3 1 2 2",
    "BB 0 0 -3 -1",
    "BB 1 0 1 -3 -2 -3 -2",
    "BB 2 0 -1 3 3 1",
    "BB 3 1 -3 3 2",
    "BB 4 1 3 1",
    "BB 5 4 -3 -2 -3 -2 -3",
    "BB 6 0 -3 -1",
    "BC 0 5 1 -2 1 1 -2 3",
    "BC 1 0 -3 1 3",
    "BC 2 0 2 3 2 3",
    "BC 3 1 -1 -2 -3",
    "AAA 0 4 -3 -2 1 1 2",
    "AAA 1 0 3 3 2 2",
    "AAA 2 5 1 3 -1 3 -1",
    "AAA 3 0 2 -1 -3 -2",
    "AAB 0 3 -4 1 -2 -2",
    "AAB 1 3 -2 1 3 4",
    "AAB 2 1 -2 -3 2 4",
    "AAB 3 3 3 2 2 -2",
    "AAB 4 2 3 2 2 2",
    "AAB 5 1 3 -1 2 2",
    "AAB 6 4 3 2 -3 -4",
    "AAB 7 3 -4 1 -2 -2",
    "ABA 0 1 -2 -3 -1 4",
    "ABA 1 1 3 4 -3 2",
    "ABA 2 1 -2 4 -2 -3",
    "ABA 3 3 1 -4 1 4",
    "ABA 4 0 -1 4 -1 4",
    "ABA 5 6 1 1 3 -4 3 -1",
    "ABA 6 3 -2 -3 4 4",
    "ABA 7 1 -2 -3 -1 4",
    "ABB 0 3 -1 -5 -3 -1 2",
    "ABB 1 1 -5 -2 -5 -2",
    "ABB 2 2 3 -2 5 -3 2",
    "ABB 3 3 4 -2 -3 3 -2 -3",
    "ABB 4 2 1 -4 4 -1 4",
    "ABB 5 3 -5 3 -5 -1 4 -1",
    "ABB 6 3 1 4 -1 -1 3",
    "ABB 7 4 2 5 -4 -2",
    "ABB 8 3 -1 -5 -3 -1 2",
    "ABC 0 3 3 5 2 2 -1",
    "ABC 1 4 1 3 2 -1",
    "ABC 2 4 1 -3 1 3 -4",
    "ABC 3 4 -2 -3 1 -2 -3 -4",
    "ABC 4 2 5 2 -2 4 3",
    "ABC 5 4 -2 3 -5 3 3 1",
    "ABC 6 0 -1 -4 -2 4 3",
    "ABC 7 4 -2 3 5 5",
    "ABC 8 3 3 5 2 2 -1",
    "BAB 0 3 -5 -3 -1",
    "BAB 1 3 1 3 -5 -5 -4 -3",
    "BAB 2 5 -3 2 4 -3 1",
    "BAB 3 3 -5 2 1 5 4 -1",
    "BAB 4 3 4 3 3 -2 -3",
    "BAB 5 2 4 3 3 2",
    "BAB 6 1 5 1 1 3 -1",
    "BAB 7 4 -1 4 1 -5",
    "BAB 8 3 -5 -3 -1",
    "BAC 0 3 3 5 4 -1 -4",
    "BAC 1 4 1 3 -2 1",
    "BAC 2 3 3 -1 -2 -1 -4",
    "BAC 3 1 -3 -3 -4 2",
    "BAC 4 2 3 3 -2 -3 -4",
    "AAAA 0 2 3 4 2 3 -1 5",
    "AAAA 1 6 3 4 5 2 -1 -2 -4",
    "AAAA 2 2 -2 5 5 -2 5 -2",
    "AAAA 3 7 1 2 -5 2 -5 2 1",
    "AAAA 4 3 2 -4 3 -2 -5 -4",
    "BBAACBB 10 15 -6 3 16 13 12 10 8 -6 -7 -9 -11 -14 8 -11 9 9 8 -5 -2 11 -6 -3 14 11 9 8 -5 -6",
    "BBAABCB 10 13 -8 -9 -11 -14 6 -15 3 6 -8 12 -10 -11 9 -8 -8 -5 -6 11 -8 -9 14 12 -2 -3 11 -5 -6 -8",
    "BBAABBC 10 13 -6 13 3 10 -7 -8 -9 6 11 -14 12 -9 -10 9 8 -5 12 -6 11 8 15 14 -2 11 -3 8 -5 -6",
    "BBAABBB 10 13 -8 -9 -12 15 6 -13 -9 -14 3 6 12 -9 -10 -8 -8 -5 -6 11 -8 -9 14 12 -2 -3 -5 -6 11 -8",
    "BABBABB 12 13 13 11 8 5 3 -14 11 8 6 -15 11 9 -12 -5 8 6 -2 -4 7 11 10 8 6 3 14 11",
    "BABACCC 9 10 -8 5 3 -7 -11 -14 -11 -9 6 -9 -8 -5 -2 -9 12 -6 -3 15 11 14 -8 11 10 -5 -12 -7 -8 -10",
    "BABACCB 9 12 -8 -11 -14 -15 5 -8 -11 -12 3 -8 6 -9 10 -7 13 -15 -8 11 10 -13 9 6 4 -2 -3 -5 -7 -8",
    "BABACBC 9 11 -8 5 -11 -12 3 -8 -14 -9 -11 6 -8 -8 -9 11 11 14 13 -16 -5 -6 -2 -3 -8 -5 11 -8 -9 7",
    "BAACCBC 10 11 5 -8 -11 -12 -14 3 -11 -9 6 -9 -10 -7 10 9 -11 14 13 -16 8 6 11 9 5 -2 8 -3 6 5",
    "BAACCBB 12 13 5 -8 -9 -11 -12 3 6 -14 9 9 -11 -15 -12 7 6 5 -9 11 14 10 -2 -3 8 6 -11 5",
    "BAACCBB 10 15 -5 -8 16 -11 14 13 12 10 9 6 3 6 8 -11 8 8 11 8 -5 -2 14 -6 11 9 8 -3 -5 -7",
    "BAACBBC 9 11 -5 -8 -9 -11 6 -14 -11 -9 3 6 -9 10 13 9 8 12 -5 -6 11 9 -14 12 8 -15 -2 -3 -5 -7",
    "BAACBBB 9 19 -5 2 -8 -9 -11 -5 -12 -14 -6 9 2 -7 -8 5 -11 -15 -8 -12 -9 -8 -5 11 -9 14 11 -8 -2 -5",
    "BAABCBC 10 12 7 5 -8 3 13 -10 -11 6 8 -14 -11 8 9 8 12 -5 15 -6 11 14 8 -2 -3 11 -6 9 8 5",
    "BAABCBC 9 13 -5 -12 -12 10 -6 9 3 -14 -6 9 -11 8 7 -9 -9 12 15 11 14 8 -5 11 -2 -6 -3 9 8 -5",
    "BAABCBB 12 14 12 7 5 -8 3 11 -8 6 -9 -10 -14 -11 -15 -12 -5 8 11 -2 -5 8 -5 -3 14 11 8 5",
    "BAABCBB 10 16 -5 -6 3 -8 16 13 12 -9 -10 7 6 11 -14 12 -9 -10 8 11 8 14 11 -5 -6 9 8 -2 -3 -5",
    "BAAAACC 8 8 5 -8 -9 6 3 -12 -9 6 -7 10 9 8 6 -3 -4 2 13 12 -5 -7 -9 -10",
    "BAAAABC 8 9 -9 -10 -12 7 5 3 6 -9 7 9 -6 -7 5 -2 -8 -10 13 12 -3 -5 -7 -9",
    "BAAAABB 9 11 -9 -10 7 -12 5 3 -13 6 -9 -10 7 -6 -3 9 8 6 12 -4 1 -5 -7 -9",
    "AAABBCC 9 11 6 4 -7 -8 -10 -13 2 -10 5 8 8 -7 10 -7 -5 13 -2 -5 -8 -9 12 -15 11 10 7 4",
    "AAABBCB 9 15 -4 -5 -7 -8 -10 -13 -14 9 11 1 6 -9 -10 4 7 -7 10 13 8 8 11 -4 -1 10 7 -4",
    "AAABBCA 11 6 6 8 -13 -11 8 -11 -4 7 -4 -2 10 13 -6 8 7 4 11 10 7 -1 4 2",
    "AAABBCA 9 12 6 4 -7 2 -8 5 -10 14 -12 9 8 9 7 10 -5 -2 8 13 -5 8 11 10 7 4",
    "AAABBCA 8 12 -4 -5 2 -7 -8 -10 -13 -10 9 6 5 -7 -7 10 7 8 7 -5 13 11 10 7 -2 -4",
    "AAABBAA 9 10 6 4 2 -7 -8 5 -11 -12 -8 -9 -5 -6 9 8 -3 7 4 -2 12 11",
    "AAABBAA 7 10 -12 -4 9 -5 8 2 -5 8 6 6 9 8 -5 12 8 -2 11 10 7 -4",
    "AAABAAB 7 11 -11 -4 -12 9 -5 2 -6 8 7 7 5 9 8 -5 -2 8 -10 7 -11 -4",
    "AAABAAA 9 10 6 4 11 -7 2 10 -8 5 -8 -9 -6 -5 -2 8 -5 7 4 11",
    "AAAAABB 9 9 -8 -9 -11 -12 2 6 5 -8 -9 -7 -6 -3 -5 -7 -8 6 4 11 2 -8",
    "BABABB 9 11 -3 -4 -6 -8 -9 -11 7 5 -8 -12 -9 -6 8 11 -5 8 6 -2 -3",
    "BAACCC 7 7 -5 -8 3 5 -11 -8 5 9 8 -5 -2 -6 12 11 -3 9 8 -5 -7",
    "BAACBC 9 7 5 3 -8 -9 6 -11 -8 7 6 -9 11 10 -13 5 -2 -3 8 6 5",
    "BAACBC 7 10 -5 -8 -9 -11 2 6 5 2 -8 5 9 12 8 11 -5 8 -2 -5 -7",
    "BAABCC 9 9 -12 7 5 -8 3 -9 6 -12 -9 -5 -6 9 -2 -3 -6 12 9 8 5",
    "BAABCC 7 8 -5 -6 3 8 -11 9 -6 -7 9 8 12 11 -5 -2 -6 -3 9 8 -5",
    "BAABBC 9 11 -5 -6 3 -8 -9 -11 -12 10 7 6 -8 -5 -6 9 8 -2 12 -3 -5",
    "BAABBB 9 11 -5 -6 3 13 10 9 -6 9 -11 8 7 -5 -6 -2 -3 8 11 8 -5",
    "ABCCBA 10 10 10 8 5 -6 2 5 9 -12 10 8 6 4 9 -2 5 -8 12 9 6 4",
    "ABBCCA 7 9 -5 -6 -9 -12 1 -9 -7 4 -7 9 -7 -7 -4 -1 -5 12 10 9 -6 -7 4",
    "ABBCCA 6 11 1 -4 -6 1 -9 -12 -6 -9 4 4 -6 -8 -10 12 -9 -5 -6 -8 -11 4",
    "ABBCBA 10 10 10 5 8 7 2 5 -13 10 10 8 6 4 -2 5 9 8 -10 13 6 3",
    "ABACBB 9 10 5 -8 -9 6 -11 -12 2 5 -8 -9 -6 8 11 -5 8 6 -2 5 3",
    "ABAACC 6 7 -5 7 -10 2 8 -5 -6 -8 -8 11 10 -5 8 7 -2 -4 -5",
    "ABAACB 9 9 1 7 -10 -11 -4 -4 -5 8 7 -4 -1 7 -4 -5 10 8 7",
    "ABAACA 5 7 -7 1 -4 -10 7 8 -5 -7 -4 -1 10 -7 -8 -4 -5",
    "ABAABC 6 9 -7 -8 5 1 4 1 -10 -7 4 -7 -8 5 -4 -4 11 10 -7",
    "ABAABB 9 9 9 7 -10 5 -11 8 1 4 7 -4 7 -1 10 6 -4 -4 7",
    "ABAABA 9 8 5 2 8 -5 7 6 11 -9 4 -2 7 4 10 3 7",
    "ABAAAB 9 8 5 2 -7 5 10 10 8 8 5 8 -2 5 4 -6 -9",
    "AABCCA 6 9 3 -5 -8 3 2 -5 -12 -9 -6 9 12 8 7 -9 6 5 -2",
    "AABCBA 9 9 4 9 2 -5 8 -11 -5 8 7 6 -3 6 8 11 8 5 2",
    "AABBCA 6 9 -2 -3 8 -5 -11 -7 -8 6 4 -7 -8 11 -9 -9 6 5 -2",
    "AABBBA 9 9 4 2 -5 -6 -9 -9 -11 8 7 6 -3 6 8 11 8 5 2",
    "AABACC 6 8 -2 -3 -5 -7 -10 -7 6 4 -8 10 9 -6 -12 8 7 5 -2",
    "AABACB 6 8 -2 -3 -5 -7 -11 -8 6 4 9 -6 9 11 11 8 7 5 -2",
    "AABABC 9 5 9 7 -10 4 7 -5 7 4 5 -1 -2 -4 -6 -8 11 10 7",
    "AABABB 9 10 8 7 -10 -2 -11 5 -1 4 8 7 -5 7 -2 10 -4 7 6",
    "AABABA 9 5 8 7 -10 4 7 -5 -4 7 -4 -1 -2 -4 10 7 6",
    "AAABCB 9 7 6 4 -7 -10 -11 -8 -8 -4 7 10 -4 -1 -2 -5 8 7 4",
    "AAABBC 6 8 -4 -5 7 -10 8 2 -5 -6 9 8 -5 7 -2 -10 -11 7 -4",
    "AAABBB 9 10 6 4 2 -7 -8 -10 5 -11 8 8 -4 7 -4 -2 10 7 4",
    "AAABBB 6 9 -4 11 -9 -5 -10 7 2 -5 -6 9 8 -5 -2 7 -10 7 -4",
    "AAABBA 9 7 2 -5 -5 -8 -8 -10 7 -3 -4 7 -5 10 7 -4 2",
    "AAABBA 8 9 -4 9 7 5 -10 1 4 7 7 -4 -1 7 -4 -6 10 7",
    "AAABAB 9 7 10 9 6 2 5 -8 -8 -4 -4 -5 3 2 -6 9 8",
    "AAABAB 6 8 -4 -5 -9 2 -10 7 -5 -6 7 -5 -7 -2 9 8 7 -4",
    "AAABAA 6 8 -2 9 6 -3 5 -8 5 4 -5 -6 -2 9 7",
    "AAAABC 8 7 -2 -5 7 6 -9 3 6 -5 -5 -2 7 7 -4 10 9 6",
    "AAAABA 7 7 7 6 4 2 -9 7 5 6 9 -3 6 5 2",
    "AAAABA 6 7 7 -2 -5 -6 3 -9 -6 -5 -7 -2 9 -4 -6",
    "AAAAAB 7 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAAB 6 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAAAA 6 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "BCACB 5 3 -4 -6 3 9 -6 9 8 -10 -11 7 5 -2 -3 -6",
    "BAAAC 6 4 3 -5 -7 4 -4 7 6 -8 5 3 1",
    "BAAAB 9 4 3 -6 8 7 3 2 -4 7",
    "BAAAB 6 5 3 8 -6 -7 4 -4 7 6 5 3 1",
    "AABCA 6 5 4 2 -5 -9 -6 6 9 -3 6 5 2",
    "AABBA 6 4 4 2 -5 -6 6 -3 6 9 8 5 2",
    "AABAA 6 5 8 3 2 -5 -6 4 -2 -3 7 6",
    "AABAA 5 4 -1 -7 4 3 6 5 -2 5 -7 -2",
    "AAABC 6 5 6 4 1 -7 4 -4 -5 8 7 -1 4",
    "AAABB 9 8 1 -3 4 9 7 4 -8 7 -1 4",
    "AAABA 6 5 2 -4 -5 -7 6 -3 -4 7 -4 2",
    "AAABA 5 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAAAB 6 7 -2 -4 7 -4 3 -5 -6 -3 6 1",
    "AAAAB 5 5 -1 -6 -7 4 3 6 5 -2 5 -2",
    "BACB 6 2 3 -6 -3 -4 7 -5 2 -5 8",
    "BABB 8 3 3 8 6 3 2 -4 6",
    "BABB 6 5 -3 -4 8 -5 -6 -3 -4 6 2",
    "BAAC 4 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAC 3 3 -5 2 1 -5 -6 4 -1",
    "BAAB 7 2 6 5 -1 -2 5 4 -1",
    "BAAB 6 4 -7 4 3 -6 -2 -3 -4 7",
    "ABAC 6 3 1 5 4 -3 5 4 -6 -1",
    "ABAB 6 3 -4 -5 -6 -2 5 4 -1 2",
    "ABAB 4 6 -1 -1 6 -4 -5 3 -4 -5",
    "AABC 6 7 7 4 3 6 2 -4 -5 -2",
    "AABB 7 3 2 7 5 2 2 -3 5",
    "AABB 6 4 3 3 -5 -6 -2 5 -2 1",
    "AABA 6 0 3 -1 3 -4 2 6 6",
    "BCB 6 4 6 5 3 -4 2 2",
    "BBC 6 2 -3 4 -2 -2 5 4",
    "BBB 6 3 -6 3 -6 -2 -2 5",
    "BBCC 6 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAABAC 9 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
};

static const char* const kStage1Bridges[] = {
    "ACC CA 3 5 3 -2 -9 -6 -3 -8 -5 -9 -2 8",
    "ACC A 3 2 -3 1 7 -4 7 -5 -1",
    "ACB A 6 5 4 4 2 -5 -6 -2 5 -6",
    "ABC A 6 3 -2 3 -6 -2 -3 6 4 4",
    "AC CA 6 3 -2 3 -6 -2 -5 6 4 3",
    "AC BA 6 5 4 4 2 -5 -6 -2 5 -6",
    "AB BA 6 4 -5 2 -4 -6 -2 5 4 -6",
    "AC A 3 2 -4 1 4 -1",
    "AB A 3 3 1 -4 1 4",
    "A CA 3 2 -4 1 4 -1",
    "A BA 3 3 1 -4 1 4",
};

// ============================================================================
// Verified Bank & Neutral Chart Synthesizers ((1096), Pure-Triple, & Guarded)
// ============================================================================

struct Stage1Bridge {
    string full, lw, rw;
    int e = 0, qf = 0, pr = 0, dc = 0;
    Chart191 ch;
};

struct VerifiedBank {
    map<pair<string, int>, FullChart> ma6_bank;       // 158 charts from 45 orbits (all cuts protected)
    map<pair<string, int>, FullChart> odd528_bank;    // 160 charts from 47 orbits (all cuts protected)
    map<pair<string, int>, FullChart> guarded_all;    // union of all boundary-protected phase-0 charts
    map<pair<string, int>, Chart191> stage1_unmarked; // general unmarked charts for (1096)
    map<pair<string, int>, int> stage1_pr;
    vector<Stage1Bridge> bridges;
};

bool valid_ma6_subword(const string& w) {
    if (static_cast<int>(w.size()) > 12) return false;
    char last_am = 0;
    int run_b = 0, run_c = 0, am_cnt = 0;
    for (char c : w) {
        if (c == 'A' || c == 'M') {
            if (last_am == c) return false;
            last_am = c;
            run_b = run_c = 0;
            ++am_cnt;
        } else if (c == 'B') {
            if (run_c > 0 || run_b >= 2) return false;
            ++run_b;
        } else if (c == 'C') {
            if (run_b > 0 || run_c >= 2) return false;
            ++run_c;
        } else {
            return false;
        }
    }
    return am_cnt <= 12;
}

VerifiedBank build_verified_bank() {
    VerifiedBank B;

    auto parse_5col = [](const char* line) -> FullChart {
        istringstream iss(line);
        string w;
        int e = 0, de = 0, pr = 0, fsz = 0;
        iss >> w >> e >> de >> pr >> fsz;
        vector<int> mvs;
        int m = 0;
        while (iss >> m) mvs.push_back(m);
        AGY23_REQUIRE(0 <= fsz && fsz <= static_cast<int>(mvs.size()));
        int n = word_w(w), qw = word_q(w);
        AGY23_REQUIRE(de == e - qw);
        Chart191 ch{perm_word(w), e, vector<int>(mvs.begin(), mvs.begin() + fsz),
                    vector<int>(mvs.begin() + fsz, mvs.end())};
        int v = verify_chart_191(ch, boundaries(w));
        AGY23_REQUIRE(v == pr);
        AGY23_REQUIRE(e % 3 == 0 || (n - e) % 3 == 0);
        return {w, n, qw, e, de, pr, std::move(ch)};
    };

    for (const char* line : kMA6Seeds45) {
        FullChart base = parse_5col(line);
        for (auto& dfc : dihedral_4_charts(base)) {
            int v = verify_chart_191(dfc.ch, boundaries(dfc.w));
            AGY23_REQUIRE(v == dfc.price);
            if (valid_ma6_subword(dfc.w)) {
                auto k = std::make_pair(dfc.w, dfc.e);
                if (!B.ma6_bank.count(k) || dfc.price < B.ma6_bank[k].price) B.ma6_bank[k] = dfc;
            }
            auto k = std::make_pair(dfc.w, dfc.e);
            if (!B.guarded_all.count(k) || dfc.price < B.guarded_all[k].price) B.guarded_all[k] = dfc;
        }
    }

    for (const char* line : kOdd528Seeds47) {
        FullChart base = parse_5col(line);
        for (auto& dfc : dihedral_4_charts(base)) {
            int v = verify_chart_191(dfc.ch, boundaries(dfc.w));
            AGY23_REQUIRE(v == dfc.price);
            auto k = std::make_pair(dfc.w, dfc.e);
            if (!B.odd528_bank.count(k) || dfc.price < B.odd528_bank[k].price) B.odd528_bank[k] = dfc;
            if (!B.guarded_all.count(k) || dfc.price < B.guarded_all[k].price) B.guarded_all[k] = dfc;
            if (!B.stage1_pr.count(k) || dfc.price < B.stage1_pr[k]) {
                B.stage1_unmarked[k] = dfc.ch;
                B.stage1_pr[k] = dfc.price;
            }
        }
    }

    for (const char* line : kBenchmarkCrossGapSeeds) {
        istringstream iss(line);
        string w;
        int e = 0, pr = 0, fsz = 0;
        iss >> w >> e >> pr >> fsz;
        vector<int> mvs;
        int m = 0;
        while (iss >> m) mvs.push_back(m);
        int n = word_w(w), qw = word_q(w);
        Chart191 ch{perm_word(w), e, vector<int>(mvs.begin(), mvs.begin() + fsz),
                    vector<int>(mvs.begin() + fsz, mvs.end())};
        AGY23_REQUIRE(verify_chart_191(ch, boundaries(w)) == pr);
        FullChart fc{w, n, qw, e, e - qw, pr, std::move(ch)};
        for (auto& dfc : dihedral_4_charts(fc)) {
            AGY23_REQUIRE(verify_chart_191(dfc.ch, boundaries(dfc.w)) == dfc.price);
            auto k = std::make_pair(dfc.w, dfc.e);
            if (!B.guarded_all.count(k) || dfc.price < B.guarded_all[k].price) B.guarded_all[k] = dfc;
        }
    }

    for (const char* line : kStage1UnmarkedSeeds) {
        istringstream iss(line);
        string w;
        int e = 0, fsz = 0;
        iss >> w >> e >> fsz;
        vector<int> mvs;
        int m = 0;
        while (iss >> m) mvs.push_back(m);
        int n = word_w(w), qw = word_q(w);
        Chart191 ch{perm_word(w), e, vector<int>(mvs.begin(), mvs.begin() + fsz),
                    vector<int>(mvs.begin() + fsz, mvs.end())};
        int pr = verify_chart_191(ch);
        FullChart fc{w, n, qw, e, e - qw, pr, std::move(ch)};
        for (auto& dfc : dihedral_4_charts(fc)) {
            int dpr = verify_chart_191(dfc.ch);
            auto k = std::make_pair(dfc.w, dfc.e);
            if (!B.stage1_pr.count(k) || dpr < B.stage1_pr[k]) {
                B.stage1_unmarked[k] = dfc.ch;
                B.stage1_pr[k] = dpr;
            }
        }
    }

    for (const char* line : kStage1Bridges) {
        istringstream iss(line);
        string lw, rw;
        int e = 0, fsz = 0;
        iss >> lw >> rw >> e >> fsz;
        vector<int> mvs;
        int m = 0;
        while (iss >> m) mvs.push_back(m);
        string full = lw + rw;
        int dc = word_w(lw), qf = word_q(full);
        Chart191 ch{perm_word(full), e, vector<int>(mvs.begin(), mvs.begin() + fsz),
                    vector<int>(mvs.begin() + fsz, mvs.end())};
        int pr = verify_chart_191(ch, {dc});
        AGY23_REQUIRE(pr <= 0);
        B.bridges.push_back({full, lw, rw, e, qf, pr, dc, std::move(ch)});
    }

    return B;
}

Chart191 build_pure_triple_neutral_chart(const VerifiedBank& B, const string& z) {
    if (z.empty()) return {};
    int qz = word_q(z);
    for (char c : z) AGY23_REQUIRE(c == 'B' || c == 'C');
    AGY23_REQUIRE(qz % 3 == 0);
    const auto& um = B.stage1_unmarked;
    if (z.size() >= 3 && (z.substr(0, 3) == "BBB" || z.substr(0, 3) == "CCC")) {
        int eh = (z.substr(0, 3) == "BBB") ? 6 : 3;
        Chart191 c1 = um.at({z.substr(0, 3), eh});
        if (z.size() == 3) return c1;
        Chart191 jt = join_two(c1, build_pure_triple_neutral_chart(B, z.substr(3)));
        AGY23_REQUIRE(verify_chart_191(jt) <= 0);
        return jt;
    }
    if (z.size() >= 2 && (z.substr(0, 2) == "BC" || z.substr(0, 2) == "CB")) {
        Chart191 c1 = um.at({z.substr(0, 2), 3});
        if (z.size() == 2) return c1;
        Chart191 jt = join_two(c1, build_pure_triple_neutral_chart(B, z.substr(2)));
        AGY23_REQUIRE(verify_chart_191(jt) <= 0);
        return jt;
    }
    if (z.size() >= 2 && (z.substr(z.size() - 2) == "BC" || z.substr(z.size() - 2) == "CB")) {
        Chart191 c2 = um.at({z.substr(z.size() - 2), 3});
        Chart191 jt = join_two(build_pure_triple_neutral_chart(B, z.substr(0, z.size() - 2)), c2);
        AGY23_REQUIRE(verify_chart_191(jt) <= 0);
        return jt;
    }
    auto it = um.find({z, qz});
    if (it != um.end() && verify_chart_191(it->second) <= 0) return it->second;

    int L = static_cast<int>(z.size());
    vector<map<int, Chart191>> dp(L + 1);
    dp[0][0] = {};
    for (int i = 0; i < L; ++i) {
        for (const auto& [ep, chp] : dp[i]) {
            int prp = (i == 0) ? 0 : verify_chart_191(chp);
            for (int ln = 1; ln <= min(7, L - i); ++ln) {
                string sub = z.substr(i, ln);
                for (int es = 0; es <= 3 * ln; es += 3) {
                    auto u_it = um.find({sub, es});
                    if (u_it == um.end()) continue;
                    int prs = verify_chart_191(u_it->second);
                    if (prp + prs > 3) continue;
                    Chart191 nxt = (i == 0) ? u_it->second : join_two(chp, u_it->second);
                    int et = ep + es;
                    if (!dp[i + ln].count(et) || verify_chart_191(nxt) < verify_chart_191(dp[i + ln][et]))
                        dp[i + ln][et] = std::move(nxt);
                }
            }
        }
    }
    AGY23_REQUIRE(dp[L].count(qz));
    Chart191 ans = dp[L][qz];
    AGY23_REQUIRE(verify_chart_191(ans) <= 0);
    return ans;
}

// General raw unmarked chart synthesizer (Equation (1096)):
//   F(word) = (0, 0) => V <= 0;   F(word) = (3, 0) => V <= +3 (even on A Z_1 A Z_2 A!).
Chart191 synthesize_raw_h_chart(const VerifiedBank& B, const string& word) {
    if (word.empty()) return {};
    auto [fa, fd] = fiber_f(word);
    AGY23_REQUIRE((fa == 0 || fa == 3) && fd == 0);
    int cap = (fa == 0) ? 0 : 3;
    int qw = word_q(word);
    int L = static_cast<int>(word.size());
    const auto& um = B.stage1_unmarked;

    // If pure-triple F=(0,0), fast direct builder:
    if (word.find('A') == string::npos) return build_pure_triple_neutral_chart(B, word);

    vector<vector<map<int, pair<int, Chart191>>>> sub_ch(L, vector<map<int, pair<int, Chart191>>>(L + 1));
    auto put_sub = [&](int i, int j, Chart191 ch) {
        int pr = verify_chart_191(ch);
        if (pr > 24) return;
        int e = ch.e;
        auto& mp = sub_ch[i][j];
        if (!mp.count(e) || pr < mp[e].first) mp[e] = {pr, std::move(ch)};
    };

    for (int ln = 1; ln <= min(7, L); ++ln) {
        for (int i = 0; i + ln <= L; ++i) {
            int j = i + ln;
            string sub = word.substr(i, ln);
            int ws = word_w(sub);
            for (int e = 0; e <= ws; ++e) {
                auto it = um.find({sub, e});
                if (it != um.end()) put_sub(i, j, it->second);
            }
            for (int k = i + 1; k < j; ++k) {
                for (const auto& [e1, p1] : sub_ch[i][k]) {
                    if (p1.first > 18) continue;
                    for (const auto& [e2, p2] : sub_ch[k][j]) {
                        if (can_join_strict(p1.second, p2.second)) {
                            Chart191 jt = join_two(p1.second, p2.second);
                            if (verify_chart_191(jt) <= 24) put_sub(i, j, std::move(jt));
                        }
                    }
                }
            }
        }
    }

    vector<vector<map<int, pair<int, Chart191>>>> seg_3(L, vector<map<int, pair<int, Chart191>>>(L + 1));
    for (int i = 0; i < L; ++i) {
        for (int j = i + 1; j <= min(L, i + 7); ++j) {
            for (const auto& [e, p] : sub_ch[i][j])
                if (e % 3 == 0) seg_3[i][j][e] = p;
        }
        for (const auto& br : B.bridges) {
            int ll = static_cast<int>(br.lw.size()), lr = static_cast<int>(br.rw.size());
            if (i + ll > L || word.compare(i, ll, br.lw) != 0) continue;
            int qmid = 0;
            for (int me = i + ll; me + lr <= L; ++me) {
                if (me > i + ll) {
                    char cm = word[me - 1];
                    if (cm != 'B' && cm != 'C') break;
                    qmid += letter_q(cm);
                }
                if (qmid % 3 == 0 && word.compare(me, lr, br.rw) == 0) {
                    int j = me + lr;
                    string z_mid = word.substr(i + ll, me - (i + ll));
                    Chart191 ch_br = z_mid.empty()
                                         ? br.ch
                                         : insert_many_191(br.ch, {{br.dc, build_pure_triple_neutral_chart(B, z_mid)}});
                    int pr = verify_chart_191(ch_br);
                    int e = ch_br.e;
                    if (!seg_3[i][j].count(e) || pr < seg_3[i][j][e].first)
                        seg_3[i][j][e] = {pr, std::move(ch_br)};
                }
            }
        }
    }

    vector<map<int, pair<int, Chart191>>> pref(L + 1);
    pref[0][0] = {0, {}};
    int q_pref = 0;
    for (int i = 0; i < L; ++i) {
        if (i > 0) q_pref += letter_q(word[i - 1]);
        for (const auto& [ep, pp] : pref[i]) {
            if (std::abs(ep - q_pref) > 6) continue;
            int prp = pp.first;
            for (int j = i + 1; j <= L; ++j) {
                for (const auto& [es, ps] : seg_3[i][j]) {
                    if (prp + ps.first > 48) continue;
                    Chart191 comb = (i == 0) ? ps.second : join_two(pp.second, ps.second);
                    int et = ep + es;
                    int npr = prp + ps.first;
                    if (!pref[j].count(et) || npr < pref[j][et].first)
                        pref[j][et] = {npr, std::move(comb)};
                }
            }
        }
    }
    AGY23_REQUIRE(pref[L].count(qw));
    Chart191 ans = pref[L][qw].second;
    AGY23_REQUIRE(verify_chart_191(ans) <= cap);
    return ans;
}

// Loop erasure on Z_6 x Z_3 (Equation (1099)):
// Decomposes `raw` into reduced simple path `red` + F=(0,0) decorations `decs[0..|red|]`,
// such that raw == decs[0] + red[0] + decs[1] + red[1] + ... + red[k-1] + decs[k]!
pair<string, vector<string>> loop_erase_z6z3(const string& raw) {
    string red;
    vector<string> decs(1, "");
    vector<pair<int, int>> states = {{0, 0}};
    map<pair<int, int>, int> first_pos;
    first_pos[{0, 0}] = 0;

    for (char ch : raw) {
        auto [a, d] = states.back();
        pair<int, int> ns = (ch == 'A') ? std::make_pair((a + 1) % 6, d)
                                        : std::make_pair(a, (d + (ch == 'B' ? 1 : 2)) % 3);
        red.push_back(ch);
        decs.push_back("");
        states.push_back(ns);
        auto it = first_pos.find(ns);
        if (it != first_pos.end()) {
            int p = it->second;
            string loop_str;
            for (int idx = p; idx < static_cast<int>(red.size()); ++idx) {
                loop_str.push_back(red[idx]);
                loop_str += decs[idx + 1];
            }
            for (int idx = p + 1; idx < static_cast<int>(states.size()) - 1; ++idx)
                first_pos.erase(states[idx]);
            red.resize(p);
            decs.resize(p + 1);
            states.resize(p + 1);
            decs[p] += loop_str;
        } else {
            first_pos[ns] = static_cast<int>(states.size()) - 1;
        }
    }
    // Verify exact reconstruction:
    string check = decs[0];
    for (size_t i = 0; i < red.size(); ++i) {
        check.push_back(red[i]);
        check += decs[i + 1];
    }
    AGY23_REQUIRE(check == raw);
    for (const string& z : decs)
        if (!z.empty()) AGY23_REQUIRE(fiber_f(z) == std::make_pair(0, 0));
    return {red, decs};
}

// Stage-A guarded restoration inside a strong (or non-AAA) simple odd F=(3,0) factor:
// Restores internal F=(0,0) erasures inside each protected tile of `red`, then joins!
bool try_build_strong_odd_chart(const VerifiedBank& B, const string& raw, Chart191& out_ch, int max_target_pr = -3) {
    AGY23_REQUIRE(fiber_f(raw) == std::make_pair(3, 0));
    auto le = loop_erase_z6z3(raw);
    const string& red = le.first;
    const vector<string>& decs = le.second;
    if (red == "AAA") return false;

    int L = static_cast<int>(red.size());
    int q_red = word_q(red);

    auto try_mode = [&](bool co_aligned) -> bool {
        // dp[i][e] = {price, vector_of_(sub_start, sub_len, FullChart)}
        struct StepRec { int i, len; FullChart fc; };
        vector<map<int, pair<int, vector<StepRec>>>> dp(L + 1);
        dp[0][0] = {0, {}};
        for (int i = 0; i < L; ++i) {
            for (const auto& [ep, pp] : dp[i]) {
                for (int ln = 1; i + ln <= L; ++ln) {
                    string sub = red.substr(i, ln);
                    int ws = word_w(sub);
                    for (int es = 0; es <= ws; ++es) {
                        if (!co_aligned && es % 3 != 0) continue;
                        if (co_aligned && (ws - es) % 3 != 0) continue;
                        auto it = B.odd528_bank.find({sub, es});
                        if (it == B.odd528_bank.end()) continue;
                        int npr = pp.first + it->second.price;
                        int et = ep + es;
                        if (!dp[i + ln].count(et) || npr < dp[i + ln][et].first) {
                            auto path = pp.second;
                            path.push_back({i, ln, it->second});
                            dp[i + ln][et] = {npr, std::move(path)};
                        }
                    }
                }
            }
        }
        auto it = dp[L].find(q_red);
        if (it == dp[L].end() || it->second.first > max_target_pr) return false;

        // Inflate each tile at its internal cuts with `decs`, then join!
        // Note: decs[0..L] has decs[k] BEFORE red[k] for k=0..L-1, and decs[L] AFTER red[L-1]!
        vector<Chart191> pieces;
        for (const auto& step : it->second.second) {
            vector<int> cuts = boundaries(step.fc.w);
            vector<pair<int, Chart191>> attach;
            for (int loc = 0; loc < step.len; ++loc) {
                const string& z = decs[step.i + loc];
                if (!z.empty()) attach.push_back({cuts[loc], synthesize_raw_h_chart(B, z)});
            }
            pieces.push_back(insert_many_191(step.fc.ch, std::move(attach)));
        }
        Chart191 acc = pieces[0];
        for (size_t k = 1; k < pieces.size(); ++k) acc = join_two(acc, pieces[k]);
        if (!decs[L].empty()) acc = join_two(acc, synthesize_raw_h_chart(B, decs[L]));
        AGY23_REQUIRE(verify_chart_191(acc) <= max_target_pr);
        out_ch = std::move(acc);
        return true;
    };

    if (try_mode(false)) return true;
    return try_mode(true);
}

// ============================================================================
// Suite 1: Boundary-State Law & Closed 3+3 Obstruction on MBAMAMAMCAMAMA
// ============================================================================

uint64_t pack_perm16(const vector<int>& p) {
    uint64_t r = 0;
    for (int x : p) r = (r << 4) | static_cast<uint64_t>(x);
    return r;
}

bool find_reduced_word16(
    const vector<int>& target,
    int inv,
    unordered_map<uint64_t, int8_t>& memo) {
    if (inv == 0) return true;
    int n = static_cast<int>(target.size());
    if (inv % 3 != 0 || n < 4 || n > 16) return false;
    uint64_t k = pack_perm16(target);
    auto it = memo.find(k);
    if (it != memo.end()) return it->second != 0;
    for (int i = 0; i <= n - 4; ++i) {
        int a = target[i], b = target[i + 1], c = target[i + 2], d = target[i + 3];
        if (d < a && d < b && d < c) {
            vector<int> prev = target;
            prev[i] = d; prev[i + 1] = a; prev[i + 2] = b; prev[i + 3] = c;
            if (find_reduced_word16(prev, inv - 3, memo)) {
                memo[k] = 1;
                return true;
            }
        }
        if (a > b && a > c && a > d) {
            vector<int> prev = target;
            prev[i] = b; prev[i + 1] = c; prev[i + 2] = d; prev[i + 3] = a;
            if (find_reduced_word16(prev, inv - 3, memo)) {
                memo[k] = 1;
                return true;
            }
        }
    }
    memo[k] = 0;
    return false;
}

map<int, int> exact_all_chart_pareto(const string& w, int max_side_moves, int price_cap, const vector<int>* custom_cuts = nullptr) {
    int n = word_w(w);
    vector<int> sig = perm_word(w);
    vector<int> raw_cuts = custom_cuts ? *custom_cuts : boundaries(w);
    vector<int> icuts;
    for (int c : raw_cuts)
        if (c > 0) icuts.push_back(c);
    int kc = static_cast<int>(icuts.size());

    struct Env {
        int len;
        array<int8_t, 10> l, r;
    };
    auto dom = [&](const Env& a, const Env& b) {
        if (a.len > b.len || (a.len & 1) != (b.len & 1)) return false;
        for (int i = 0; i < kc; ++i)
            if (a.r[i] > b.r[i] || a.l[i] < b.l[i]) return false;
        return true;
    };

    unordered_map<uint64_t, vector<Env>> fmap;
    vector<int> id(n);
    std::iota(id.begin(), id.end(), 0);
    Env e0{};
    e0.len = 0;
    for (int i = 0; i < kc; ++i) e0.l[i] = e0.r[i] = static_cast<int8_t>(icuts[i]);
    fmap[pack_perm16(id)].push_back(e0);

    vector<pair<vector<int>, Env>> cur_layer = {{id, e0}};
    for (int step = 1; step <= max_side_moves; ++step) {
        vector<pair<vector<int>, Env>> nxt_layer;
        for (const auto& [p, env] : cur_layer) {
            for (int pos = 1; pos <= n - 3; ++pos) {
                for (int sgn : {1, -1}) {
                    int mv = sgn * pos;
                    vector<int> np = p;
                    rot_linear_inplace(np, mv);
                    Env nenv = env;
                    nenv.len = step;
                    for (int i = 0; i < kc; ++i) {
                        nenv.l[i] = static_cast<int8_t>(step_cut(n, nenv.l[i], -1, mv));
                        nenv.r[i] = static_cast<int8_t>(step_cut(n, nenv.r[i], 1, mv));
                    }
                    uint64_t pk = pack_perm16(np);
                    auto& vec = fmap[pk];
                    bool skip = false;
                    for (const auto& old : vec)
                        if (dom(old, nenv)) { skip = true; break; }
                    if (skip) continue;
                    vec.erase(std::remove_if(vec.begin(), vec.end(), [&](const Env& o) { return dom(nenv, o); }), vec.end());
                    vec.push_back(nenv);
                    nxt_layer.push_back({std::move(np), nenv});
                }
            }
        }
        cur_layer = std::move(nxt_layer);
    }

    map<int, int> best;
    for (int e = 0; e <= n; ++e) {
        if (e % 3 != 0 && (n - e) % 3 != 0) continue;
        best[e] = 1000;
        for (const auto& [pk, fvec] : fmap) {
            vector<int> p(n);
            uint64_t tmp = pk;
            for (int i = n - 1; i >= 0; --i) {
                p[i] = static_cast<int>(tmp & 15ULL);
                tmp >>= 4;
            }
            vector<int> aft(n), q(n);
            for (int i = 0; i < n; ++i) aft[i] = sig[p[i]];
            int idx = 0;
            for (int i = e; i < n; ++i) q[idx++] = aft[i];
            for (int i = 0; i < e; ++i) q[idx++] = aft[i];
            auto it = fmap.find(pack_perm16(q));
            if (it == fmap.end()) continue;
            for (const auto& fe : fvec) {
                for (const auto& be : it->second) {
                    int pr = 3 * (fe.len + be.len) - e * (n - e);
                    if (pr >= best[e] || pr > price_cap) continue;
                    bool ok = true;
                    for (int i = 0; i < kc; ++i)
                        if (fe.r[i] > e + be.l[i] || fe.l[i] < e - n + be.r[i]) { ok = false; break; }
                    if (ok) best[e] = pr;
                }
            }
        }
    }
    return best;
}

map<int, int> exact_1100_min_price(
    const string& w,
    unordered_map<int, unordered_map<uint64_t, int8_t>>& memos) {
    int n = word_w(w);
    map<int, int> best;
    for (int e = 0; e <= n; ++e)
        if (e % 3 == 0 || (n - e) % 3 == 0) best[e] = 1000;
    if (n == 0) { best[0] = 0; return best; }
    vector<int> sig = perm_word(w);
    if (n < 4) {
        for (auto& kv : best) {
            int e = kv.first;
            vector<int> q(n);
            int idx = 0;
            for (int i = e; i < n; ++i) q[idx++] = sig[i];
            for (int i = 0; i < e; ++i) q[idx++] = sig[i];
            bool ok = true;
            for (int i = 0; i < n; ++i) if (q[i] != i) ok = false;
            if (ok) kv.second = -e * (n - e);
        }
        return best;
    }
    vector<int> cuts = boundaries(w);
    int k = static_cast<int>(w.size());
    struct GS { vector<int> s, t; int d_ip, d_iy; };
    vector<vector<GS>> gsplits(k);
    for (int g = 0; g < k; ++g) {
        int st = cuts[g], len = letter_w(w[g]);
        vector<int> el(len);
        std::iota(el.begin(), el.end(), st);
        for (int mask = 0; mask < (1 << len); ++mask) {
            vector<int> sp, tp;
            for (int i = 0; i < len; ++i) ((mask >> i) & 1 ? sp : tp).push_back(el[i]);
            vector<vector<int>> sps, tps;
            std::sort(sp.begin(), sp.end());
            do { sps.push_back(sp); } while (std::next_permutation(sp.begin(), sp.end()));
            std::sort(tp.begin(), tp.end());
            do { tps.push_back(tp); } while (std::next_permutation(tp.begin(), tp.end()));
            for (const auto& s1 : sps) {
                for (const auto& t1 : tps) {
                    vector<int> u_p = s1;
                    u_p.insert(u_p.end(), t1.begin(), t1.end());
                    vector<int> u_y;
                    for (int x : t1) u_y.push_back(sig[x]);
                    for (int x : s1) u_y.push_back(sig[x]);
                    int dip = 0, diy = 0;
                    for (int a = 0; a < len; ++a)
                        for (int b = a + 1; b < len; ++b) {
                            if (u_p[a] > u_p[b]) ++dip;
                            if (u_y[a] > u_y[b]) ++diy;
                        }
                    gsplits[g].push_back({s1, t1, dip, diy});
                }
            }
        }
    }
    vector<int> rem(k + 1, 0);
    for (int g = k - 1; g >= 0; --g) rem[g] = rem[g + 1] + letter_w(w[g]);

    int price_lim = (n <= 11) ? 6 : 3;
    for (auto& kv : best) {
        int e = kv.first;
        int& cur_best = kv.second;
        int cap_inv = e * (n - e) + price_lim;
        constexpr int INF_INV = 10000;
        vector<vector<int>> suf_min(k + 1, vector<int>(e + 1, INF_INV));
        suf_min[k][e] = 0;
        for (int g = k - 1; g >= 0; --g) {
            int cg = cuts[g];
            for (int sl = max(0, e - rem[g]); sl <= min(e, cg); ++sl) {
                int tl = cg - sl;
                int mv = INF_INV;
                for (const auto& sp : gsplits[g]) {
                    int ns = static_cast<int>(sp.s.size()), nt = static_cast<int>(sp.t.size());
                    if (sl + ns <= e && suf_min[g + 1][sl + ns] < INF_INV) {
                        int v = sp.d_ip + sp.d_iy + tl * ns + sl * nt + suf_min[g + 1][sl + ns];
                        if (v < mv) mv = v;
                    }
                }
                suf_min[g][sl] = mv;
            }
        }
        if (suf_min[0][0] > cap_inv) continue;

        vector<int> S, T;
        auto dfs = [&](auto& self, int g, int ip_cur, int iy_cur) -> void {
            int sl = static_cast<int>(S.size()), tl = static_cast<int>(T.size());
            int lim = min(cap_inv, e * (n - e) + cur_best - 1);
            if (ip_cur + iy_cur + suf_min[g][sl] > lim) return;
            if (g == k) {
                if (ip_cur % 3 != 0 || iy_cur % 3 != 0) return;
                int pr = ip_cur + iy_cur - e * (n - e);
                if (pr >= cur_best || pr > price_lim) return;
                vector<int> p = S;
                p.insert(p.end(), T.begin(), T.end());
                vector<int> y;
                y.reserve(n);
                for (int x : T) y.push_back(sig[x]);
                for (int x : S) y.push_back(sig[x]);
                if (!find_reduced_word16(p, ip_cur, memos[n])) return;
                if (!find_reduced_word16(y, iy_cur, memos[n])) return;
                cur_best = pr;
                return;
            }
            for (const auto& sp : gsplits[g]) {
                int ns = static_cast<int>(sp.s.size()), nt = static_cast<int>(sp.t.size());
                if (sl + ns > e) continue;
                int nip = ip_cur + sp.d_ip + tl * ns;
                int niy = iy_cur + sp.d_iy + sl * nt;
                int cur_lim = min(cap_inv, e * (n - e) + cur_best - 1);
                if (nip + niy + suf_min[g + 1][sl + ns] > cur_lim) continue;
                for (int x : sp.s) S.push_back(x);
                for (int x : sp.t) T.push_back(x);
                self(self, g + 1, nip, niy);
                for (int i = 0; i < ns; ++i) S.pop_back();
                for (int i = 0; i < nt; ++i) T.pop_back();
            }
        };
        dfs(dfs, 0, 0, 0);
    }
    return best;
}

void run_suite_1(const VerifiedBank& B) {
    cout << "[Suite 1] Verifying phase-0 #A-parity law, closed 3+3 split obstruction (+6) &\n"
         << "          open cross-seam resolution on (B^{3t+1}A, A, A, C^{3t+1}A, A, A)...\n";

    // 1. Phase-0 #A-parity law: V(W, e) === 3 * #A(W) (mod 6)
    for (const auto& [k, fc] : B.guarded_all) {
        int na = static_cast<int>(std::count(fc.w.begin(), fc.w.end(), 'A'));
        AGY23_REQUIRE(mod_pos(fc.price, 6) == mod_pos(3 * na, 6));
    }

    // 2. Closed 3+3 swap splits of MBAMAMAMCAMAMA
    const string bench = "MBAMAMAMCAMAMA";
    const int L = static_cast<int>(bench.size());
    const string dbl = bench + bench;
    set<string> subwords;
    vector<pair<string, string>> splits33;
    for (int i = 0; i < L; ++i) {
        for (int len = 1; len < L; ++len) {
            string p1 = dbl.substr(i, len);
            string p2 = dbl.substr(i + len, L - len);
            int a1 = static_cast<int>(std::count(p1.begin(), p1.end(), 'A'));
            int a2 = static_cast<int>(std::count(p2.begin(), p2.end(), 'A'));
            if (a1 == 3 && a2 == 3) {
                splits33.push_back({p1, p2});
                for (int s = 0; s < static_cast<int>(p1.size()); ++s)
                    for (int l = 1; s + l <= static_cast<int>(p1.size()); ++l) subwords.insert(p1.substr(s, l));
                for (int s = 0; s < static_cast<int>(p2.size()); ++s)
                    for (int l = 1; s + l <= static_cast<int>(p2.size()); ++l) subwords.insert(p2.substr(s, l));
            }
        }
    }
    AGY23_REQUIRE(splits33.size() == 34 && subwords.size() == 77);

    unordered_map<int, unordered_map<uint64_t, int8_t>> memos;
    map<string, map<int, int>> min_tab;
    for (const string& w : subwords) {
        min_tab[w] = exact_1100_min_price(w, memos);
        int n = word_w(w);
        if (n >= 4 && n <= 9) {
            auto pareto = exact_all_chart_pareto(w, (n <= 7) ? 3 : 4, 6);
            for (const auto& [e, v] : pareto) min_tab[w][e] = min(min_tab[w][e], v);
        }
        // Also merge any chart from guarded_all (e.g. non-reduced AMAMA@3, AMAMAM@3 at +3):
        for (int e = 0; e <= n; ++e) {
            auto it = B.guarded_all.find({w, e});
            if (it != B.guarded_all.end()) min_tab[w][e] = min(min_tab[w][e], it->second.price);
        }
    }
    // Unconditional check that AMAMA (w=8) and AMAMAM (w=9) have NO chart <= -3 across ALL moves (tot <= 5):
    for (string pw : {"AMAMA", "AMAMAM"}) {
        auto p5 = exact_all_chart_pareto(pw, 5, 0);
        for (const auto& [e, v] : p5) AGY23_REQUIRE(v > 0);
    }

    auto eval_half = [&](const string& p) {
        int m = static_cast<int>(p.size());
        vector<map<pair<int, int>, int>> dp(m + 1);
        dp[0][{0, 0}] = 0;
        for (int i = 0; i < m; ++i) {
            for (const auto& [st, cur] : dp[i]) {
                for (int l = 1; i + l <= m; ++l) {
                    string sub = p.substr(i, l);
                    int q = word_q(sub);
                    for (const auto& [e, pr] : min_tab[sub]) {
                        if (pr >= 500) continue;
                        auto nk = std::make_pair(st.first + (e - q), st.second | (e >= 3 ? 1 : 0));
                        int nv = cur + pr;
                        if (!dp[i + l].count(nk) || nv < dp[i + l][nk]) dp[i + l][nk] = nv;
                    }
                }
            }
        }
        return dp[m];
    };

    int min_33_sum = 1000, cnt_6 = 0, cnt_inf = 0;
    for (const auto& [p1, p2] : splits33) {
        auto d1 = eval_half(p1);
        auto d2 = eval_half(p2);
        int best = 1000;
        for (const auto& [k1, v1] : d1)
            for (const auto& [k2, v2] : d2)
                if (k1.first + k2.first == 3 && (k1.second | k2.second) == 1) best = min(best, v1 + v2);
        if (best == 1000) ++cnt_inf;
        else {
            min_33_sum = min(min_33_sum, best);
            if (best == 6) ++cnt_6;
        }
    }
    AGY23_REQUIRE(min_33_sum == 6 && cnt_6 + cnt_inf == 34);

    // 3. Open cross-seam resolution (MBAMA@3 + MAMCAMAMA@9) on (B^{3t+1}A, A, A, C^{3t+1}A, A, A) for t = 0..3:
    const Chart191& c_mbama = B.guarded_all.at({"MBAMA", 3}).ch;
    const Chart191& c_mamcamama = B.guarded_all.at({"MAMCAMAMA", 9}).ch;
    vector<int> turns_by_t;
    for (int t = 0; t <= 3; ++t) {
        string z_b(3 * t, 'B');
        string z_c(3 * t, 'C');
        Chart191 t1 = z_b.empty() ? c_mbama : insert_many_191(c_mbama, {{1, build_pure_triple_neutral_chart(B, z_b)}});
        Chart191 t2 = z_c.empty() ? c_mamcamama
                                  : insert_many_191(c_mamcamama, {{4, build_pure_triple_neutral_chart(B, z_c)}});
        string full = "M" + z_b + "B" + "AMAMAM" + z_c + "C" + "AMAMA";
        int n = word_w(full);
        int b = word_q(full) + 3;
        vector<int> moves = compose_circle_191(n, b, {t1, t2});
        vector<int> start = perm_word(full);
        for (int& x : start) x = (x + b) % n;
        vector<int> sorted = apply_circ(start, moves);
        for (int i = 0; i < n; ++i) AGY23_REQUIRE(sorted[i] == i);
        int charge = 3 * static_cast<int>(moves.size()) - b * (n - b);
        AGY23_REQUIRE(charge == 0 && static_cast<int>(moves.size()) == b_cap(n) - 1);
        turns_by_t.push_back(static_cast<int>(moves.size()));
    }
    AGY23_REQUIRE((turns_by_t == vector<int>{48, 147, 300, 507}));
    cout << "  Suite 1 PASSED: 34/34 closed 3+3 splits >= +6 (attained +6 on " << cnt_6
         << ", infeasible on " << cnt_inf << "); open 2+4 cross-seam replays = 48, 147, 300, 507 = B_N - 1.\n";
}

// ============================================================================
// Suite 2: Complete Closure of All 81,380,209 Twelve-Interval (MA)^6 Circuits
// ============================================================================

void run_suite_2(const VerifiedBank& B) {
    cout << "[Suite 2] Verifying 45-orbit (158-chart) (MA)^6 bank across ALL 81,380,209\n"
         << "          twelve-interval nonzero-residue circuits...\n";
    AGY23_REQUIRE(B.ma6_bank.size() == 158);

    struct TSpec { int de, price, wide; };
    struct TNode { int nxt[4] = {-1, -1, -1, -1}; vector<TSpec> specs; };
    vector<TNode> trie(1);
    set<string> single_ok;
    for (const auto& [k, fc] : B.ma6_bank) {
        if (fc.de == 3 && fc.price <= 0) single_ok.insert(fc.w);
        if (static_cast<int>(fc.w.size()) > 11) continue;
        int u = 0;
        for (char c : fc.w) {
            int id = ch_id(c);
            if (trie[u].nxt[id] == -1) {
                trie[u].nxt[id] = static_cast<int>(trie.size());
                trie.emplace_back();
            }
            u = trie[u].nxt[id];
        }
        trie[u].specs.push_back({fc.de, fc.price, fc.e >= 3 ? 1 : 0});
    }
    vector<bool> has_out(trie.size(), false);
    for (size_t u = 0; u < trie.size(); ++u)
        for (int c = 0; c < 4; ++c)
            if (trie[u].nxt[c] != -1) has_out[u] = true;

    constexpr int INF = 1000, DE_SHIFT = 10, DE_MAX = 24, WORDS = 82;
    using BMask = array<uint64_t, WORDS>;

    auto check_circle = [&](const string& core) -> bool {
        if (single_ok.count(core)) return true;
        int L = static_cast<int>(core.size());
        auto check_lin = [&](const string& s) -> bool {
            if (single_ok.count(s)) return true;
            int dp[40][DE_MAX][2];
            for (int i = 0; i <= L; ++i)
                for (int d = 0; d < DE_MAX; ++d) dp[i][d][0] = dp[i][d][1] = INF;
            dp[0][DE_SHIFT][0] = 0;
            for (int i = 0; i < L; ++i) {
                int u = 0;
                for (int j = i; j < L; ++j) {
                    u = trie[u].nxt[ch_id(s[j])];
                    if (u == -1) break;
                    for (const auto& sp : trie[u].specs) {
                        for (int d = 0; d < DE_MAX; ++d) {
                            int nd = d + sp.de;
                            if (nd < 0 || nd >= DE_MAX) continue;
                            for (int f = 0; f < 2; ++f) {
                                int cur = dp[i][d][f];
                                if (cur > 12) continue;
                                int nv = max(-12, cur + sp.price);
                                int nf = f | sp.wide;
                                if (nv < dp[j + 1][nd][nf]) dp[j + 1][nd][nf] = nv;
                            }
                        }
                    }
                }
            }
            return dp[L][DE_SHIFT + 3][1] <= 0;
        };
        if (check_lin(core)) return true;
        int lim = min(L - 1, 10);
        for (int r = 1; r <= lim; ++r)
            if (check_lin(core.substr(r) + core.substr(0, r))) return true;
        return false;
    };

    const string gaps[5] = {"", "B", "BB", "C", "CC"};
    const int gdel[5] = {0, 1, 2, 2, 1};
    const string half_skel = "MAMAMA";

    struct SEntry { int u, de, f, pr; };
    auto step_str = [&](const vector<SEntry>& st, const string& pc) -> vector<SEntry> {
        vector<SEntry> cur = st;
        for (char ch : pc) {
            int cid = ch_id(ch);
            vector<SEntry> nd;
            nd.reserve(cur.size() * 2 + 8);
            for (const auto& e : cur) {
                int v = trie[e.u].nxt[cid];
                if (v == -1) continue;
                for (const auto& sp : trie[v].specs) {
                    int nde = e.de + sp.de;
                    if (nde < -9 || nde > 12) continue;
                    int npr = max(-12, e.pr + sp.price);
                    if (npr > 12) continue;
                    nd.push_back({0, nde, e.f | sp.wide, npr});
                }
                if (has_out[v]) nd.push_back({v, e.de, e.f, e.pr});
            }
            if (nd.empty()) { cur.clear(); break; }
            std::sort(nd.begin(), nd.end(), [](const SEntry& a, const SEntry& b) {
                return tuple<int, int, int, int>(a.u, a.de, a.f, a.pr) <
                       tuple<int, int, int, int>(b.u, b.de, b.f, b.pr);
            });
            cur.clear();
            for (const auto& x : nd)
                if (cur.empty() || cur.back().u != x.u || cur.back().de != x.de || cur.back().f != x.f)
                    cur.push_back(x);
        }
        return cur;
    };

    vector<string> half_strs;
    vector<int> half_rems, pos_in_rem(15625, -1), idx_by_rem[3];
    vector<vector<SEntry>> left_states;
    half_strs.reserve(15625);
    half_rems.reserve(15625);
    left_states.reserve(15625);
    vector<uint8_t> active_u(trie.size(), 0);
    vector<int> active_u_list;

    auto dfs_l = [&](auto& self, int idx, int rem, const string& s, const vector<SEntry>& st) -> void {
        if (idx == 6) {
            int id = static_cast<int>(half_strs.size());
            half_strs.push_back(s);
            half_rems.push_back(rem);
            pos_in_rem[id] = static_cast<int>(idx_by_rem[rem].size());
            idx_by_rem[rem].push_back(id);
            left_states.push_back(st);
            for (const auto& e : st)
                if (!active_u[e.u]) { active_u[e.u] = 1; active_u_list.push_back(e.u); }
            return;
        }
        for (int v = 0; v < 5; ++v) {
            string pc = string(1, half_skel[idx]) + gaps[v];
            self(self, idx + 1, (rem + gdel[v]) % 3, s + pc, step_str(st, pc));
        }
    };
    dfs_l(dfs_l, 0, 0, "", {{0, 0, 0, 0}});

    vector<int> u_to_dense(trie.size(), -1);
    for (size_t i = 0; i < active_u_list.size(); ++i) u_to_dense[active_u_list[i]] = static_cast<int>(i);
    int NU = static_cast<int>(active_u_list.size());
    int NSTATES = NU * 22 * 2 * 9;
    auto state_id = [](int uid, int de, int f, int pr_idx) -> int {
        return ((uid * 22 + (de + 9)) * 2 + f) * 9 + pr_idx;
    };

    struct SparseTail { int8_t d, f, val; };
    vector<BMask> win_mask[3];
    for (int rr = 0; rr < 3; ++rr) {
        win_mask[rr].assign(NSTATES, BMask{});
        auto& wm = win_mask[rr];
        const auto& r_ids = idx_by_rem[rr];
        int nr = static_cast<int>(r_ids.size());
        for (int ri = 0; ri < nr; ++ri) {
            const string& rs = half_strs[r_ids[ri]];
            int R = static_cast<int>(rs.size());
            int suf_dp[20][DE_MAX][2];
            vector<SparseTail> sparse[20];
            for (int p = 0; p <= R; ++p)
                for (int d = 0; d < DE_MAX; ++d) suf_dp[p][d][0] = suf_dp[p][d][1] = INF;
            suf_dp[R][DE_SHIFT][0] = 0;
            sparse[R].push_back({static_cast<int8_t>(DE_SHIFT), 0, 0});

            for (int p = R - 1; p >= 0; --p) {
                int u = 0;
                for (int q = p; q < R; ++q) {
                    u = trie[u].nxt[ch_id(rs[q])];
                    if (u == -1) break;
                    if (trie[u].specs.empty() || sparse[q + 1].empty()) continue;
                    for (const auto& sp : trie[u].specs) {
                        for (const auto& st : sparse[q + 1]) {
                            int nd = st.d + sp.de;
                            if (nd < 0 || nd >= DE_MAX) continue;
                            int nv = max(-15, sp.price + static_cast<int>(st.val));
                            if (nv > 15) continue;
                            int nf = st.f | sp.wide;
                            if (nv < suf_dp[p][nd][nf]) suf_dp[p][nd][nf] = nv;
                        }
                    }
                }
                for (int d = 0; d < DE_MAX; ++d)
                    for (int f = 0; f < 2; ++f)
                        if (suf_dp[p][d][f] <= 15)
                            sparse[p].push_back({static_cast<int8_t>(d), static_cast<int8_t>(f),
                                                 static_cast<int8_t>(suf_dp[p][d][f])});
            }

            int w_idx = ri >> 6;
            uint64_t bit = 1ULL << (ri & 63);
            auto record_exact = [&](int uid, int r_de, int r_f, int r_pr) {
                int de_l = 3 - r_de;
                if (de_l < -9 || de_l > 12) return;
                int top = min(12, -r_pr);
                if (top < -12) return;
                int pr_idx = (top + 12) / 3;
                if (r_f == 1) {
                    wm[state_id(uid, de_l, 0, pr_idx)][w_idx] |= bit;
                    wm[state_id(uid, de_l, 1, pr_idx)][w_idx] |= bit;
                } else {
                    wm[state_id(uid, de_l, 1, pr_idx)][w_idx] |= bit;
                }
            };
            if (u_to_dense[0] != -1) {
                int uid0 = u_to_dense[0];
                for (const auto& st : sparse[0]) record_exact(uid0, st.d - DE_SHIFT, st.f, st.val);
            }
            for (int uid = 0; uid < NU; ++uid) {
                int u_st = active_u_list[uid];
                if (u_st == 0) continue;
                int u = u_st;
                int best_r[DE_MAX][2];
                vector<pair<int8_t, int8_t>> touched;
                for (int d = 0; d < DE_MAX; ++d) best_r[d][0] = best_r[d][1] = INF;
                for (int q = 0; q < R; ++q) {
                    u = trie[u].nxt[ch_id(rs[q])];
                    if (u == -1) break;
                    if (trie[u].specs.empty() || sparse[q + 1].empty()) continue;
                    for (const auto& sp : trie[u].specs) {
                        for (const auto& st : sparse[q + 1]) {
                            int nd = st.d + sp.de;
                            if (nd < 0 || nd >= DE_MAX) continue;
                            int nv = max(-15, sp.price + static_cast<int>(st.val));
                            if (nv > 15) continue;
                            int nf = st.f | sp.wide;
                            if (nv < best_r[nd][nf]) {
                                if (best_r[nd][nf] == INF) touched.push_back({static_cast<int8_t>(nd), static_cast<int8_t>(nf)});
                                best_r[nd][nf] = nv;
                            }
                        }
                    }
                }
                for (auto [d, f] : touched) record_exact(uid, d - DE_SHIFT, f, best_r[static_cast<int>(d)][static_cast<int>(f)]);
            }
        }
        for (int uid = 0; uid < NU; ++uid)
            for (int de_l = -9; de_l <= 12; ++de_l)
                for (int f_l = 0; f_l < 2; ++f_l)
                    for (int pidx = 7; pidx >= 0; --pidx) {
                        auto& dst = wm[state_id(uid, de_l, f_l, pidx)];
                        const auto& src = wm[state_id(uid, de_l, f_l, pidx + 1)];
                        for (int w = 0; w < WORDS; ++w) dst[w] |= src[w];
                    }
    }

    vector<BMask> solved_all(15625);
    for (int lid = 0; lid < 15625; ++lid) {
        int rr = (3 - half_rems[lid]) % 3;
        const auto& wm = win_mask[rr];
        BMask s{};
        for (const auto& e : left_states[lid]) {
            if ((e.pr + 12) % 3 != 0) continue;
            const auto& src = wm[state_id(u_to_dense[e.u], e.de, e.f, (e.pr + 12) / 3)];
            for (int w = 0; w < WORDS; ++w) s[w] |= src[w];
        }
        solved_all[lid] = s;
    }
    if (single_ok.count("MAMAMAMAMAMA")) solved_all[0][0] |= 1ULL;

    long long direct_u0 = 0, via_rot = 0, via_cc = 0;
    for (int lid = 0; lid < 15625; ++lid) {
        int rr = (3 - half_rems[lid]) % 3;
        const auto& r_ids = idx_by_rem[rr];
        int nr = static_cast<int>(r_ids.size());
        const BMask& s = solved_all[lid];
        for (int w = 0; w < WORDS; ++w) {
            int base_ri = w << 6;
            if (base_ri >= nr) break;
            uint64_t valid_bits = (base_ri + 64 <= nr) ? ~0ULL : ((1ULL << (nr - base_ri)) - 1ULL);
            uint64_t miss = (~s[w]) & valid_bits;
            int chunk = min(64, nr - base_ri);
            if (!miss) { direct_u0 += chunk; continue; }
            direct_u0 += chunk - __builtin_popcountll(miss);
            while (miss) {
                int b = __builtin_ctzll(miss);
                miss &= miss - 1;
                int ri = base_ri + b;
                int rid = r_ids[ri];
                int g[12];
                int tl = lid, tr = rid;
                for (int k = 5; k >= 0; --k) { g[k] = tl % 5; tl /= 5; }
                for (int k = 11; k >= 6; --k) { g[k] = tr % 5; tr /= 5; }
                bool rot_ok = false;
                for (int sh = 2; sh < 12; sh += 2) {
                    int nlid = 0, nrid = 0;
                    for (int k = 0; k < 6; ++k) nlid = nlid * 5 + g[(sh + k) % 12];
                    for (int k = 6; k < 12; ++k) nrid = nrid * 5 + g[(sh + k) % 12];
                    int nri = pos_in_rem[nrid];
                    if ((solved_all[nlid][nri >> 6] >> (nri & 63)) & 1ULL) { rot_ok = true; break; }
                }
                if (rot_ok) { ++via_rot; continue; }
                AGY23_REQUIRE(check_circle(half_strs[lid] + half_strs[rid]));
                ++via_cc;
            }
        }
    }
    AGY23_REQUIRE(direct_u0 + via_rot + via_cc == 81380209LL);
    cout << "  Suite 2 PASSED: 81,380,209 / 81,380,209 (100%) (MA)^6 cores verified at charge <= 0\n"
         << "    (direct u_0=0: " << direct_u0 << ", mark-rotations: " << via_rot
         << ", wrap-DP: " << via_cc << ").\n";
}

// ============================================================================
// Suite 3: 9-State H-Coset Quotient, AAA@3 Two-Cut Obstruction, & 529 Odd Paths
// ============================================================================

void run_suite_3(const VerifiedBank& B) {
    cout << "[Suite 3] Verifying 9-state (Z_6 x Z_3)/H quotient (249 paths), AAA@3 two-cut\n"
         << "          obstruction (V >= +15), & 528/528 non-AAA simple odd F=(3,0) paths...\n";
    AGY23_REQUIRE(B.odd528_bank.size() == 160);

    // 1. 9-state H-coset simple paths on Z_3 x Z_3
    vector<string> coset_paths;
    bool vis9[3][3] = {};
    vis9[0][0] = true;
    int max_len = 0, max_na = 0, max_w = 0;
    auto gen9 = [&](auto& self, int a3, int d3, const string& cur) -> void {
        coset_paths.push_back(cur);
        max_len = max(max_len, static_cast<int>(cur.size()));
        max_na = max(max_na, static_cast<int>(std::count(cur.begin(), cur.end(), 'A')));
        max_w = max(max_w, word_w(cur));
        const char lets[3] = {'A', 'B', 'C'};
        const int da[3] = {1, 0, 0};
        const int dd[3] = {0, 1, 2};
        for (int k = 0; k < 3; ++k) {
            int na = (a3 + da[k]) % 3, nd = (d3 + dd[k]) % 3;
            if (!vis9[na][nd]) {
                vis9[na][nd] = true;
                self(self, na, nd, cur + lets[k]);
                vis9[na][nd] = false;
            }
        }
    };
    gen9(gen9, 0, 0, "");
    AGY23_REQUIRE(coset_paths.size() == 249 && max_len == 8 && max_na == 6 && max_w == 22);

    // 2. Unconditional AAA@3 two-cut obstruction on S_6 (up to 6 total moves => V <= +9)
    vector<int> cut_02 = {0, 2}, cut_04 = {0, 4}, cut_024 = {0, 2, 4};
    auto p_02 = exact_all_chart_pareto("AAA", 6, 9, &cut_02);
    auto p_04 = exact_all_chart_pareto("AAA", 6, 9, &cut_04);
    auto p_024 = exact_all_chart_pareto("AAA", 6, 9, &cut_024);
    AGY23_REQUIRE(p_02[3] == 3 && p_04[3] == 3 && p_024[3] == 1000); // > +9 => >= +15 by parity!

    // 3. All 529 simple odd F=(3,0) paths on Z_6 x Z_3
    vector<string> odd529;
    bool vis18[6][3] = {};
    vis18[0][0] = true;
    auto gen18 = [&](auto& self, int a, int d, const string& cur) -> void {
        if (a == 3 && d == 0) {
            odd529.push_back(cur);
            return;
        }
        const char lets[3] = {'A', 'B', 'C'};
        const int da[3] = {1, 0, 0};
        const int dd[3] = {0, 1, 2};
        for (int k = 0; k < 3; ++k) {
            int na = (a + da[k]) % 6, nd = (d + dd[k]) % 3;
            if (!vis18[na][nd]) {
                vis18[na][nd] = true;
                self(self, na, nd, cur + lets[k]);
                vis18[na][nd] = false;
            }
        }
    };
    gen18(gen18, 0, 0, "");
    AGY23_REQUIRE(odd529.size() == 529);

    map<string, vector<pair<int, int>>> by_w3, by_wd;
    for (const auto& [k, fc] : B.odd528_bank) {
        if (fc.e % 3 == 0) by_w3[fc.w].push_back({fc.de, fc.price});
        if ((fc.n - fc.e) % 3 == 0) by_wd[fc.w].push_back({fc.de, fc.price});
    }
    auto best_lin = [](const string& y, const map<string, vector<pair<int, int>>>& mp) {
        int L = static_cast<int>(y.size());
        constexpr int INF = 1000, SH = 12, MX = 25;
        int dp[20][MX];
        for (int i = 0; i <= L; ++i)
            for (int d = 0; d < MX; ++d) dp[i][d] = INF;
        dp[0][SH] = 0;
        for (int i = 0; i < L; ++i) {
            for (int l = 1; i + l <= L; ++l) {
                auto it = mp.find(y.substr(i, l));
                if (it == mp.end()) continue;
                for (auto [de, pr] : it->second) {
                    for (int d = 0; d < MX; ++d) {
                        if (dp[i][d] > 30) continue;
                        int nd = d + de;
                        if (nd < 0 || nd >= MX) continue;
                        dp[i + l][nd] = min(dp[i + l][nd], max(-15, dp[i][d] + pr));
                    }
                }
            }
        }
        return dp[L][SH];
    };

    int ok_528 = 0, strong_460 = 0;
    for (const string& y : odd529) {
        if (y == "AAA") continue;
        int v = min(best_lin(y, by_w3), best_lin(y, by_wd));
        if (v <= 3) ++ok_528;
        if (v <= -3) ++strong_460;
    }
    AGY23_REQUIRE(ok_528 == 528 && strong_460 == 460);
    cout << "  Suite 3 PASSED: 249 H-coset paths (max #A=6, w=22); AAA@3 {0,2,4} >= +15;\n"
         << "    528/528 non-AAA odd paths guarded at V <= +3 (460 strong at V <= -3).\n";
}

// ============================================================================
// Suite 4: Weak+Weak Obstruction & Local 2-Swap / Cross-Gap Parity Absorption
// ============================================================================

void run_suite_4(const VerifiedBank& B) {
    cout << "[Suite 4] Verifying 18 zero-price 2-swap residue absorption tiles & (k, m) >= (0, 0)\n"
         << "          weak+weak benchmark family M B A^{3k+1} M A M A M C A^{3m+1} M A M A...\n";

    // 1. Verify all 18 permutations of {A,A,B}, {A,A,C}, {A,A,B,B}, {A,A,C,C} at V = 0!
    const vector<pair<string, int>> two_swap_18 = {
        {"AAB", 3},  {"ABA", 3},  {"BAA", 3},  {"AAC", 4},  {"ACA", 4},  {"CAA", 4},
        {"AABB", 4}, {"ABAB", 6}, {"ABBA", 4}, {"BAAB", 3}, {"BABA", 6}, {"BBAA", 4},
        {"AACC", 6}, {"ACAC", 4}, {"ACCA", 6}, {"CAAC", 3}, {"CACA", 4}, {"CCAA", 6},
    };
    for (const auto& [w, e] : two_swap_18) {
        auto it = B.odd528_bank.find({w, e});
        AGY23_REQUIRE(it != B.odd528_bank.end() && it->second.price == 0);
        AGY23_REQUIRE(verify_chart_191(it->second.ch, boundaries(w)) == 0);
    }

    // 2. Verify concrete B_36 = 109 obstruction at k = m = 1 (charge +6 => 110 > 109, charge 0 => 108 <= 109):
    AGY23_REQUIRE(b_cap(36) == 109 && (18 * 18 + 6) / 3 == 110 && (18 * 18 + 0) / 3 == 108);

    // 3. Constructive solver & physical S_N replay for sigma_{k, m} across all parities of (k, m) >= (0, 0):
    const Chart191& c_a6 = B.guarded_all.at({"AAAAAA", 6}).ch;
    const Chart191 c_aaa3 = B.stage1_unmarked.at({"AAA", 3});
    AGY23_REQUIRE(verify_chart_191(c_a6) == 0 && verify_chart_191(c_aaa3) == 3);

    auto solve_km = [&](int k, int m) -> pair<int, int> {
        string full = "MB" + string(3 * k + 1, 'A') + "MAMAMC" + string(3 * m + 1, 'A') + "MAMA";
        int n = word_w(full), b = word_q(full) + 3;
        int na = 3 * (k + m) + 6;
        int allowance = (na % 2 == 0) ? 0 : 3;

        auto make_a6_pow = [&](int pairs) -> Chart191 {
            Chart191 acc{};
            for (int i = 0; i < pairs; ++i) acc = (i == 0) ? c_a6 : join_two(acc, c_a6);
            return acc;
        };

        vector<Chart191> tiles;
        if (k == 0 || m == 0) {
            // Base (0, 0) + optional A^{3r} at cut 4 (inside MBAMA) or cut 5 (inside MAMCAMAMA):
            Chart191 t1 = B.guarded_all.at({"MBAMA", 3}).ch;
            Chart191 t2 = B.guarded_all.at({"MAMCAMAMA", 9}).ch;
            if (k > 0) {
                Chart191 ins = make_a6_pow(k / 2);
                if (k % 2 == 1) ins = ins.sig.empty() ? c_aaa3 : join_two(ins, c_aaa3);
                t1 = insert_many_191(t1, {{4, ins}});
            }
            if (m > 0) {
                Chart191 ins = make_a6_pow(m / 2);
                if (m % 2 == 1) ins = ins.sig.empty() ? c_aaa3 : join_two(ins, c_aaa3);
                t2 = insert_many_191(t2, {{7, ins}});
            }
            tiles = {t1, t2};
        } else if (k % 2 == 1 && m % 2 == 1) {
            // Base (1, 1): MBAAAA@6 + MAMAMC@4 + AAAAMAMA@8 (charge 0!)
            Chart191 t1 = B.guarded_all.at({"MBAAAA", 6}).ch;
            Chart191 t2 = B.guarded_all.at({"MAMAMC", 4}).ch;
            Chart191 t3 = B.guarded_all.at({"AAAAMAMA", 8}).ch;
            if (k > 1) t1 = insert_many_191(t1, {{4, make_a6_pow((k - 1) / 2)}});
            if (m > 1) t3 = insert_many_191(t3, {{0, make_a6_pow((m - 1) / 2)}});
            tiles = {t1, t2, t3};
        } else if (k % 2 == 0 && m % 2 == 0) {
            // Base (2, 2): MBAAAAA@6 (-3) + AAMAMA@4 (0) + MCAAAAA@8 (-3) + AAMAMA@6 (0) (charge -6!)
            Chart191 t1 = B.guarded_all.at({"MBAAAAA", 6}).ch;
            Chart191 t2 = B.guarded_all.at({"AAMAMA", 4}).ch;
            Chart191 t3 = B.guarded_all.at({"MCAAAAA", 8}).ch;
            Chart191 t4 = B.guarded_all.at({"AAMAMA", 6}).ch;
            if (k > 2) t1 = insert_many_191(t1, {{4, make_a6_pow((k - 2) / 2)}});
            if (m > 2) t3 = insert_many_191(t3, {{4, make_a6_pow((m - 2) / 2)}});
            tiles = {t1, t2, t3, t4};
        } else if (k % 2 == 0 && m % 2 == 1) {
            // Base (2, 1): M@0 + BAA@3 (0) + AAAAAMAM@6 (0) + AMCAA@6 (-3) + AAMAMA@6 (0) (charge -3!)
            Chart191 t0 = B.guarded_all.at({"M", 0}).ch;
            Chart191 t1 = B.odd528_bank.at({"BAA", 3}).ch;
            Chart191 t2 = B.guarded_all.at({"AAAAAMAM", 6}).ch;
            Chart191 t3 = B.guarded_all.at({"AMCAA", 6}).ch;
            Chart191 t4 = B.guarded_all.at({"AAMAMA", 6}).ch;
            if (k > 2) t2 = insert_many_191(t2, {{0, make_a6_pow((k - 2) / 2)}});
            if (m > 1) t4 = insert_many_191(t4, {{0, make_a6_pow((m - 1) / 2)}});
            tiles = {t0, t1, t2, t3, t4};
        } else {
            // (k odd >= 1, m even >= 2): insert one AAA@3 (+3) into Base (1, 1) + A^6 powers => charge +3!
            Chart191 t1 = B.guarded_all.at({"MBAAAA", 6}).ch;
            Chart191 t2 = B.guarded_all.at({"MAMAMC", 4}).ch;
            Chart191 t3 = B.guarded_all.at({"AAAAMAMA", 8}).ch;
            if (k > 1) t1 = insert_many_191(t1, {{4, make_a6_pow((k - 1) / 2)}});
            Chart191 ins_m = make_a6_pow((m - 2) / 2);
            ins_m = ins_m.sig.empty() ? c_aaa3 : join_two(ins_m, c_aaa3);
            t3 = insert_many_191(t3, {{0, ins_m}});
            tiles = {t1, t2, t3};
        }

        vector<int> moves = compose_circle_191(n, b, tiles);
        vector<int> start = perm_word(full);
        for (int& x : start) x = (x + b) % n;
        vector<int> sorted = apply_circ(start, moves);
        for (int i = 0; i < n; ++i) AGY23_REQUIRE(sorted[i] == i);
        int charge = 3 * static_cast<int>(moves.size()) - b * (n - b);
        AGY23_REQUIRE(charge <= allowance && static_cast<int>(moves.size()) <= b_cap(n));
        return {static_cast<int>(moves.size()), charge};
    };

    auto [t11, c11] = solve_km(1, 1);
    AGY23_REQUIRE(t11 == 108 && c11 == 0);
    for (auto [k, m] : vector<pair<int, int>>{{0, 0}, {1, 0}, {0, 1}, {1, 1}, {2, 1}, {1, 2}, {2, 2}, {3, 2}, {3, 3}, {4, 4}}) {
        solve_km(k, m);
    }
    cout << "  Suite 4 PASSED: 18/18 2-swap residue tiles at V=0; (k,m)=(1,1) achieves 108 <= 109 = B_36\n"
         << "    (charge 0, beating black-box 110); all 10 (k,m) test boards physically sorted on S_N.\n";
}

// ============================================================================
// Suite 5: Two-Stage (121) + (1096) Six-Swap Absorption & Physical S_N Replays
// ============================================================================

// Reconstructs an explicit route (origin, tiles) for ANY (MA)^6 12-interval core!
pair<int, vector<FullChart>> find_ma6_route(const VerifiedBank& B, const string& core) {
    int L = static_cast<int>(core.size());
    for (int origin = 0; origin < L; ++origin) {
        string s = core.substr(origin) + core.substr(0, origin);
        auto it_single = B.ma6_bank.find({s, word_q(s) + 3});
        if (it_single != B.ma6_bank.end() && it_single->second.price <= 0)
            return {origin, {it_single->second}};

        vector<map<pair<int, int>, pair<int, vector<FullChart>>>> dp(L + 1);
        dp[0][{0, 0}] = {0, {}};
        for (int i = 0; i < L; ++i) {
            for (const auto& [st, cur] : dp[i]) {
                if (cur.first > 12) continue;
                for (int ln = 1; ln <= min(11, L - i); ++ln) {
                    string sub = s.substr(i, ln);
                    int ws = word_w(sub);
                    for (int e = 0; e <= ws; ++e) {
                        auto it = B.ma6_bank.find({sub, e});
                        if (it == B.ma6_bank.end()) continue;
                        const FullChart& fc = it->second;
                        int nde = st.first + fc.de;
                        if (nde < -9 || nde > 12) continue;
                        int npr = cur.first + fc.price;
                        if (npr > 12) continue;
                        auto nk = std::make_pair(nde, st.second | (fc.e >= 3 ? 1 : 0));
                        if (!dp[i + ln].count(nk) || npr < dp[i + ln][nk].first) {
                            auto path = cur.second;
                            path.push_back(fc);
                            dp[i + ln][nk] = {npr, std::move(path)};
                        }
                    }
                }
            }
        }
        auto it_end = dp[L].find({3, 1});
        if (it_end != dp[L].end() && it_end->second.first <= 0)
            return {origin, it_end->second.second};
    }
    AGY23_REQUIRE(false);
    return {0, {}};
}

// Replay a general (MA)^6 core decorated with:
//   - arbitrary even-neutral F=(0,0) strings at any cut `0..L-1`, AND
//   - any list of paired six-swap absorptions `(cut1, raw_Y1, cut2, raw_Y2)` where `raw_Y1` has a
//     strong reduced path (Stage A guarded V <= -3) and `raw_Y2` is an ARBITRARY raw F=(3,0) word
//     (Stage B direct (1096) V <= +3, EVEN when raw_Y2 = Z_0 A Z_1 A Z_2 A Z_3 has BOTH cuts occupied!)!
void verify_six_swap_absorption_board(
    const VerifiedBank& B,
    const string& core,
    const map<int, string>& even_decorations,
    const vector<tuple<int, string, int, string>>& paired_odd_absorptions) {
    int L = static_cast<int>(core.size());
    auto [origin, route] = find_ma6_route(B, core);

    // Build combined neutral chart per core cut `0..L-1`:
    map<int, vector<Chart191>> charts_at_cut;
    map<int, string> words_at_cut;

    for (const auto& [pos, z] : even_decorations) {
        if (z.empty()) continue;
        AGY23_REQUIRE(fiber_f(z) == std::make_pair(0, 0));
        charts_at_cut[pos % L].push_back(synthesize_raw_h_chart(B, z));
        words_at_cut[pos % L] += z;
    }

    for (const auto& [c1, y1, c2, y2] : paired_odd_absorptions) {
        Chart191 ch1;
        AGY23_REQUIRE(try_build_strong_odd_chart(B, y1, ch1, -3));
        Chart191 ch2 = synthesize_raw_h_chart(B, y2);
        AGY23_REQUIRE(verify_chart_191(ch1) <= -3 && verify_chart_191(ch2) <= 3);
        charts_at_cut[c1 % L].push_back(std::move(ch1));
        words_at_cut[c1 % L] += y1;
        charts_at_cut[c2 % L].push_back(std::move(ch2));
        words_at_cut[c2 % L] += y2;
    }

    // Merge multiple charts at the same cut via `join_two` (all have 3|w and 3|e!):
    map<int, Chart191> merged_cut_chart;
    for (auto& [pos, vec] : charts_at_cut) {
        Chart191 acc = vec[0];
        for (size_t k = 1; k < vec.size(); ++k) acc = join_two(acc, vec[k]);
        merged_cut_chart[pos] = std::move(acc);
    }

    int cursor = origin;
    vector<Chart191> inflated_tiles;
    for (const FullChart& fc : route) {
        vector<int> cuts = boundaries(fc.w);
        vector<pair<int, Chart191>> attach;
        for (size_t loc = 0; loc < fc.w.size(); ++loc) {
            int gpos = (cursor + static_cast<int>(loc)) % L;
            auto it = merged_cut_chart.find(gpos);
            if (it != merged_cut_chart.end()) attach.push_back({cuts[loc], it->second});
        }
        inflated_tiles.push_back(insert_many_191(fc.ch, std::move(attach)));
        cursor += static_cast<int>(fc.w.size());
    }

    string full;
    for (int i = 0; i < L; ++i) {
        auto it = words_at_cut.find(i);
        if (it != words_at_cut.end()) full += it->second;
        full.push_back(core[i]);
    }
    int n = word_w(full);
    int b = word_q(full) + 3;
    int shift = 0;
    for (int i = 0; i < origin; ++i) {
        auto it = words_at_cut.find(i);
        if (it != words_at_cut.end()) shift += word_w(it->second);
        shift += letter_w(core[i]);
    }

    vector<int> moves = shift_word(n, shift, compose_circle_191(n, b, inflated_tiles));
    vector<int> start = perm_word(full);
    for (int& x : start) x = (x + b) % n;
    vector<int> sorted = apply_circ(start, moves);
    for (int i = 0; i < n; ++i) AGY23_REQUIRE(sorted[i] == i);

    int na = static_cast<int>(std::count(full.begin(), full.end(), 'A'));
    int charge = 3 * static_cast<int>(moves.size()) - b * (n - b);
    AGY23_REQUIRE(na % 2 == 0 && charge <= 0 && static_cast<int>(moves.size()) <= b_cap(n));
}

void run_suite_5(const VerifiedBank& B) {
    cout << "[Suite 5] Running two-stage (121)+(1096) six-swap absorption & end-to-end S_N replays...\n";

    // 1. Construct explicit 3, 4, 6, 8, 10, 12 nonzero-residue (MA)^6 cores + hard
    //    both-interior-cuts-occupied A Z_1 A Z_2 A six-swap absorptions!
    auto build_core12 = [](const array<string, 12>& g) {
        string s;
        int d = 0;
        for (int i = 0; i < 12; ++i) {
            s.push_back((i % 2 == 0) ? 'M' : 'A');
            s += g[i];
            for (char c : g[i]) d = (d + (c == 'B' ? 1 : 2)) % 3;
        }
        AGY23_REQUIRE(d == 0);
        return s;
    };

    vector<string> explicit_cores = {
        build_core12({"B", "", "B", "", "B", "", "", "", "", "", "", ""}),               // 3 nonzero
        build_core12({"", "", "", "B", "", "C", "", "", "", "B", "", "C"}),              // 4 nonzero (MAMAMBAC^2)
        build_core12({"", "", "B", "B", "", "", "", "C", "", "C", "", ""}),              // 4 nonzero (MAMABMBAMAMCAMAC)
        build_core12({"", "", "", "BB", "", "BB", "CC", "", "CC", "", "", ""}),          // 4 double nonzero
        build_core12({"B", "C", "B", "C", "B", "C", "", "", "", "", "", ""}),            // 6 nonzero
        build_core12({"B", "B", "B", "C", "C", "C", "BB", "CC", "", "", "", ""}),        // 8 nonzero
        build_core12({"B", "C", "BB", "CC", "B", "C", "BB", "CC", "B", "C", "", ""}),    // 10 nonzero
        build_core12({"B", "C", "BB", "CC", "B", "C", "BB", "CC", "B", "C", "BB", "CC"}) // ALL 12 nonzero!
    };

    // Build verified strong_pool programmatically from odd529 (guaranteed F=(3,0) & V<=-3!):
    vector<string> strong_pool;
    {
        bool vis18[6][3] = {};
        vis18[0][0] = true;
        auto gen_s = [&](auto& self, int a, int d, const string& cur) -> void {
            if (strong_pool.size() >= 25) return;
            if (a == 3 && d == 0) {
                Chart191 tmp;
                if (try_build_strong_odd_chart(B, cur, tmp, -3)) strong_pool.push_back(cur);
                return;
            }
            const char lets[3] = {'A', 'B', 'C'};
            const int da[3] = {1, 0, 0};
            const int dd[3] = {0, 1, 2};
            for (int k = 0; k < 3; ++k) {
                int na = (a + da[k]) % 6, nd = (d + dd[k]) % 3;
                if (!vis18[na][nd]) {
                    vis18[na][nd] = true;
                    self(self, na, nd, cur + lets[k]);
                    vis18[na][nd] = false;
                }
            }
        };
        gen_s(gen_s, 0, 0, "");
        AGY23_REQUIRE(strong_pool.size() == 25);
    }

    // Helper to splice an F=(0,0) loop `z` into a strong path `s_base` at the end (or valid cut)
    // while verifying that left-to-right loop erasure still reduces to a strong odd path!
    auto make_decorated_strong = [&](const string& s_base, const string& z, int pref_pos) -> string {
        for (int shift = 0; shift <= static_cast<int>(s_base.size()); ++shift) {
            int p = (pref_pos + shift) % (static_cast<int>(s_base.size()) + 1);
            string cand = s_base.substr(0, p) + z + s_base.substr(p);
            Chart191 tmp;
            if (try_build_strong_odd_chart(B, cand, tmp, -3)) return cand;
        }
        return z + s_base; // z at pos 0 always erases z first and leaves s_base intact!
    };

    int replay_cnt = 0;
    for (const string& core : explicit_cores) {
        // (a) Pure core + F=(0,0) decorations
        verify_six_swap_absorption_board(B, core, {{0, "BC"}, {3, "BBB"}, {7, "CBBC"}}, {});
        ++replay_cnt;

        // (b) 12-swap board: Strong Y_1 (with internal F=(0,0) erasures!) + Weak Y_2 = A Z_1 A Z_2 A
        //     where BOTH interior cuts of AAA are occupied (Z_1 = "BC", Z_2 = "BBB")!
        string y1_b = make_decorated_strong(strong_pool[0], "BC", 2);
        verify_six_swap_absorption_board(
            B,
            core,
            {{1, "BC"}},
            {{2, y1_b, 9, "A" "BC" "A" "BBB" "A"}});
        ++replay_cnt;

        // (c) 18-swap board: TWO absorbed 6-swap groups at distinct cuts (including 6-swap Z_1 inside AAA!)
        string y1_c1 = make_decorated_strong(strong_pool[3], "CB", 2);
        string y1_c2 = make_decorated_strong(strong_pool[7], "BBB", 1);
        verify_six_swap_absorption_board(
            B,
            core,
            {{0, "CCC"}},
            {{2, y1_c1, 5, "A" "AAAAAA" "A" "BC" "A"},
             {8, y1_c2, 11, "BC" "A" "CB" "A" "BBB" "A"}});
        ++replay_cnt;
    }

    // 2. 100 deterministic pseudo-random multi-residue six-mark boards with random F=(0,0) decorations
    //    and random paired strong+weak six-swap absorptions!
    const string gaps[5] = {"", "B", "BB", "C", "CC"};
    const int gdel[5] = {0, 1, 2, 2, 1};
    const vector<string> raw_weak_pool = {
        "AAA",
        "AABCA",
        "A" "BC" "A" "CB" "A",
        "A" "BBB" "A" "CCC" "A",
        "BC" "A" "BCBC" "A" "BBB" "A" "CB",
        "AAABBB",
        "AAACCC"
    };
    const vector<string> even_pool = {"", "BC", "CB", "BBB", "CCC", "BCBC", "AAAAAA"};

    std::mt19937_64 rng(2026120123ULL);
    for (int t = 0; t < 100; ++t) {
        array<string, 12> g;
        int rem = 0, nz = 0;
        for (int i = 0; i < 11; ++i) {
            int v = static_cast<int>(rng() % 5);
            g[i] = gaps[v];
            rem = (rem + gdel[v]) % 3;
            if (v != 0) ++nz;
        }
        if (nz < 3) {
            g[0] = "B"; g[1] = "B"; g[2] = "B";
            rem = 0;
            for (int i = 0; i < 11; ++i)
                for (char ch : g[i]) rem = (rem + (ch == 'B' ? 1 : 2)) % 3;
        }
        int need = (3 - rem) % 3;
        vector<int> cands;
        for (int v = 0; v < 5; ++v)
            if (gdel[v] == need) cands.push_back(v);
        g[11] = gaps[cands[rng() % cands.size()]];
        string core = build_core12(g);
        int L = static_cast<int>(core.size());

        map<int, string> edecs;
        for (int k = 0; k < 3; ++k) {
            int pos = static_cast<int>(rng() % L);
            edecs[pos] += even_pool[rng() % even_pool.size()];
        }

        int ngroups = 1 + static_cast<int>(rng() % 2); // 1 or 2 absorbed 6-swap groups (12 or 18 swaps total!)
        vector<tuple<int, string, int, string>> pairs;
        for (int k = 0; k < ngroups; ++k) {
            string s_base = strong_pool[rng() % strong_pool.size()];
            int ins_at = static_cast<int>(rng() % (s_base.size() + 1));
            string y1 = make_decorated_strong(s_base, even_pool[rng() % even_pool.size()], ins_at);
            string y2 = raw_weak_pool[rng() % raw_weak_pool.size()];
            int c1 = static_cast<int>(rng() % L);
            int c2 = static_cast<int>(rng() % L);
            pairs.emplace_back(c1, y1, c2, y2);
        }
        verify_six_swap_absorption_board(B, core, edecs, pairs);
        ++replay_cnt;
    }

    cout << "  Suite 5 PASSED: " << replay_cnt << " multi-residue 6/12/18-swap physical S_N boards\n"
         << "    (3..12 nonzero intervals + two-cut A Z_1 A Z_2 A absorptions) sorted within B_N.\n";
}

} // namespace agy23

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::cout << "================================================================================\n"
              << "AGY-23 Verifier (C++17): Open Boundary States, (MA)^6 Closure & 6-Swap Absorption\n"
              << "================================================================================\n";
    auto bank = agy23::build_verified_bank();
    std::cout << "[Init] Verified " << bank.ma6_bank.size() << " (MA)^6 charts (45 orbits), "
              << bank.odd528_bank.size() << " odd-factor/2-swap charts (47 orbits),\n"
              << "       " << bank.guarded_all.size() << " total guarded charts, and "
              << bank.bridges.size() << " Stage-1 bridges.\n";

    agy23::run_suite_1(bank);
    agy23::run_suite_2(bank);
    agy23::run_suite_3(bank);
    agy23::run_suite_4(bank);
    agy23::run_suite_5(bank);

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "================================================================================\n"
              << "ALL 5 SUITES PASSED PERFECTLY in " << sec << "s.\n"
              << "================================================================================\n";
    return 0;
}
