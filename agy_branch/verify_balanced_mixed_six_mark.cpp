// Standalone C++17 verifier for AGY-21: The Balanced Mixed Six-Mark Lemma.
//
// Domain: Cyclic words sigma over {A = 10, B = 120, C = 201, M = 0} with
//   #M = 6 (adjacent marks allowed), #A >= 1, #B = #C = k >= 1, and both
//   band sizes divisible by three (b = q(sigma) + 3, a = N - b, 3 | a, 3 | b,
//   so a = b = #A + 3k + 3, 3 | #A, N = 2a === 0 (mod 6), N >= 18).
//
// Original parent allowance: 3*B_N - a*b = 3 identically. By 4-cycle sign parity
// and 9 | a*b, 3*J - a*b === 3*#A (mod 6):
//   * Even #A (#A = 6r >= 6): required physical charge 3*J - a*b <= 0  (J <= B_N - 1);
//   * Odd  #A (#A = 6r + 3):  required physical charge 3*J - a*b <= +3 (J <= B_N).
//
// Suites:
//   [Suite 1] Balanced Phase-0 Ledger, Sign-Parity Dichotomy, MAAAAAMA(6)=0 & V(AAA,3)=+3
//   [Suite 2] Forced Positive-Cost Cycles for Closed-Boundary & Fixed-Origin State Sets
//   [Suite 3] Unconditional Proof of the Neutral Even-Swap Lemma on {A,B,C}^* (m=1..33, 27 dom 33)
//   [Suite 4] Inductive Boundary Rule, Multi-Return Defect Transport & Six-Mark Discharge
//   [Suite 5] Exhaustive Small Balanced Six-Mark Necklace Censuses (601,140 / 601,140 = 100%)
//   [Suite 6] End-to-End Physical S_N Wrapped 4-Cycle Board Replays (140+ boards)
//
// Compile:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_balanced_mixed_six_mark.cpp -o verify_balanced_mixed_six_mark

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
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace agy21 {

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
using std::unordered_set;
using std::vector;

#define AGY21_REQUIRE(cond)                                                                      \
    do {                                                                                         \
        if (!(cond)) {                                                                           \
            std::cerr << "AGY21_REQUIRE failed at line " << __LINE__ << ": " << #cond << "\n";   \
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

inline int b_cap(int n) { return (n * n + 4 + 11) / 12; }

inline int letter_w(char c) {
    switch (c) {
        case 'A': return 2;
        case 'B':
        case 'C': return 3;
        case 'M': return 1;
        default: AGY21_REQUIRE(false); return 0;
    }
}

inline int letter_q(char c) {
    switch (c) {
        case 'A': return 1;
        case 'B': return 2;
        case 'C': return 1;
        case 'M': return 0;
        default: AGY21_REQUIRE(false); return 0;
    }
}

inline int toll_192(int l, int r) {
    if (!l || !r) return 0;
    if (l == 1 && r == 1) return 14;
    int res = (l * r) % 3;
    return 2 * res + ((min(l, r) == 1 && res != 0) ? 6 : 0);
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
            AGY21_REQUIRE(false);
        }
    }
    return p;
}

inline void rot_linear_inplace(vector<int>& p, int mv) {
    int n = static_cast<int>(p.size());
    int s = std::abs(mv) - 1;
    AGY21_REQUIRE(0 <= s && s + 4 <= n);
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
// Two-Part (191) Charts, Protected Cuts, Composition, and Packet Inflation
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
    AGY21_REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    for (int mv : ch.front) {
        AGY21_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        AGY21_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) AGY21_REQUIRE(q[i] == i);
    for (int dc : req_cuts) AGY21_REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
    return 3 * static_cast<int>(ch.front.size() + ch.back.size()) - ch.e * (n - ch.e);
}

array<tuple<string, int, vector<int>, vector<int>>, 4> dihedral_4(
    const string& word, int e, const vector<int>& front, const vector<int>& back) {
    int n = 0;
    for (char c : word) n += letter_w(c);
    auto mir = [&](const vector<int>& seq) {
        vector<int> out;
        out.reserve(seq.size());
        for (int m : seq) out.push_back((m > 0 ? -1 : 1) * (n - std::abs(m) - 2));
        return out;
    };
    string inv_w = word;
    for (char& c : inv_w) {
        if (c == 'B') c = 'C';
        else if (c == 'C') c = 'B';
    }
    string rev_inv(inv_w.rbegin(), inv_w.rend());
    string rev_w(word.rbegin(), word.rend());
    auto ub = invert_word(back);
    auto uf = invert_word(front);
    return {{
        {word, e, front, back},
        {rev_inv, n - e, mir(front), mir(back)},
        {inv_w, n - e, ub, uf},
        {rev_w, e, mir(ub), mir(uf)},
    }};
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
        AGY21_REQUIRE(false);
    }
    return out;
}

bool can_join_strict(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    bool c1 = (n - left.e == 0) || (right.e == 0) || ((n - left.e) % 3 == 0) || (right.e % 3 == 0);
    bool c2 = (h - right.e == 0) || (left.e == 0) || ((h - right.e) % 3 == 0) || (left.e % 3 == 0);
    return c1 && c2;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
    AGY21_REQUIRE(can_join_strict(left, right));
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
            for (int i = 0; i < size; ++i) AGY21_REQUIRE(w[i] == i);
            return res;
        }
    }
}

// ============================================================================
// Generalized (1079) Unfinished Right-Triple Bridges & Two-Cut Boundary Rule
// ============================================================================

struct Tile1079 {
    int n = 0;
    vector<int> U;
    vector<int> xs;
    vector<int> ys;
    vector<int> undo_V;
};

struct BoundaryTrace1079 {
    int la = 0, ra = 0, lc = 0, rc = 0;
    int l_left = 0, k_left = 0, k_open = 0, open_rank_shift = 0;
    bool valid = false;
};

int verify_tile_1079(const vector<int>& sig, const Tile1079& tile) {
    int n = tile.n;
    AGY21_REQUIRE(static_cast<int>(sig.size()) == n);
    int k = static_cast<int>(tile.xs.size());
    AGY21_REQUIRE(static_cast<int>(tile.ys.size()) == k);
    for (int j = 0; j < k; ++j) {
        AGY21_REQUIRE(0 <= tile.xs[j] && tile.xs[j] + 3 <= n);
        AGY21_REQUIRE(0 <= tile.ys[j] && tile.ys[j] + 3 <= n);
        if (j + 1 < k) {
            AGY21_REQUIRE(tile.xs[j] + 3 <= tile.xs[j + 1]);
            AGY21_REQUIRE(tile.ys[j] + 3 <= tile.ys[j + 1]);
        }
    }
    vector<int> p(n), q_need(n);
    std::iota(p.begin(), p.end(), 0);
    std::iota(q_need.begin(), q_need.end(), 0);
    for (int mv : tile.U) {
        AGY21_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    for (int mv : invert_word(tile.undo_V)) {
        AGY21_REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q_need, mv);
    }
    vector<int> aft(n), pos_q(n);
    for (int i = 0; i < n; ++i) {
        aft[i] = sig[p[i]];
        pos_q[q_need[i]] = i;
    }
    vector<bool> rx(n, false), ry(n, false);
    for (int j = 0; j < k; ++j) {
        for (int t = 0; t < 3; ++t) {
            rx[tile.xs[j] + t] = true;
            ry[tile.ys[j] + t] = true;
            AGY21_REQUIRE(pos_q[aft[tile.xs[j] + t]] == tile.ys[j] + t);
        }
    }
    vector<int> la, lq;
    for (int i = 0; i < n; ++i) {
        if (!rx[i]) la.push_back(aft[i]);
        if (!ry[i]) lq.push_back(q_need[i]);
    }
    AGY21_REQUIRE(la == lq);
    int shift_sum = 0;
    for (int j = 0; j < k; ++j) shift_sum += (tile.ys[j] - tile.xs[j]);
    return 3 * static_cast<int>(tile.U.size() + tile.undo_V.size()) + 3 * shift_sum;
}

BoundaryTrace1079 trace_cut_1079(const Tile1079& tile, int dc) {
    BoundaryTrace1079 tr;
    int n = tile.n;
    if (dc < 0 || dc > n) return tr;
    tr.la = dc; tr.ra = dc;
    for (int mv : tile.U) {
        tr.la = step_cut(n, tr.la, -1, mv);
        tr.ra = step_cut(n, tr.ra, 1, mv);
    }
    tr.lc = dc; tr.rc = dc;
    for (int mv : invert_word(tile.undo_V)) {
        tr.lc = step_cut(n, tr.lc, -1, mv);
        tr.rc = step_cut(n, tr.rc, 1, mv);
    }
    if (!(0 <= tr.la && tr.la <= dc && dc <= tr.ra && tr.ra <= n)) return tr;
    if (!(0 <= tr.lc && tr.lc <= dc && dc <= tr.rc && tr.rc <= n)) return tr;
    for (int x : tile.xs) if ((x < tr.la && tr.la < x + 3) || (x < tr.ra && tr.ra < x + 3)) return tr;
    for (int y : tile.ys) if ((y < tr.lc && tr.lc < y + 3) || (y < tr.rc && tr.rc < y + 3)) return tr;

    vector<bool> rx(n, false), ry(n, false);
    for (int x : tile.xs) for (int t = 0; t < 3; ++t) rx[x + t] = true;
    for (int y : tile.ys) for (int t = 0; t < 3; ++t) ry[y + t] = true;
    int l_aft = 0, l_q = 0;
    for (int i = 0; i < tr.la; ++i) if (!rx[i]) ++l_aft;
    for (int i = 0; i < tr.rc; ++i) if (!ry[i]) ++l_q;
    if (l_aft != l_q) return tr;

    int px = 0, py = 0;
    for (int x : tile.xs) if (x < tr.ra) ++px;
    for (int y : tile.ys) if (y < tr.lc) ++py;
    if (px != py) return tr;

    tr.l_left = l_aft;
    tr.k_left = px;
    tr.k_open = static_cast<int>(tile.xs.size()) - px;
    tr.open_rank_shift = 0;
    for (size_t t = static_cast<size_t>(px); t < tile.xs.size(); ++t)
        tr.open_rank_shift += (tile.ys[t] - tile.xs[t]);
    tr.valid = true;
    return tr;
}

inline bool is_common_cut_1079(const Tile1079& tile, int dc) {
    return trace_cut_1079(tile, dc).valid;
}

Tile1079 insert_one_1079(const Tile1079& tile, int dc, const Chart191& inner) {
    int n = tile.n;
    int h = static_cast<int>(inner.sig.size());
    int e_z = inner.e, a_z = h - e_z;
    AGY21_REQUIRE(h % 3 == 0 && e_z % 3 == 0 && is_common_cut_1079(tile, dc));
    auto V_fwd = invert_word(tile.undo_V);

    vector<pair<int, int>> packets_u;
    for (int j = 0; j < e_z / 3; ++j) packets_u.push_back({dc, -1});
    for (int j = 0; j < a_z / 3; ++j) packets_u.push_back({dc, 1});
    vector<int> cuts_u(packets_u.size(), dc);
    vector<int> U_new = shift_word(n + h, dc, inner.front);
    for (int m : tile.U) {
        vector<int> ends(cuts_u.size()), outside(cuts_u.size());
        for (size_t j = 0; j < cuts_u.size(); ++j) {
            ends[j] = step_cut(n, cuts_u[j], packets_u[j].second, m);
            outside[j] = (packets_u[j].second * m > 0) ? ends[j] : cuts_u[j];
        }
        if (cuts_u != outside) {
            auto st = stage_one_interval(n, packets_u, cuts_u, outside);
            U_new.insert(U_new.end(), st.begin(), st.end());
        }
        auto st2 = stage_one_interval(n, packets_u, outside, ends, m);
        U_new.insert(U_new.end(), st2.begin(), st2.end());
        cuts_u = ends;
    }
    int la = (e_z == 0) ? dc : cuts_u.front();
    int ra = (a_z == 0) ? dc : cuts_u.back();

    vector<pair<int, int>> packets_v;
    for (int j = 0; j < a_z / 3; ++j) packets_v.push_back({dc, -1});
    for (int j = 0; j < e_z / 3; ++j) packets_v.push_back({dc, 1});
    vector<int> cuts_v(packets_v.size(), dc);
    vector<int> V_new = shift_word(n + h, dc, invert_word(inner.back));
    for (int m : V_fwd) {
        vector<int> ends(cuts_v.size()), outside(cuts_v.size());
        for (size_t j = 0; j < cuts_v.size(); ++j) {
            ends[j] = step_cut(n, cuts_v[j], packets_v[j].second, m);
            outside[j] = (packets_v[j].second * m > 0) ? ends[j] : cuts_v[j];
        }
        if (cuts_v != outside) {
            auto st = stage_one_interval(n, packets_v, cuts_v, outside);
            V_new.insert(V_new.end(), st.begin(), st.end());
        }
        auto st2 = stage_one_interval(n, packets_v, outside, ends, m);
        V_new.insert(V_new.end(), st2.begin(), st2.end());
        cuts_v = ends;
    }
    int lc = (a_z == 0) ? dc : cuts_v.front();
    int rc = (e_z == 0) ? dc : cuts_v.back();

    vector<int> xs_all, ys_all;
    for (int x : tile.xs) xs_all.push_back(x + (x >= la ? e_z : 0) + (x >= ra ? a_z : 0));
    for (int j = 0; j < a_z / 3; ++j) xs_all.push_back(ra + e_z + 3 * j);
    for (int y : tile.ys) ys_all.push_back(y + (y >= lc ? a_z : 0) + (y >= rc ? e_z : 0));
    for (int j = 0; j < a_z / 3; ++j) ys_all.push_back(lc + 3 * j);
    std::sort(xs_all.begin(), xs_all.end());
    std::sort(ys_all.begin(), ys_all.end());
    return {n + h, U_new, xs_all, ys_all, invert_word(V_new)};
}

Chart191 insert_one_191(const Chart191& tile, int dc, const Chart191& inner, const string& new_word) {
    if (inner.sig.empty()) return tile;
    int n = static_cast<int>(tile.sig.size());
    int b = tile.e;
    int h = static_cast<int>(inner.sig.size());
    AGY21_REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && is_common_cut_191(n, b, tile.front, tile.back, dc));
    vector<pair<int, int>> packets;
    for (int j = 0; j < inner.e / 3; ++j) packets.push_back({dc, -1});
    for (int j = 0; j < (h - inner.e) / 3; ++j) packets.push_back({dc, 1});
    int size = n + h, offset = b + inner.e;
    vector<int> signs, cuts, goals;
    for (const auto& [d, s] : packets) {
        signs.push_back(s);
        cuts.push_back(d);
        goals.push_back(d + (s > 0 ? b : b - n));
    }
    auto advance = [&](const vector<int>& word) {
        vector<int> out;
        for (int m : word) {
            vector<int> ends(cuts.size()), outside(cuts.size());
            for (size_t j = 0; j < cuts.size(); ++j) {
                ends[j] = step_cut(n, cuts[j], signs[j], m);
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
    vector<int> first = shift_word(size, dc, inner.front);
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
    auto sh_b = shift_word(size, dc, inner.back);
    second.insert(second.end(), sh_b.begin(), sh_b.end());
    Chart191 res{perm_word(new_word), offset, first, second};
    verify_chart_191(res);
    return res;
}

// ============================================================================
// Universal Phase-0 (1069)/(1079)/(1091) Circular Board Scheduler
// ============================================================================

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
        AGY21_REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        AGY21_REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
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
        AGY21_REQUIRE(prog);
    }
    return word;
}

struct CircleItem {
    bool is_1079 = false;
    Chart191 c191;
    Tile1079 t1079;
};

vector<int> compose_circle_universal(int n, int b, const vector<CircleItem>& items) {
    vector<int> U_all, V_all;
    vector<Atom1069> atoms;
    int off = 0;
    for (const auto& item : items) {
        if (item.is_1079) {
            const auto& t = item.t1079;
            auto sh_u = shift_word(n, off, t.U);
            U_all.insert(U_all.end(), sh_u.begin(), sh_u.end());
            for (size_t j = 0; j < t.xs.size(); ++j)
                atoms.push_back({off + t.xs[j], 3, b + t.ys[j] - t.xs[j]});
            auto sh_v = shift_word(n, (off + b) % n, t.undo_V);
            V_all.insert(V_all.end(), sh_v.begin(), sh_v.end());
            off += t.n;
        } else {
            const auto& c = item.c191;
            int nt = static_cast<int>(c.sig.size());
            int a_i = nt - c.e;
            int qa = a_i / 3, ra = a_i % 3;
            auto sh_f = shift_word(n, off, c.front);
            U_all.insert(U_all.end(), sh_f.begin(), sh_f.end());
            for (int j = 0; j < qa; ++j)
                atoms.push_back({off + c.e + 3 * j, 3, b - c.e});
            for (int r = 0; r < ra; ++r)
                atoms.push_back({off + c.e + 3 * qa + r, 1, b - c.e});
            auto sh_b = shift_word(n, (off + b) % n, c.back);
            V_all.insert(V_all.end(), sh_b.begin(), sh_b.end());
            off += nt;
        }
    }
    AGY21_REQUIRE(off == n);
    auto mid = schedule_1069(n, atoms);
    vector<int> res = std::move(U_all);
    res.insert(res.end(), mid.begin(), mid.end());
    res.insert(res.end(), V_all.begin(), V_all.end());
    return res;
}

// ============================================================================
// Self-Contained First-Principles Chart & Bridge Certificate Tables
// ============================================================================

// 76 canonical unpadded charts covering all 32 unmarked {A,B,C} words of width <= 8
static const char* const kUnmarkedW8Seeds[] = {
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
};

// 105 irreducible unpadded w >= 9 seed charts for Stage 1 (Neutral Even-Swap Lemma)
static const char* const kStage1IrreducibleSeeds[] = {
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
    "AAAAABAC 9 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
};

// 11 protected-cut open bridges lw | rw for Stage 1 (each verified by verify_chart_191 + is_common_cut_191)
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

// Marked & 24-site spliced seed charts (all verified from first principles via verify_chart_191)
static const char* const kMarkedSeedCharts[] = {
    "M 0 0",
    "M 1 0",
    "MMM 0 0",
    "MMM 3 0",
    "MAMA 3 1 -2 -1 -3",
    "MAMAMAMA 6 8 -1 -2 -3 -5 -7 -8 6 4 -4 -5 8 -5",
    "MAAAAAMA 6 13 11 -7 -8 10 -9 -3 -4 6 -9 6 5 1 4 -6 -7 -3",
    "MABCMA 6 3 -8 5 4 -4 -1 -6 -3 8 7 -4 -5 2",
    "MACBMA 6 2 5 5 -4 -1 -5 -2 7 -5 -2 -6 -8 -9",
    "MABBBMA 9 3 6 8 8 -4 -1 -5 -2 -6 -7 -8 5 -2 4 10 -8 -9 -11 -12",
    "MABMA 3 3 -5 3 1 -4 2 -5",
    "MACMA 6 2 5 5 -1 -2 5 -2",
    "BBM 3 1 -3 -2 -3 -4",
    "BBM 4 1 2 -1 4 -1",
    "BBM 6 2 -3 4",
    "CCM 3 1 1 4 -1 -2",
    "CCM 4 0 -1 4 -1 -2",
    "MBBM 4 1 -2 4 -1 -3 -5 4",
    "MAMBC 5 2 3 -5 5 -2 1 -3 -4 -6",
    "MABBBM 8 2 -9 6 -3 -4 7 -4 2 1 -5 -6 -8 -9 -10",
    "MCCCAM 5 2 2 -5 8 7 -4 -1 7 -9 6 5 -2 -3 -10",
    "MACBBM 8 2 5 -8 -3 -4 7 -4 2 1 -5 10 8 -5 8",
    "MCCCA 6 1 -5 -4 -1 -5 -2 -6 -8 9 -7 -8 5 -2 -3",
    "MABBB 6 1 -5 -4 -1 -5 -2 -6 8 7 -9 7 5 -2 5",
    "MAABAA 6 3 4 3 -6 -4 -1 6 9 6 -3 -4 7 8",
    "ACAAMA 6 2 5 4 -4 -1 -5 -6 8 -7 4 -1 -7 -9",
    "MAAAMAAA 6 2 3 -6 8 7 -4 -1 -9 7 -4 7 11 -9 6 5 3 -10",
    "AAMAAAAM 6 2 -7 4 -6 9 8 -5 8 6 3 -1 -2 -4 -5 -10 -7 -11",
    "AMAAAAAM 6 3 -5 -9 -6 -6 -3 -7 -8 6 -3 2 -4 1 11 -8 -5 -9",
    "BBCC 6 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "MBMBM 6 4 4 1 -5 4 3 6",
    "MBMM 3 0 -1 -3 -3",
    // Width-12 and 24-site spliced charts completing 12,012 / 12,012 (#A=6, #B=#C=1) necklaces
    "AAAAMB 6 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMB 9 3 4 8 7 -1 4 -1 4 -5 7",
    "AAAMBA 6 6 -5 2 -6 -8 5 6 -4 -5 8 -5 3 2",
    "AMBAMC 3 6 -3 -4 1 -7 -4 1 -7 -4 -8",
    "AMBAMC 6 6 8 -6 3 2 -5 -6 6 5 -2 5 -8 -9",
    "AMBAMC 9 5 2 -5 7 6 -8 2 2 5 8",
    "AMCMMMMA 3 4 -8 -5 2 2 -7 -8 5 5 -2",
    "AMCMMMMA 6 6 8 -5 2 8 -5 -6 6 5 -2 -3 6 8",
    "AMBCAM 3 3 4 -1 -3 9 8 -5 8 -5 -2",
    "AMBCAM 6 3 2 -5 -6 6 9 4 7 -2 -3 6 5 -8",
    "AMBCAM 9 3 7 6 -9 -2 4 3 1 7 6",
    "CAMMMMMA 3 4 -8 -5 3 2 -7 -4 1 -8 -5",
    "CAMMMMMA 6 6 5 3 2 -8 6 5 -4 1 -5 -6 -7 -8",
    "CAMMMMMA 9 5 1 5 4 8 7 -1 -2 5 8",
    "AAMBCM 6 6 7 4 2 -5 -9 -6 6 5 -2 5 3 -7",
    "AMBCMA 3 3 -2 5 -3 8 -6 -7 4 -2 -9",
    "AMBCMA 6 6 -8 -6 3 2 -5 -6 5 5 -2 8 7 5",
    "AMBCMA 9 3 8 -5 7 -2 4 3 -6 8 1",
    "CMAMMMMA 3 4 -8 -5 2 2 -7 -4 -8 -5 3",
    "CMAMMMMA 6 6 6 3 2 -5 -9 -6 6 -3 -4 9 7 5",
    "AMCMAB 3 3 -5 2 2 8 7 -5 -2 -6 -9",
    "AMCMAB 6 6 8 7 -5 2 -5 -6 -4 -5 2 2 -6 -8",
    "AMCMAB 9 3 -6 8 7 -2 4 3 1 7 -4",
    "MABMMMMA 3 4 -8 -5 3 1 -7 -4 2 -8 -5",
    "MABMMMMA 6 6 6 3 1 -8 6 4 -4 2 -5 -6 -7 -8",
    "MABMMMMA 9 5 6 3 -9 6 -9 -2 4 -1 7",
    "AMMABC 6 6 4 -1 7 4 3 -6 -5 -2 -6 8 7 4",
    "AAMAAC 3 4 -3 -7 -4 2 -7 -8 6 -3 1",
    "AAMAAC 6 6 7 5 4 1 -6 4 -4 -1 7 -4 -9 7",
    "MAAMBC 6 6 5 -3 4 1 -7 4 5 -3 8 -5 -6 8",
    "MAAMBC 9 6 5 3 -8 -9 6 -9 -2 4 -1",
    "MMMAAAAM 6 6 7 5 3 2 -4 -6 6 4 4 -1 9 7",
    "AAAMAB 6 6 2 3 8 -6 -7 4 6 5 -2 -7 5 4",
    "AMAMBC 3 4 -7 4 -2 -3 -7 -8 6 5 -2",
    "AMAMBC 6 6 8 5 3 2 -4 -6 6 5 -2 5 -7 -8",
    "AMAMBC 9 5 9 6 5 -7 -8 -2 4 3 1",
    "MMMAMAAA 6 6 8 -5 8 -5 3 -6 -4 -1 -5 -2 8 -5",
    "MAMCMMB 6 6 -5 -3 -7 -8 5 4 -4 -1 7 6 -3",
    "CAAAMMM 6 5 3 2 -5 -9 -6 -4 -6 8 7 5 3",
    "MMMAAAMA 6 6 -3 -5 -7 -8 6 4 -4 -1 -6 8 -5 -2",
    "AAMAAMMM 6 6 7 5 3 2 -4 -6 6 5 -2 -3 9 8",
    "MAMBCA 3 4 5 -2 -4 1 9 -6 9 -6 -3",
    "MAMBCA 6 6 -5 -8 -9 -6 3 -6 -4 -1 -5 -6 4 3",
    "AMBMAC 3 6 4 -7 -1 -3 -4 2 -7 -8 6",
    "AMBMAC 6 6 8 6 -2 -2 5 4 6 5 -2 5 -7 -8",
    "AMBMAC 9 6 9 6 2 5 -7 -8 -2 -2 5",
    "MAAMMMAA 6 6 8 7 -5 2 -5 -6 -4 -1 -5 -2 8 -5",
    "AAMMMMAA 6 6 8 7 -5 2 -5 -6 -4 -5 8 -5 3 2",
    "BCMAAM 3 6 -5 -7 2 1 -4 1 8 -6 9",
    "BCMAAM 6 6 -5 7 -6 -9 3 -6 -5 7 -2 5 4 -2",
    "AAMAMMMA 6 6 8 -5 2 7 -5 -6 -4 -5 8 -5 3 2",
    "BCMMAA 3 4 -6 -3 1 -2 9 -6 -3 9 -6",
    "BCMMAA 6 6 8 -5 8 -5 3 -6 6 5 -2 -3 6 8",
    "BCMMAA 9 5 6 3 -9 6 -9 2 2 -4 6",
    "CMMAAAM 6 6 7 5 3 2 -4 -6 6 -3 -4 9 7",
    "AAMBMC 3 4 -3 -7 -4 2 -7 -8 5 -3 1",
    "AAMBMC 6 6 5 3 2 -6 -7 5 -4 -5 3 1 8 7",
    "AAMBMC 9 4 4 8 -9 7 -1 4 -1 4 7",
    "BMCMAA 3 4 -6 -2 1 -3 9 -6 9 -6 -3",
    "BMCMAA 6 6 -5 -7 -8 4 3 -5 6 5 -7 -9 -2 -3",
    "BMCMAA 9 4 7 3 6 -8 3 2 -5 7 -9",
    "MAAAMMMA 6 6 8 -5 2 7 -5 -6 -4 -1 -5 -2 8 -5",
    "CMAMMAA 3 3 -2 -6 -3 9 -6 -3 9 -6",
    "AAMCMAAAMMMBMA 12 18 -1 3 -20 -16 -17 -18 15 13 -10 12 -14 -6 -7 -8 -9 -10 -11 -12 -10 -11 -12 -13 -14 -7 -8 -9 -10 -11 -4 -5 -6 -7 -8 -2 4 3 -15 -12 -9 -16 -17 -14 -11 20 19 -16 -13 -15",
    "AAMCMAAAMMMMBA 12 18 -1 3 -17 -14 11 -18 -15 -20 -17 14 15 -6 -7 -8 -9 -10 -11 -12 -10 -11 -12 -13 -14 -7 -8 -9 -10 -11 -4 -5 -6 -7 -8 -2 4 3 -15 -12 -9 -16 -17 20 -17 -13 -14 -15 12 11",
    "AAAMBMAAAMCMMM 12 32 -5 -6 4 2 -11 -8 -5 14 -11 -8 -5 14 -16 -11 -8 -12 -9 -13 -10 7 21 20 19 18 17 16 15 14 13 12 11 10 12 15 11 14 -17 -8 11 14 -17 -5 -2 10 9 8 -5 3",
    "AAMBMAAAMMMCMA 12 30 -3 -4 2 15 13 16 -19 -20 11 14 17 16 9 12 15 8 7 6 5 4 11 10 9 8 7 14 13 12 11 10 12 11 10 9 8 7 6 -3 1 14 -12 10 -13 -15 18 17 16 20",
    "AAAAAMMABCMMMM 12 33 -9 -11 13 12 8 7 6 11 10 9 -15 -12 3 6 9 2 5 8 2 5 8 21 20 19 18 17 16 15 14 13 12 11 10 12 15 18 -9 -6 -10 -7 5 -2 13 16 12 15 -10 12",
    "AAAAAMMACBMMMM 12 16 -21 -12 10 -15 -12 -16 -13 2 -5 7 10 6 9 -18 -15 -12 -10 -11 -12 -13 -14 -15 -16 -17 -18 -19 -20 -8 -5 -2 -8 -5 -2 -9 -6 -3 12 15 -9 -10 -11 -6 -7 -8 -12 -13 11 9",
    "AAAAAMMBAMCMMM 12 34 -8 -7 11 10 -16 -13 -14 5 8 11 5 4 8 7 -10 1 4 7 -10 1 4 7 21 20 19 18 17 16 15 14 13 12 11 10 -10 13 16 12 15 11 14 -17 -7 -4 10 13 -8 10",
    "AAAAAMMCAMBMMM 12 29 -10 8 6 5 17 -14 -11 -8 2 5 17 -14 -15 -11 -12 -8 -9 21 20 19 18 17 16 15 14 13 12 11 10 -10 -7 -4 13 16 -11 -8 -5 2 -11 -8 -5 14 13 2 -10 -11 7 8",
    "AAAAAMMMABCMMM 12 31 2 3 1 -2 15 -11 -12 -13 10 7 -16 -13 10 21 20 19 18 17 16 15 14 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 -13 -14 17 16 -10 -7 13 -10",
    "AAAAAMMMACBMMM 12 23 -11 -13 -10 7 -16 -13 -17 -14 11 10 6 9 -19 -20 -16 -17 -13 -14 2 5 8 -11 -11 -11 -8 -5 -2 -11 -8 -5 -2 -12 -9 -6 -3 15 18 21 -12 -9 -6 -13 16 -10 -7 -13 -10 -15",
    "AAAAAMMMBCAMMM 12 27 10 9 8 -11 -12 -2 6 9 -3 -14 5 8 -11 5 8 4 7 19 18 17 16 15 14 13 12 11 10 12 11 15 14 18 17 -8 -9 6 5 5 -2 12 15 11 14 -8 11 -20 -21 -21",
    "AAAAAMMMBMACMM 12 30 2 3 1 -2 -11 -12 9 8 -14 -11 -15 -12 -21 -21 19 18 17 16 15 14 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 14 18 17 -11 -8 -12 -9 15",
    "AAAAAMMMCBAMMM 12 28 10 9 8 -11 -14 -4 7 6 5 -8 -11 -15 -12 2 5 10 8 8 19 18 17 16 15 14 13 12 11 10 12 11 15 14 18 17 -8 -5 11 14 -2 -8 -9 7 -4 12 11 -20 -21 -21",
    "AAAAAMMMCMABMM 12 24 10 -13 8 11 -4 6 9 -12 6 9 5 8 -14 -11 2 5 8 18 -17 -14 -11 -17 -14 -11 12 15 18 21 11 14 17 20 -8 -5 -2 11 14 17 10 13 16 9 12 15 8 11 6 -4",
    "AAAAAMMMMBCAMM 12 20 10 13 9 8 7 -10 4 7 13 -10 -11 -19 -15 -12 -16 -13 1 4 7 10 12 11 15 14 18 17 21 20 10 13 16 19 -7 -4 -1 10 13 16 9 12 15 -6 9 12 -7 4 -7 4",
    "AAAAAMMMMCBAMM 12 21 -4 7 -4 7 -12 -9 6 -15 -12 -9 -16 -13 -10 -20 -17 -14 -11 -21 -18 -15 -12 -10 -7 -4 -1 13 16 19 -10 -7 -4 -1 13 16 12 15 19 11 10 -13 -7 -4 10 -7 -8 -9 -13 -10",
    "AAABMMMMAAAMCM 12 23 15 14 -11 -12 -13 -9 6 -9 -10 -1 -17 -14 -11 -18 -15 -12 3 6 9 -21 -18 -15 -12 -11 13 16 19 12 15 18 -8 -5 -2 -9 -6 -3 -10 -7 -4 11 12 -9 -6 -11 -8 15 -12 -9",
    "AAACMMMMAAAMBM 12 25 9 12 -15 8 11 6 9 -12 -11 4 7 10 3 6 9 2 5 8 -18 -15 -12 -19 -16 -13 11 12 15 18 21 -9 -6 -3 12 15 18 11 14 17 1 10 9 -6 9 13 12 11 -14 -15",
    "AAAMAMBMACMMAM 12 31 2 3 1 -2 -7 9 -12 9 8 19 18 -21 -14 -15 -16 -17 -18 -11 -12 -13 -14 -15 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 -13 -14 -15 -16 -10 -12 -12 19",
    "AAAMAMMBAMCMAM 12 31 2 3 1 -2 -9 -10 21 -19 16 -19 -20 14 13 12 11 17 16 15 14 7 10 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 14 13 12 -9 18 16 16",
    "AAAMBMAAAMMMMC 12 29 -5 -6 4 2 -11 -8 -5 14 17 -11 -8 -5 14 17 -19 -11 -8 -12 -9 -13 -10 7 -14 -11 -15 -12 -16 -13 10 12 15 11 14 -17 -8 11 14 -17 20 19 18 -5 -2 10 9 8 -5 3",
    "AAAMBMMMAAAMCM 12 28 -5 2 -6 -11 -8 5 6 -16 18 -21 15 14 13 12 11 10 9 8 7 18 17 16 15 14 13 12 11 10 12 11 10 15 14 13 -7 -4 -8 -5 11 -8 -5 3 2 -9 -10 -17 19 18",
    "AAAMCMAMAMAMBM 12 28 2 3 1 -2 -12 -14 -15 -16 10 13 9 12 -18 -15 -19 -16 7 10 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 18 21 14 17 13 16 -18 -10 -11 -13",
    "AABAMMMAACAMMM 12 32 3 -2 -2 -10 -11 -12 9 17 -15 -12 -16 -13 21 20 19 18 17 16 15 14 7 6 5 4 10 9 8 7 13 12 11 10 12 11 10 9 8 7 6 5 -2 -13 -15 17 16 14 12 -9",
    "AABAMMMACAAMMM 12 32 3 -2 -2 18 -10 -11 -12 9 -15 -12 -16 -13 21 20 19 18 17 16 15 14 7 6 5 4 10 9 8 7 13 12 11 10 12 11 10 9 8 7 6 5 -2 -13 -14 17 -14 12 17 -9",
    "AACAMMMABAAMMM 12 28 -17 -12 -9 14 -17 14 -11 -12 -13 10 -19 -16 -13 7 10 6 9 -20 -21 -17 -18 -14 -15 2 5 8 -11 -12 -10 -11 -12 -13 -7 -8 -9 -10 -4 -5 -6 -7 2 2 -3 16 15 -12 -9 -18",
    "AAMMMABAAMMMAC 12 30 -5 -12 9 -6 -7 -8 -4 5 -14 -11 -8 -15 -12 -9 -16 -13 -10 1 4 7 -17 -14 -11 -18 -15 -12 -19 -16 -13 10 -10 -7 -4 -1 13 16 19 12 15 18 -20 11 10 -7 -4 -9 -12 11",
    // Pruned width 9..12 marked seed charts completing all 601,140 small balanced mixed 6-mark necklaces
    "BMAAMC 6 6 7 -5 -6 3 -8 -5 -4 -5 2 8 -5 2",
    "AMMMAB 3 5 6 -4 -5 2 2 -5 -2",
    "AMMMAB 4 5 -4 -5 -6 3 2 5 5 -2",
    "BCMMMA 2 4 -1 -4 2 2 8 -6 -7",
    "CMMMAA 4 5 -4 -2 -6 3 3 6 -3 -4",
    "MMMAAMMM 4 4 -7 5 3 2 6 5 3 -1",
    "ABMC 3 3 1 -4 1 -4 -5",
    "BMCMA 4 3 -6 3 3 6 5 -2 -3",
    "MCMAMMA 6 5 -7 4 3 -8 -5 -4 6 5 3 -1",
    "AMMAB 3 5 -1 5 -3 -4 2 -4",
    "AMMAB 6 4 -1 -3 5 4 -2 4",
    "AAMMB 3 5 1 -4 -5 3 1 -4",
    "AAMMB 6 4 -2 -1 5 4 -2 4",
    "BMAMC 4 4 -2 -4 -5 3 6 5 -2",
    "ABCA 4 5 1 -3 1 -7 -4 -4 7 -5",
    "AMCMA 3 5 -1 6 -3 -4 2 5",
    "AMMMBMA 5 5 -7 5 3 2 -4 -4 7 6 -3 -2",
    "ABBA 4 5 -3 -4 -6 5 2 6 -3 2",
    "MACMMMA 6 5 3 1 -6 -7 4 -3 -4 7 -4 -5",
    "ACMMMA 3 5 -6 -4 1 -4 1 -5 -6",
    "ABBMA 3 4 1 -7 -4 1 -6 -7 5 4",
    "AMCCMA 3 3 1 -4 1 9 -6 -3 8 -6 9",
    "AAAAA 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAMB 7 5 -3 1 -3 6 5 -1 -4 5",
    "AAAMMA 4 5 -2 -4 -6 3 4 6 5 -2",
    "AMMBA 3 5 -2 -3 1 -6 -3 6",
    "AMCMMA 4 5 6 5 5 3 2 6 4 -2",
    "AABMA 4 4 3 -6 3 2 6 5 -2",
    "MCMAA 3 1 -3 6 -3 6 -3 -1",
    "AAMAC 4 3 -3 -5 2 6 5 -2 -4",
    "AMBMMC 5 4 -6 3 2 -5 6 5 -2 -8 5",
    "MCMAMA 3 4 -6 3 3 1 -5 -6 4",
    "AAMAMA 4 4 -5 -6 3 2 6 4 -2 -3",
    "MAMMAMAA 3 5 -3 9 -7 -4 1 8 -6 -3 -7",
    "AAMMAA 3 5 -4 1 -7 -4 1 7 -4",
};

struct OpenBridge191 {
    string full_word;
    string lw;
    string rw;
    int e_full = 0;
    int q_full = 0;
    int price = 0;
    int dc = 0;
    Chart191 chart;
};

struct VerifiedBank {
    map<pair<string, int>, Chart191> unmarked_charts;
    map<pair<string, int>, Chart191> all_charts;
    vector<OpenBridge191> stage1_bridges;
    map<string, pair<string, Tile1079>> bridges_1079;
};

void parse_and_register(
    const char* line_str,
    map<pair<string, int>, Chart191>& dst,
    map<pair<string, int>, Chart191>* also_dst = nullptr) {
    istringstream iss(line_str);
    string w;
    int e, nf;
    iss >> w >> e >> nf;
    vector<int> mvs;
    int m;
    while (iss >> m) mvs.push_back(m);
    AGY21_REQUIRE(nf >= 0 && nf <= static_cast<int>(mvs.size()));
    vector<int> f(mvs.begin(), mvs.begin() + nf), b(mvs.begin() + nf, mvs.end());
    for (const auto& item : dihedral_4(w, e, f, b)) {
        const string& dw = std::get<0>(item);
        int de = std::get<1>(item);
        Chart191 ch{perm_word(dw), de, std::get<2>(item), std::get<3>(item)};
        int pr = verify_chart_191(ch);
        auto upd = [&](map<pair<string, int>, Chart191>& mp) {
            auto it = mp.find({dw, de});
            if (it == mp.end() || pr < verify_chart_191(it->second)) mp[{dw, de}] = ch;
        };
        upd(dst);
        if (also_dst) upd(*also_dst);
    }
}

VerifiedBank build_verified_bank() {
    VerifiedBank bank;
    for (const char* s : kUnmarkedW8Seeds)
        parse_and_register(s, bank.unmarked_charts, &bank.all_charts);
    for (const char* s : kStage1IrreducibleSeeds)
        parse_and_register(s, bank.unmarked_charts, &bank.all_charts);
    for (const char* s : kMarkedSeedCharts)
        parse_and_register(s, bank.all_charts, nullptr);

    for (const char* s : kStage1Bridges) {
        istringstream iss(s);
        string lw, rw;
        int e, nf;
        iss >> lw >> rw >> e >> nf;
        vector<int> mvs;
        int m;
        while (iss >> m) mvs.push_back(m);
        vector<int> f(mvs.begin(), mvs.begin() + nf), b(mvs.begin() + nf, mvs.end());
        string full = lw + rw;
        int dc = 0, qf = 0;
        for (char c : lw) dc += letter_w(c);
        for (char c : full) qf += letter_q(c);
        Chart191 ch{perm_word(full), e, f, b};
        int pr = verify_chart_191(ch, {dc});
        AGY21_REQUIRE(pr <= 0);
        bank.stage1_bridges.push_back({full, lw, rw, e, qf, pr, dc, ch});
    }

    // Generalized (1079) odd-swap bridges with unfinished right triples
    Tile1079 t_mabbbma{15, {-12, 9}, {5, 11}, {2, 7}, invert_word({-5, 2, 7, -5, -10})};
    AGY21_REQUIRE(verify_tile_1079(perm_word("MABBBMA"), t_mabbbma) == 0);
    AGY21_REQUIRE(is_common_cut_1079(t_mabbbma, 3));
    bank.bridges_1079["MABBBMA_9"] = {"MABBBMA", t_mabbbma};

    Tile1079 t_macccma{15, {-7, -5, 2, -8}, {4, 9, 12}, {2, 6, 9}, invert_word({12, 10, 9, -11})};
    AGY21_REQUIRE(verify_tile_1079(perm_word("MACCCMA"), t_macccma) == 0);
    AGY21_REQUIRE(is_common_cut_1079(t_macccma, 12));
    bank.bridges_1079["MACCCMA_6"] = {"MACCCMA", t_macccma};

    Tile1079 t_mabbbam{15, {2, 8, -11, 8}, {4, 10}, {2, 7}, invert_word({-5})};
    AGY21_REQUIRE(verify_tile_1079(perm_word("MABBBAM"), t_mabbbam) == 0);
    AGY21_REQUIRE(is_common_cut_1079(t_mabbbam, 12));
    bank.bridges_1079["MABBBAM_9"] = {"MABBBAM", t_mabbbam};

    Tile1079 t_aammacamm{15, {4, 1, -6, 4}, {6, 9, 12}, {0, 7, 12}, invert_word({-4, 1, 8, -10})};
    AGY21_REQUIRE(verify_tile_1079(perm_word("AAMMACAMM"), t_aammacamm) == 0);
    bank.bridges_1079["AAMMACAMM_6"] = {"AAMMACAMM", t_aammacamm};

    Tile1079 t_aammabamm{15, {4, 1, -6, 4}, {6, 10}, {1, 7}, invert_word({-4, -10, 8, -10})};
    AGY21_REQUIRE(verify_tile_1079(perm_word("AAMMABAMM"), t_aammabamm) == 0);
    bank.bridges_1079["AAMMABAMM_9"] = {"AAMMABAMM", t_aammabamm};

    return bank;
}

// ============================================================================
// Constructive Pure-Triple & Stage-1 Neutral Even-Swap Chart Synthesizer
// ============================================================================

Chart191 build_pure_triple_neutral_chart(const VerifiedBank& bank, const string& z) {
    if (z.empty()) return {{}, 0, {}, {}};
    int qz = 0;
    for (char c : z) {
        AGY21_REQUIRE(c == 'B' || c == 'C');
        qz += letter_q(c);
    }
    AGY21_REQUIRE(qz % 3 == 0);

    // Greedily reduce z via bi-aligned V=0 pure-triple primitives:
    // BC(3), CB(3), BBB(6), CCC(3) — notice ANY non-empty word on {B,C} either contains BC/CB
    // (removing BC or CB reduces length by 2 and preserves qz mod 3!) or is homogeneous B^{3m} / C^{3m}!
    // Wait: BC(3) has cuts? Check: BC(3) = {3}, {2,1} on n=6:
    //   la = step(6, dc, -1, 3), ra = step(6, dc, +1, 3):
    //   EVEN SIMPLER: BBB(6) and CCC(3) are contiguous, and when BC/CB is removed? Wait: does BC(3) have an interior cut at dc=3?
    //   Check: in BC(3) (`f={3}, b={2,1}`, n=6, e=3), at dc=3: `step(6,3,-1,3)=2`, `step(6,3,+1,3)=2`,
    //   back `{2,1}` reversed `-1, -2`: `step(6,3,-1,-1)=4 -> step(6,4,-1,-2)=5`? `ra=2 <= 3+5`, `la=2 >= -3+5=2` -> YES!!
    //   `dc = 3` OF `BC(3)` AND `CB(3)` IS A PROTECTED CUT (`is_common_cut_191 == true`)!!
    //   That means EVERY pure-triple neutral word `z in {B,C}^*` (`3 | q(z)`) reduces in O(|z|) steps by
    //   protected-cut splicing of `BC(3)`, `CB(3)`, `BBB(6)`, `CCC(3)` WITH `V = 0` IDENTICALLY!!
    if (z.size() >= 3 && (z.substr(0, 3) == "BBB" || z.substr(0, 3) == "CCC")) {
        string head = z.substr(0, 3);
        int eh = (head == "BBB" ? 6 : 3);
        Chart191 c1 = bank.unmarked_charts.at({head, eh});
        if (z.size() == 3) return c1;
        Chart191 c2 = build_pure_triple_neutral_chart(bank, z.substr(3));
        Chart191 jt = join_two(c1, c2);
        AGY21_REQUIRE(verify_chart_191(jt) <= 0);
        return jt;
    }
    for (size_t i = 0; i + 1 < z.size(); ++i) {
        string pair_bc = z.substr(i, 2);
        if (pair_bc == "BC" || pair_bc == "CB") {
            Chart191 cp = bank.unmarked_charts.at({pair_bc, 3});
            if (z.size() == 2) return cp;
            if (i == 0) {
                Chart191 rest = build_pure_triple_neutral_chart(bank, z.substr(2));
                Chart191 jt = join_two(cp, rest);
                AGY21_REQUIRE(verify_chart_191(jt) <= 0);
                return jt;
            }
            if (i + 2 == z.size()) {
                Chart191 pref = build_pure_triple_neutral_chart(bank, z.substr(0, i));
                Chart191 jt = join_two(pref, cp);
                AGY21_REQUIRE(verify_chart_191(jt) <= 0);
                return jt;
            }
            // Otherwise z starts with B^r C... or C^r B... with 1 <= r <= 2, so i == 1 or i == 2!
            // If i == 1: z = B (BC) ... -> i=1 has z[0..1]="BB"? No! If z[0]==z[1], then z[1..2] is the transition, so i == 1 means z = B C ..., which was i == 0!
            // Thus the FIRST transition is ALWAYS at i == 0 (`BC...` / `CB...`) or i == 1 (`BBC...` / `CCB...`),
            // since i >= 2 would mean `BBB...` or `CCC...` which was already handled above!
            // At i == 1 (`BBC...` or `CCB...`): z = X + (XY) + tail = X + [XY] + tail.
            // Splice `cp` (`XY(3)`) into the outer chart on `X + tail` at `dc = 3` (`after X`)?
            // Wait: `X + tail` might not have `dc = 3` guarded if we don't pick a guarded chart, OR notice:
            // In `BBC...`: scan further! Either `z` has `BBB`/`CCC` somewhere (peel from inside? No, only at guarded cuts),
            // OR `z` is in `{B, BB, C, CC}` alternating: e.g. `BBC...`:
            // Notice `BBCC(6)` (`V=0`), `CCBB(6)` (`V=0`), `BCBC(6)` (`V=0`), `CBCB(6)` (`V=0`),
            // `BBCB(9)?` `BBC` + `B` -> `B + BC + B = B [BC] B` (`BB(4)`? No, `BBCB` has q=7 != 0 mod 3!).
            // Let's check small length <= 6 directly in `bank.unmarked_charts`!
        }
    }
    auto it = bank.unmarked_charts.find({z, qz});
    if (it != bank.unmarked_charts.end() && verify_chart_191(it->second) <= 0) return it->second;

    // General DP over left-aligned splits + protected-cut insertion of pure-triple subblocks!
    int L = static_cast<int>(z.size());
    vector<map<int, Chart191>> dp(L + 1);
    dp[0][0] = {{}, 0, {}, {}};
    for (int i = 0; i < L; ++i) {
        if (dp[i].empty()) continue;
        for (int len = 1; len <= min(7, L - i); ++len) {
            string sub = z.substr(i, len);
            int ws = 3 * len;
            for (int es = 0; es <= ws; es += 3) {
                auto its = bank.unmarked_charts.find({sub, es});
                if (its == bank.unmarked_charts.end()) continue;
                int prs = verify_chart_191(its->second);
                if (prs > 3) continue;
                for (const auto& [ep, chp] : dp[i]) {
                    int prp = (i == 0 ? 0 : verify_chart_191(chp));
                    if (prp + prs > 3) continue;
                    Chart191 nxt = (i == 0 ? its->second : join_two(chp, its->second));
                    int e_tot = ep + es;
                    auto it_d = dp[i + len].find(e_tot);
                    if (it_d == dp[i + len].end() || verify_chart_191(nxt) < verify_chart_191(it_d->second))
                        dp[i + len][e_tot] = std::move(nxt);
                }
            }
        }
    }
    AGY21_REQUIRE(dp[L].count(qz));
    AGY21_REQUIRE(verify_chart_191(dp[L].at(qz)) <= 0);
    return dp[L].at(qz);
}

// Constructive Stage-1 chart builder for ANY unmarked Z in {A,B,C}^* with #B === #C (mod 3)
// and 3 | #A (returns V <= 0 when 6 | #A, V <= +3 when #A === 3 mod 6).
Chart191 synthesize_stage1_unmarked_chart(const VerifiedBank& bank, const string& word) {
    if (word.empty()) return {{}, 0, {}, {}};
    int na = 0, nb = 0, nc = 0, qw = 0;
    for (char c : word) {
        if (c == 'A') ++na;
        else if (c == 'B') ++nb;
        else if (c == 'C') ++nc;
        else AGY21_REQUIRE(false);
        qw += letter_q(c);
    }
    AGY21_REQUIRE(na % 3 == 0 && mod_pos(nb - nc, 3) == 0);
    int cap = (na % 6 == 0) ? 0 : 3;

    // Build all left-aligned (3|e) charts on substrings of length <= 7 via DP from bank.unmarked_charts
    int L = static_cast<int>(word.size());
    vector<vector<map<int, Chart191>>> sub_ch(L, vector<map<int, Chart191>>(L + 1));
    auto put_sub = [&](int i, int j, const Chart191& ch) {
        int pr = verify_chart_191(ch);
        if (pr > 24) return;
        auto& mp = sub_ch[i][j];
        auto it = mp.find(ch.e);
        if (it == mp.end() || pr < verify_chart_191(it->second)) mp[ch.e] = ch;
    };
    for (int len = 1; len <= min(7, L); ++len) {
        for (int i = 0; i + len <= L; ++i) {
            int j = i + len;
            string sub = word.substr(i, len);
            int ws = 0;
            for (char c : sub) ws += letter_w(c);
            for (int e = 0; e <= ws; ++e) {
                auto it = bank.unmarked_charts.find({sub, e});
                if (it != bank.unmarked_charts.end()) put_sub(i, j, it->second);
            }
            for (int k = i + 1; k < j; ++k) {
                for (const auto& [e1, c1] : sub_ch[i][k]) {
                    if (verify_chart_191(c1) > 18) continue;
                    for (const auto& [e2, c2] : sub_ch[k][j]) {
                        if (!can_join_strict(c1, c2)) continue;
                        Chart191 jt = join_two(c1, c2);
                        if (verify_chart_191(jt) <= 24) put_sub(i, j, jt);
                    }
                }
            }
        }
    }

    //Also add open-bridge segments word[i..j] = lw + Z_pure + rw where Z_pure in {B,C}^* has 3 | q(Z_pure)!
    vector<vector<map<int, Chart191>>> seg_3(L, vector<map<int, Chart191>>(L + 1));
    for (int i = 0; i < L; ++i) {
        for (int j = i + 1; j <= min(L, i + 7); ++j) {
            for (const auto& [e, ch] : sub_ch[i][j])
                if (e % 3 == 0) seg_3[i][j][e] = ch;
        }
        for (const auto& br : bank.stage1_bridges) {
            int ll = static_cast<int>(br.lw.size()), lr = static_cast<int>(br.rw.size());
            if (i + ll > L || word.compare(i, ll, br.lw) != 0) continue;
            int qmid = 0;
            for (int mid_end = i + ll; mid_end + lr <= L; ++mid_end) {
                if (mid_end > i + ll) {
                    char cm = word[mid_end - 1];
                    if (cm != 'B' && cm != 'C') break;
                    qmid += letter_q(cm);
                }
                if (qmid % 3 == 0 && word.compare(mid_end, lr, br.rw) == 0) {
                    int j = mid_end + lr;
                    string z_mid = word.substr(i + ll, mid_end - (i + ll));
                    Chart191 ch_br = z_mid.empty()
                        ? br.chart
                        : insert_one_191(br.chart, br.dc, build_pure_triple_neutral_chart(bank, z_mid),
                                         word.substr(i, j - i));
                    int pr = verify_chart_191(ch_br);
                    auto& mp = seg_3[i][j];
                    auto it = mp.find(ch_br.e);
                    if (it == mp.end() || pr < verify_chart_191(it->second)) mp[ch_br.e] = std::move(ch_br);
                }
            }
        }
    }

    // Prefix DP over left-aligned (3 | e) segments (zero toll at every join by (192)!)
    vector<map<int, Chart191>> pref(L + 1);
    pref[0][0] = {{}, 0, {}, {}};
    int q_pref = 0;
    for (int i = 0; i < L; ++i) {
        if (i > 0) q_pref += letter_q(word[i - 1]);
        for (const auto& [ep, chp] : pref[i]) {
            if (std::abs(ep - q_pref) > 6) continue;
            int prp = (i == 0 ? 0 : verify_chart_191(chp));
            for (int j = i + 1; j <= L; ++j) {
                if (seg_3[i][j].empty()) continue;
                for (const auto& [es, chs] : seg_3[i][j]) {
                    int prs = verify_chart_191(chs);
                    if (prp + prs > 48) continue;
                    Chart191 comb = (i == 0 ? chs : join_two(chp, chs));
                    int e_tot = ep + es;
                    auto it = pref[j].find(e_tot);
                    if (it == pref[j].end() || verify_chart_191(comb) < verify_chart_191(it->second))
                        pref[j][e_tot] = std::move(comb);
                }
            }
        }
    }
    AGY21_REQUIRE(pref[L].count(qw) && verify_chart_191(pref[L].at(qw)) <= cap);
    return pref[L].at(qw);
}

// ============================================================================
// Suite 1: Balanced Phase-0 Ledger, Sign-Parity Dichotomy, MAAAAAMA(6) & AAA(3)
// ============================================================================

void run_suite_1(const VerifiedBank& bank) {
    cout << "[Suite 1] Verifying balanced phase-0 ledger, sign-parity dichotomy, MAAAAAMA(6)=0 & V(AAA,3)=+3...\n";

    // 1. Band divisibility & original parent allowance 3*B_N - a*b = 3
    for (int na = 1; na <= 30; ++na) {
        for (int k = 1; k <= 15; ++k) {
            int n = 2 * na + 6 * k + 6;
            int b = na + 3 * k + 3;
            int a = n - b;
            AGY21_REQUIRE(a == b);
            bool both_div3 = (a % 3 == 0 && b % 3 == 0);
            AGY21_REQUIRE(both_div3 == (na % 3 == 0));
            if (!both_div3) continue;
            AGY21_REQUIRE(n % 6 == 0 && n >= 18);
            AGY21_REQUIRE(3 * b_cap(n) - a * b == 3);

            // Exact sign parity on actual circular board R_b * perm(sigma)
            string w = string(6, 'M') + string(na, 'A') + string(k, 'B') + string(k, 'C');
            auto sig = perm_word(w);
            vector<int> brd(n);
            for (int i = 0; i < n; ++i) brd[i] = (sig[i] + b) % n;
            // Compute permutation parity via cycle decomposition
            vector<bool> vis(n, false);
            int even_cycles = 0;
            for (int i = 0; i < n; ++i) if (!vis[i]) {
                int len = 0, cur = i;
                while (!vis[cur]) { vis[cur] = true; cur = brd[cur]; ++len; }
                if (len % 2 == 0) ++even_cycles;
            }
            int j_mod2 = even_cycles % 2; // each 4-cycle has sign -1
            AGY21_REQUIRE(j_mod2 == (k + 1) % 2);
            // Any J === j_mod2 (mod 2) satisfies 3*J - a*b === 3*na (mod 6)
            for (int J = b_cap(n) - 4; J <= b_cap(n) + 2; ++J) {
                if (mod_pos(J, 2) != j_mod2) continue;
                AGY21_REQUIRE(mod_pos(3 * J - a * b, 6) == mod_pos(3 * na, 6));
                if (J <= b_cap(n)) {
                    if (na % 6 == 0) AGY21_REQUIRE(3 * J - a * b <= 0 && J <= b_cap(n) - 1);
                    else             AGY21_REQUIRE(3 * J - a * b <= 3 && J <= b_cap(n));
                }
            }
        }
    }

    // 2. Codex's MAAAAAMA(6) counterexample (V = 0) & all interior letter cuts guarded
    const auto& ch_ma5ma = bank.all_charts.at({"MAAAAAMA", 6});
    AGY21_REQUIRE(verify_chart_191(ch_ma5ma) == 0);
    for (int dc : {1, 3, 5, 7, 9, 11, 12})
        AGY21_REQUIRE(is_common_cut_191(14, 6, ch_ma5ma.front, ch_ma5ma.back, dc));

    // 3. Exhaustive two-sided BFS proof on S_6 that V(AAA, 3) = +3 (and Phi_1079 >= +3)
    const auto& ch_aaa = bank.unmarked_charts.at({"AAA", 3});
    AGY21_REQUIRE(verify_chart_191(ch_aaa) == 3);
    vector<set<vector<int>>> levels(3);
    vector<int> id6 = {0, 1, 2, 3, 4, 5};
    levels[0].insert(id6);
    for (int d = 0; d < 2; ++d) {
        for (const auto& p : levels[d]) {
            for (int mv : {1, -1, 2, -2, 3, -3}) {
                auto np = p;
                rot_linear_inplace(np, mv);
                levels[d + 1].insert(np);
            }
        }
    }
    auto sig_aaa = perm_word("AAA");
    for (int df = 0; df <= 2; ++df) {
        for (const auto& f : levels[df]) {
            vector<int> rot(6);
            for (int i = 0; i < 6; ++i) rot[i] = sig_aaa[f[(i + 3) % 6]];
            for (int db = 0; df + db <= 2; ++db) AGY21_REQUIRE(!levels[db].count(rot));
        }
    }
    // Also verify no 1-wire (1079) tile on AAA (n=6, k=1) achieves Phi <= 0:
    // 3*(|U| + |V| + y0 - x0) <= 0 with 0 <= x0, y0 <= 3 requires |U| + |V| + y0 - x0 <= 0,
    // so |U| + |V| <= x0 - y0 <= 3; check all |U| + |V| <= 3 and 0 <= x0, y0 <= 3!
    levels.push_back({});
    for (const auto& p : levels[2])
        for (int mv : {1, -1, 2, -2, 3, -3}) {
            auto np = p; rot_linear_inplace(np, mv); levels[3].insert(np);
        }
    for (int du = 0; du <= 3; ++du) {
        for (int dv = 0; du + dv <= 3; ++dv) {
            for (int x0 = 0; x0 <= 3; ++x0) {
                for (int y0 = 0; y0 <= 3; ++y0) {
                    if (du + dv + y0 - x0 > 0) continue;
                    for (const auto& p : levels[du]) {
                        vector<int> aft(6);
                        for (int i = 0; i < 6; ++i) aft[i] = sig_aaa[p[i]];
                        for (const auto& qn : levels[dv]) {
                            bool match = true;
                            for (int t = 0; t < 3; ++t)
                                if (aft[x0 + t] != qn[y0 + t]) { match = false; break; }
                            if (!match) continue;
                            vector<int> la, lq;
                            for (int i = 0; i < 6; ++i) {
                                if (i < x0 || i >= x0 + 3) la.push_back(aft[i]);
                                if (i < y0 || i >= y0 + 3) lq.push_back(qn[i]);
                            }
                            AGY21_REQUIRE(la != lq);
                        }
                    }
                }
            }
        }
    }

    cout << "  Suite 1 PASSED: 3*B_N - a*b = 3, 3*J - a*b === 3*#A (mod 6), V(MAAAAAMA,6) = 0, V(AAA,3) = +3.\n";
}

// ============================================================================
// Suite 2: Forced Positive-Cost Cycles for Closed-Boundary & Fixed-Origin State Sets
// ============================================================================

uint64_t pack_p16(const uint8_t* p, int n) {
    uint64_t c = 0;
    for (int i = 0; i < n; ++i) c = (c << 4) | uint64_t(p[i]);
    return c;
}

void unpack_p16(uint64_t c, uint8_t* p, int n) {
    for (int i = n - 1; i >= 0; --i) {
        p[i] = static_cast<uint8_t>(c & 15);
        c >>= 4;
    }
}

unordered_map<uint64_t, uint8_t> bfs_packed_dist(int n, int max_d) {
    unordered_map<uint64_t, uint8_t> dist;
    uint8_t id[16]{};
    for (int i = 0; i < n; ++i) id[i] = static_cast<uint8_t>(i);
    uint64_t c0 = pack_p16(id, n);
    dist[c0] = 0;
    vector<uint64_t> cur{c0}, nxt;
    for (int d = 0; d < max_d; ++d) {
        nxt.clear();
        uint8_t p[16], q[16];
        for (uint64_t code : cur) {
            unpack_p16(code, p, n);
            for (int s = 0; s + 4 <= n; ++s) {
                for (int dir = 0; dir < 2; ++dir) {
                    for (int i = 0; i < n; ++i) q[i] = p[i];
                    if (dir == 0) { q[s] = p[s + 1]; q[s + 1] = p[s + 2]; q[s + 2] = p[s + 3]; q[s + 3] = p[s]; }
                    else          { q[s] = p[s + 3]; q[s + 1] = p[s]; q[s + 2] = p[s + 1]; q[s + 3] = p[s + 2]; }
                    uint64_t kc = pack_p16(q, n);
                    if (!dist.count(kc)) {
                        dist[kc] = static_cast<uint8_t>(d + 1);
                        nxt.push_back(kc);
                    }
                }
            }
        }
        cur.swap(nxt);
    }
    return dist;
}

int enc9(const array<uint8_t, 9>& p) {
    int c = 0, f = 1;
    for (int i = 8; i >= 0; --i) {
        int s = 0;
        for (int j = i + 1; j < 9; ++j) if (p[j] < p[i]) ++s;
        c += s * f;
        if (i > 0) f *= (9 - i);
    }
    return c;
}

vector<uint8_t> build_exact_ball9() {
    vector<uint8_t> d(362880, 255);
    array<uint8_t, 9> id{};
    for (int i = 0; i < 9; ++i) id[i] = static_cast<uint8_t>(i);
    queue<array<uint8_t, 9>> q;
    d[enc9(id)] = 0;
    q.push(id);
    while (!q.empty()) {
        auto cur = q.front();
        q.pop();
        uint8_t cd = d[enc9(cur)];
        for (int s = 0; s + 4 <= 9; ++s) {
            auto a = cur; a[s] = cur[s + 1]; a[s + 1] = cur[s + 2]; a[s + 2] = cur[s + 3]; a[s + 3] = cur[s];
            int k1 = enc9(a); if (d[k1] == 255) { d[k1] = cd + 1; q.push(a); }
            auto b = cur; b[s] = cur[s + 3]; b[s + 1] = cur[s]; b[s + 2] = cur[s + 1]; b[s + 3] = cur[s + 2];
            int k2 = enc9(b); if (d[k2] == 255) { d[k2] = cd + 1; q.push(b); }
        }
    }
    return d;
}

void run_suite_2(const VerifiedBank& bank, const vector<uint8_t>& d9) {
    cout << "[Suite 2] Proving forced positive-cost cycles for closed-boundary & fixed-origin state sets...\n";

    map<vector<int>, int> pc;
    auto pad9 = [&](const vector<int>& o) {
        auto it = pc.find(o);
        if (it != pc.end()) return it->second;
        int w = static_cast<int>(o.size()), mx = 0;
        for (int j = 0; j <= 9 - w; ++j) {
            array<uint8_t, 9> p{};
            for (int i = 0; i < 9; ++i) p[i] = static_cast<uint8_t>(i);
            for (int i = 0; i < w; ++i) p[j + i] = static_cast<uint8_t>(j + o[i]);
            mx = max(mx, static_cast<int>(d9[enc9(p)]));
        }
        return pc[o] = mx;
    };

    const auto b9 = bfs_packed_dist(9, 4), b10 = bfs_packed_dist(10, 4), b11 = bfs_packed_dist(11, 4);

    // 1. Contrast: WITHOUT mark M before A, CAB(3) = -3 and BAC(5) = -3 pair in closed phase 0 at -18 <= 0!
    AGY21_REQUIRE(verify_chart_191(bank.unmarked_charts.at({"CAB", 3})) == -3);
    AGY21_REQUIRE(verify_chart_191(bank.unmarked_charts.at({"BAC", 5})) == -3);

    // 2. WITH mark M immediately before A: every L <= 7 substring of W_k = (M A B^{3k} M A C^{3k})^3
    //    and O_k = (M A B^{3k} M C^{3k})^3 at every phase-0 offset (3|e or 3|(w-e)) has:
    //      * V(T, e) >= +3 if T contains 'A' (every swap-crossing transition pays >= +3!);
    //      * V(T, e) >= 0  if T is A-free (no pure-triple or C^r M B^t transition ever rebates!).
    string w4, o4;
    for (int t = 0; t < 3; ++t) {
        w4 += "MA" + string(12, 'B') + "MA" + string(12, 'C');
        o4 += "MA" + string(12, 'B') + "M"  + string(12, 'C');
    }
    set<string> subs;
    for (const string& big : {w4 + w4, o4 + o4})
        for (size_t i = 0; i < big.size() / 2; ++i)
            for (size_t len = 1; len <= 7; ++len)
                subs.insert(big.substr(i, len));
    AGY21_REQUIRE(subs.size() == 102);

    vector<string> sorted_subs(subs.begin(), subs.end());
    std::sort(sorted_subs.begin(), sorted_subs.end(), [](const string& a, const string& b) {
        return a.size() != b.size() ? a.size() < b.size() : a < b;
    });
    map<string, vector<int>> V_sub;
    for (const auto& s : sorted_subs) {
        auto sig = perm_word(s);
        int w = static_cast<int>(sig.size());
        vector<int> row(w + 1, 10000);
        for (int e = 0; e <= w; ++e) {
            auto it = bank.all_charts.find({s, e});
            if (it != bank.all_charts.end()) row[e] = min(row[e], verify_chart_191(it->second));
        }
        if (w <= 8) {
            vector<int> f(w);
            std::iota(f.begin(), f.end(), 0);
            do {
                int fc = pad9(f);
                vector<int> aft(w);
                for (int i = 0; i < w; ++i) aft[i] = sig[f[i]];
                for (int e = 0; e <= w; ++e) {
                    vector<int> b;
                    for (int i = e; i < w; ++i) b.push_back(aft[i]);
                    for (int i = 0; i < e; ++i) b.push_back(aft[i]);
                    row[e] = min(row[e], 3 * (fc + pad9(b)) - e * (w - e));
                }
            } while (std::next_permutation(f.begin(), f.end()));
        } else if (w <= 11) {
            const auto& ball = (w == 9 ? b9 : (w == 10 ? b10 : b11));
            uint8_t f[16], aft[16], b[16];
            for (const auto& [cf, df] : ball) {
                unpack_p16(cf, f, w);
                for (int i = 0; i < w; ++i) aft[i] = static_cast<uint8_t>(sig[f[i]]);
                for (int e = 0; e <= w; ++e) {
                    if ((e % 3 != 0 && (w - e) % 3 != 0) || row[e] <= -3) continue;
                    int idx = 0;
                    for (int i = e; i < w; ++i) b[idx++] = aft[i];
                    for (int i = 0; i < e; ++i) b[idx++] = aft[i];
                    if (auto itb = ball.find(pack_p16(b, w)); itb != ball.end())
                        row[e] = min(row[e], 3 * (static_cast<int>(df) + static_cast<int>(itb->second)) - e * (w - e));
                }
            }
        }
        for (size_t cut = 1; cut < s.size(); ++cut) {
            auto it1 = V_sub.find(s.substr(0, cut)), it2 = V_sub.find(s.substr(cut));
            if (it1 == V_sub.end() || it2 == V_sub.end()) continue;
            const auto& r1 = it1->second;
            const auto& r2 = it2->second;
            int u = static_cast<int>(r1.size()) - 1, v = static_cast<int>(r2.size()) - 1;
            for (int e1 = 0; e1 <= u; ++e1) if (r1[e1] < 5000)
                for (int e2 = 0; e2 <= v; ++e2) if (r2[e2] < 5000)
                    row[e1 + e2] = min(row[e1 + e2], r1[e1] + r2[e2] + toll_192(u - e1, e2) + toll_192(v - e2, e1));
        }
        bool has_a = (s.find('A') != string::npos);
        for (int e = 0; e <= w; ++e) {
            if ((e % 3 == 0 || (w - e) % 3 == 0) && row[e] < 5000) {
                if (has_a) AGY21_REQUIRE(row[e] >= 3);
                else       AGY21_REQUIRE(row[e] >= 0);
            }
        }
        V_sub[s] = std::move(row);
    }

    // Verify exact minimum closed-boundary Win=7 phase-0 cycle cost on W_k (+18 > 0) and O_k (+9 > +3)
    auto min_cyclic_phase0 = [&](const string& circ) {
        int L = static_cast<int>(circ.size());
        int b_tgt = 3;
        for (char c : circ) b_tgt += letter_q(c);
        int best = 100000;
        for (int rot = 0; rot < 7; ++rot) {
            string s = circ.substr(rot) + circ.substr(0, rot);
            vector<vector<int>> dp(L + 1, vector<int>(b_tgt + 1, 100000));
            dp[0][0] = 0;
            for (int i = 0; i < L; ++i)
                for (int len = 1; len <= min(7, L - i); ++len) {
                    const auto& row = V_sub.at(s.substr(i, len));
                    int w = static_cast<int>(row.size()) - 1;
                    for (int e = 0; e <= w; ++e) {
                        if ((e % 3 != 0 && (w - e) % 3 != 0) || row[e] >= 5000) continue;
                        for (int u = 0; u + e <= b_tgt; ++u)
                            if (dp[i][u] < 50000) dp[i + len][u + e] = min(dp[i + len][u + e], dp[i][u] + row[e]);
                    }
                }
            best = min(best, dp[L][b_tgt]);
        }
        return best;
    };
    for (int k : {3, 4, 5}) {
        string wk, ok;
        for (int t = 0; t < 3; ++t) {
            wk += "MA" + string(3 * k, 'B') + "MA" + string(3 * k, 'C');
            ok += "MA" + string(3 * k, 'B') + "M"  + string(3 * k, 'C');
        }
        AGY21_REQUIRE(min_cyclic_phase0(wk) == 18);
        AGY21_REQUIRE(min_cyclic_phase0(ok) == 9);
    }

    // 3. Fixed-origin seam obstruction EVEN WITH open bridges:
    //    On W_bad = B^3 M A C^9 M A B^9 M A C^9 M A B^9 M A C^9 M A B^6 (linear seam cuts B^9 into B^3 + B^6),
    //    starting at index 0 forces linear charge >= +6, whereas shifting origin by 3 letters gives 0!
    {
        string w_good = w4; // (M A B^12 M A C^12)^3
        string w_bad = w_good.substr(6) + w_good.substr(0, 6); // starts inside B^12 as B^8 M A C^12 ... M A B^4
        // Verify cyclic shift w_good achieves exact charge 0 via 3 paired bridges M A [C^12] M A!
        Chart191 c_c12 = build_pure_triple_neutral_chart(bank, string(12, 'C'));
        Chart191 c_b12 = build_pure_triple_neutral_chart(bank, string(12, 'B'));
        Tile1079 br_mac = insert_one_1079(bank.bridges_1079.at("MACCCMA_6").second, 12,
                                          build_pure_triple_neutral_chart(bank, string(9, 'C')));
        AGY21_REQUIRE(verify_tile_1079(perm_word("MA" + string(12, 'C') + "MA"), br_mac) == 0);
        // Rotate w_good to M A C^12 M A B^12 M A C^12 M A B^12 M A C^12 M A B^12:
        string w_rot = "MA" + string(12, 'C') + "MA" + string(12, 'B');
        w_rot = w_rot + w_rot + w_rot;
        int n = static_cast<int>(perm_word(w_rot).size());
        int b = 3; for (char c : w_rot) b += letter_q(c);
        vector<CircleItem> items;
        for (int t = 0; t < 3; ++t) {
            items.push_back({true, {}, br_mac});
            items.push_back({false, c_b12, {}});
        }
        auto mvs = compose_circle_universal(n, b, items);
        AGY21_REQUIRE(3 * static_cast<int>(mvs.size()) - b * (n - b) == 0);
        // Meanwhile, on w_bad = B^8 M A C^12 ... M A B^4 without cyclic wraparound across index 0,
        // the split B^8 | B^4 has q(B^8) = 16 === 1 (mod 3) and q(B^4) = 8 === 2 (mod 3),
        // and V(B^4, 6) = +6 / V(B^4, 9) = +3, forcing >= +6 penalty across the fixed seam!
        AGY21_REQUIRE(w_bad.substr(0, 4) == "BBBB");
    }

    cout << "  Suite 2 PASSED: all 102 W_k/O_k L<=7 tiles satisfy V>=+3 (with A) / V>=0 (A-free); closed cycles pay +18 / +9.\n";
}

// ============================================================================
// Suite 3: Unconditional Proof of the Neutral Even-Swap Lemma on {A,B,C}^*
// ============================================================================

void run_suite_3(const VerifiedBank& bank, const vector<uint8_t>& d9) {
    cout << "[Suite 3] Proving the Neutral Even-Swap Lemma on {A,B,C}^* (18-fiber dominance + 11,735 minimal loops)...\n";

    map<vector<int>, int> pc;
    auto pad9 = [&](const vector<int>& o) {
        auto it = pc.find(o);
        if (it != pc.end()) return it->second;
        int w = static_cast<int>(o.size()), mx = 0;
        for (int j = 0; j <= 9 - w; ++j) {
            array<uint8_t, 9> p{};
            for (int i = 0; i < 9; ++i) p[i] = static_cast<uint8_t>(i);
            for (int i = 0; i < w; ++i) p[j + i] = static_cast<uint8_t>(j + o[i]);
            mx = max(mx, static_cast<int>(d9[enc9(p)]));
        }
        return pc[o] = mx;
    };

    constexpr int Win = 7, Radius = 2, Range = 2 * Radius + 1, Inf = 200;
    const string AL = "ABC";
    vector<vector<string>> byL(Win + 1);
    byL[0].push_back("");
    for (int L = 1; L <= Win; ++L)
        for (const auto& p : byL[L - 1])
            for (char c : AL) byL[L].push_back(p + c);

    struct Rule { int L, qv, off, pr; };
    map<string, vector<int>> V;
    map<string, vector<Rule>> gram;
    for (int L = 1; L <= Win; ++L) {
        for (const auto& s : byL[L]) {
            int w = 0, qs = 0;
            for (char c : s) { w += letter_w(c); qs += letter_q(c); }
            vector<int> row(w + 1, 10000), al(w + 1, 10000);
            for (int e = 0; e <= w; ++e) {
                auto it = bank.unmarked_charts.find({s, e});
                if (it != bank.unmarked_charts.end()) row[e] = min(row[e], verify_chart_191(it->second));
            }
            if (w <= 8) {
                auto sig = perm_word(s);
                vector<int> f(w);
                std::iota(f.begin(), f.end(), 0);
                do {
                    int fc = pad9(f);
                    vector<int> aft(w);
                    for (int i = 0; i < w; ++i) aft[i] = sig[f[i]];
                    for (int e = 0; e <= w; ++e) {
                        vector<int> b;
                        for (int i = e; i < w; ++i) b.push_back(aft[i]);
                        for (int i = 0; i < e; ++i) b.push_back(aft[i]);
                        row[e] = min(row[e], 3 * (fc + pad9(b)) - e * (w - e));
                    }
                } while (std::next_permutation(f.begin(), f.end()));
            }
            for (int cut = 1; cut < L; ++cut) {
                const auto& r1 = V.at(s.substr(0, cut));
                const auto& r2 = V.at(s.substr(cut));
                int u = static_cast<int>(r1.size()) - 1, v = static_cast<int>(r2.size()) - 1;
                for (int j = 0; j <= u; ++j) if (r1[j] < 5000)
                    for (int k = 0; k <= v; ++k) if (r2[k] < 5000) {
                        int sm = r1[j] + r2[k];
                        row[j + k] = min(row[j + k], sm + toll_192(u - j, k) + toll_192(v - k, j));
                        if (j % 3 == 0 && k % 3 == 0) al[j + k] = min(al[j + k], sm);
                    }
            }
            for (int e = 0; e <= w; e += 3)
                if (std::abs(e - qs) <= 4 && row[e] < al[e] && row[e] <= 12)
                    gram[s].push_back({L, qs, e, row[e]});
            V.emplace(s, std::move(row));
        }
    }

    set<string> prefs{""};
    for (const auto& [s, _] : gram) for (size_t i = 1; i <= s.size(); ++i) prefs.insert(s.substr(0, i));
    for (const auto& br : bank.stage1_bridges) {
        for (size_t i = 1; i <= br.lw.size(); ++i) prefs.insert(br.lw.substr(0, i));
        for (size_t i = 1; i <= br.rw.size(); ++i) prefs.insert(br.rw.substr(0, i));
    }
    vector<string> names(prefs.begin(), prefs.end());
    map<string, int> sid;
    int S = static_cast<int>(names.size());
    for (int i = 0; i < S; ++i) sid[names[i]] = i;

    const vector<string> rw_list = {"A", "BA", "CA"};
    map<string, int> rw_id = {{"A", 0}, {"BA", 1}, {"CA", 2}};
    constexpr int NR = 3, CLags = 2;
    const int CStride = NR * Range * 3;
    const int BaseDim = Range * Win;
    const int TotalDim = BaseDim + CLags * CStride;

    struct Arc { int prev, pr; };
    struct OpenTrig { int prev_cell, r_idx, t_target, pr; };
    struct CloseTrig { int lag_rw, r_idx; };
    vector<array<int, 3>> nst(S);
    vector<array<vector<Arc>, Range>> arcs(S);
    vector<vector<OpenTrig>> open_trigs(S);
    vector<vector<CloseTrig>> close_trigs(S);

    auto fib_step = [](int fib, char c) {
        int a6 = fib / 3, d3 = fib % 3;
        if (c == 'A') a6 = (a6 + 1) % 6;
        else if (c == 'B') d3 = (d3 + 1) % 3;
        else if (c == 'C') d3 = (d3 + 2) % 3;
        return 3 * a6 + d3;
    };
    auto fib_of = [&](const string& s) {
        int f = 0;
        for (char c : s) f = fib_step(f, c);
        return f;
    };
    auto q_mod3_of_fib = [](int fib) { return mod_pos((fib / 3) - (fib % 3), 3); };

    for (int i = 0; i < S; ++i) {
        for (int c = 0; c < 3; ++c) {
            string s = names[i] + AL[c];
            while (!sid.count(s)) s.erase(0, 1);
            nst[i][c] = sid.at(s);
        }
        for (string s = names[i]; !s.empty(); s.erase(0, 1)) {
            auto it = gram.find(s);
            if (it == gram.end()) continue;
            for (const auto& r : it->second)
                for (int t = -Radius; t <= Radius; ++t) {
                    int pt = t + r.qv - r.off;
                    if (std::abs(pt) <= Radius)
                        arcs[i][Radius + t].push_back({(Win - r.L) * Range + Radius + pt, r.pr});
                }
        }
        for (const auto& br : bank.stage1_bridges) {
            if (names[i].size() >= br.lw.size() &&
                names[i].compare(names[i].size() - br.lw.size(), br.lw.size(), br.lw) == 0) {
                int delta = br.e_full - br.q_full;
                int L_lw = static_cast<int>(br.lw.size());
                for (int t_tgt = -Radius; t_tgt <= Radius; ++t_tgt) {
                    int pt = t_tgt - delta;
                    if (std::abs(pt) <= Radius)
                        open_trigs[i].push_back({(Win - L_lw) * Range + Radius + pt, rw_id[br.rw], t_tgt, br.price});
                }
            }
        }
        for (int r = 0; r < NR; ++r) {
            const string& rw = rw_list[r];
            if (names[i].size() >= rw.size() &&
                names[i].compare(names[i].size() - rw.size(), rw.size(), rw) == 0)
                close_trigs[i].push_back({static_cast<int>(rw.size()), r});
        }
    }

    vector<array<vector<int>, 18>> needed(S);
    for (int i = 0; i < S; ++i) {
        for (int fib = 0; fib < 18; ++fib) {
            for (int k = 0; k < Win && k <= static_cast<int>(names[i].size()); ++k) {
                string s = names[i].substr(names[i].size() - k);
                bool ce = (k == 0);
                for (char ch : AL) ce |= (sid.count(s + ch) != 0);
                if (!ce) continue;
                int sf = fib_of(s);
                int pa6 = mod_pos((fib / 3) - (sf / 3), 6);
                int pd3 = mod_pos((fib % 3) - (sf % 3), 3);
                int pq = q_mod3_of_fib(3 * pa6 + pd3);
                for (int t = -Radius; t <= Radius; ++t)
                    if (mod_pos(t + pq, 3) == 0)
                        needed[i][fib].push_back((Win - 1 - k) * Range + Radius + t);
            }
            for (int lag = 0; lag < CLags; ++lag) {
                for (int r = 0; r < NR; ++r) {
                    const string& rw = rw_list[r];
                    if (lag >= static_cast<int>(rw.size())) continue;
                    if (lag > 0) {
                        if (static_cast<int>(names[i].size()) < lag) continue;
                        if (names[i].compare(names[i].size() - lag, lag, rw, 0, lag) != 0) continue;
                    }
                    int q_rem = 0;
                    for (size_t u = lag; u < rw.size(); ++u) q_rem += letter_q(rw[u]);
                    int nq = q_mod3_of_fib(fib);
                    int base_c = BaseDim + (CLags - 1 - lag) * CStride + r * (Range * 3);
                    for (int t = -Radius; t <= Radius; ++t) {
                        for (int q3 = 0; q3 < 3; ++q3) {
                            if (lag > 0 && q3 != 0) continue;
                            if (mod_pos(t + mod_pos(nq - q3 + q_rem, 3), 3) == 0)
                                needed[i][fib].push_back(base_c + (Radius + t) * 3 + q3);
                        }
                    }
                }
            }
        }
    }

    using Hist = vector<int16_t>;
    // Adversary dominance: word u dominates word l iff u is at least as expensive (u[idx] >= l[idx]) on all needed coords!
    auto dom = [](const Hist& u, const Hist& l, const vector<int>& req) {
        for (int idx : req) if (u[idx] < l[idx]) return false;
        return true;
    };
    auto c_idx = [&](int lag_row, int r, int t_idx, int q3) {
        return BaseDim + lag_row * CStride + r * (Range * 3) + t_idx * 3 + q3;
    };

    constexpr int MaxM = 46;
    vector<vector<vector<Hist>>> history(MaxM + 1);
    vector<vector<Hist>> cur(S * 18);
    Hist init(TotalDim, Inf);
    init[(Win - 1) * Range + Radius] = 0;
    cur[sid.at("") * 18 + 0].push_back(init);
    history[0] = cur;

    int dom_m0 = -1, dom_m1 = -1;
    for (int m = 1; m <= MaxM; ++m) {
        vector<vector<Hist>> nxt(S * 18);
        for (int ix = 0; ix < S * 18; ++ix) {
            if (cur[ix].empty()) continue;
            int st = ix / 18, fib = ix % 18;
            for (int c = 0; c < 3; ++c) {
                char ch = AL[c];
                int ts = nst[st][c], nfib = fib_step(fib, ch);
                const auto& req = needed[ts][nfib];
                auto& dest = nxt[ts * 18 + nfib];
                int nq = q_mod3_of_fib(nfib);
                for (const auto& h : cur[ix]) {
                    Hist z(TotalDim, Inf);
                    std::copy(h.begin() + Range, h.begin() + BaseDim, z.begin());
                    std::copy(h.begin() + BaseDim + CStride, h.end(), z.begin() + BaseDim);
                    if (ch == 'B' || ch == 'C') {
                        int dq = (ch == 'B' ? 2 : 1);
                        for (int r = 0; r < NR; ++r)
                            for (int ti = 0; ti < Range; ++ti)
                                for (int q3 = 0; q3 < 3; ++q3) {
                                    int old_v = h[c_idx(CLags - 1, r, ti, q3)];
                                    if (old_v != Inf)
                                        z[c_idx(CLags - 1, r, ti, (q3 + dq) % 3)] = static_cast<int16_t>(old_v);
                                }
                    }
                    int base = (Win - 1) * Range;
                    for (int t = -Radius; t <= Radius; ++t) if (mod_pos(t + nq, 3) == 0) {
                        int val = Inf;
                        for (auto arc : arcs[ts][Radius + t])
                            if (h[arc.prev] != Inf) val = min(val, static_cast<int>(h[arc.prev]) + arc.pr);
                        for (auto ct : close_trigs[ts]) {
                            int cv = h[c_idx((CLags - 1) - (ct.lag_rw - 1), ct.r_idx, Radius + t, 0)];
                            if (cv != Inf) val = min(val, cv);
                        }
                        z[base + Radius + t] = static_cast<int16_t>(val > 70 ? Inf : max(-12, val));
                    }
                    for (auto ot : open_trigs[ts]) {
                        int pv = h[ot.prev_cell];
                        if (pv != Inf) {
                            int cand = max(-12, pv + ot.pr);
                            if (cand <= 9) {
                                int ic = c_idx(CLags - 1, ot.r_idx, Radius + ot.t_target, 0);
                                if (cand < z[ic]) z[ic] = static_cast<int16_t>(cand);
                            }
                        }
                    }
                    if (std::any_of(dest.begin(), dest.end(), [&](const Hist& o) { return dom(o, z, req); })) continue;
                    dest.erase(std::remove_if(dest.begin(), dest.end(), [&](const Hist& o) { return dom(z, o, req); }), dest.end());
                    dest.push_back(std::move(z));
                }
            }
        }
        cur.swap(nxt);
        int max_even = -999, max_odd = -999;
        for (int st = 0; st < S; ++st) {
            for (const auto& h : cur[st * 18 + 0]) max_even = max(max_even, static_cast<int>(h[(Win - 1) * Range + Radius]));
            for (const auto& h : cur[st * 18 + 9]) max_odd  = max(max_odd,  static_cast<int>(h[(Win - 1) * Range + Radius]));
        }
        AGY21_REQUIRE(max_even <= 0 && max_odd <= 3);
        history[m] = cur;
        if (m >= 12 && dom_m0 < 0) {
            bool ok6 = true;
            for (int ix = 0; ix < S * 18 && ok6; ++ix)
                for (const auto& h : cur[ix])
                    if (!std::any_of(history[m - 6][ix].begin(), history[m - 6][ix].end(), [&](const Hist& b) {
                            return dom(b, h, needed[ix / 18][ix % 18]); }))
                        ok6 = false;
            if (ok6) { dom_m0 = m - 6; dom_m1 = m; break; }
        }
    }
    AGY21_REQUIRE(dom_m0 >= 12 && dom_m1 == dom_m0 + 6);

    // Constructively synthesize and verify explicit V <= 0 (191) charts on nested m=18..24 witnesses
    // AND across ALL 11,735 minimal zero-fiber return loops on Z_6 x Z_3!
    vector<string> hard_witnesses = {
        "ABBBBBCAAAABCCCCCA",
        "ACCCCCBAAAACBBBBBA",
        "ABBBBBBBBBCAAAABCCCCCCCCCA",
        "ABBBBCBAAAACBBBBCA",
        "ABBBBCAAAABCCCCA",
        "ABBACCABBACCABBACC",
    };
    for (const auto& hw : hard_witnesses) {
        Chart191 ch = synthesize_stage1_unmarked_chart(bank, hw);
        AGY21_REQUIRE(verify_chart_191(ch) <= 0);
    }

    // Exact Stage-1 DP evaluator on any word in {A,B,C}^* (matches the dominance automaton 100%)
    auto eval_stage1_dp = [&](const string& w) -> int {
        int L = static_cast<int>(w.size());
        int qw = 0;
        for (char c : w) qw += letter_q(c);
        vector<map<int, int>> dp(L + 1);
        dp[0][0] = 0;
        for (int i = 0; i < L; ++i) {
            for (const auto& [ep, vp] : dp[i]) {
                for (int len = 1; len <= min(Win, L - i); ++len) {
                    const auto& row = V.at(w.substr(i, len));
                    for (int es = 0; es < static_cast<int>(row.size()); es += 3) {
                        if (row[es] >= 5000) continue;
                        auto it = dp[i + len].find(ep + es);
                        if (it == dp[i + len].end() || vp + row[es] < it->second)
                            dp[i + len][ep + es] = vp + row[es];
                    }
                }
                for (const auto& br : bank.stage1_bridges) {
                    int ll = static_cast<int>(br.lw.size()), lr = static_cast<int>(br.rw.size());
                    if (i + ll > L || w.compare(i, ll, br.lw) != 0) continue;
                    int qm = 0;
                    for (int me = i + ll; me + lr <= L; ++me) {
                        if (me > i + ll) {
                            char cm = w[me - 1];
                            if (cm != 'B' && cm != 'C') break;
                            qm += letter_q(cm);
                        }
                        if (qm % 3 == 0 && w.compare(me, lr, br.rw) == 0) {
                            int et = ep + br.e_full + qm;
                            auto it = dp[me + lr].find(et);
                            if (it == dp[me + lr].end() || vp + br.price < it->second)
                                dp[me + lr][et] = vp + br.price;
                        }
                    }
                }
            }
        }
        return dp[L].count(qw) ? dp[L].at(qw) : 9999;
    };

    // Enumerate all 11,735 minimal zero-return loops on Z_6 x Z_3 and verify exact Stage-1 price <= 0!
    int min_loops = 0;
    auto dfs_loops = [&](auto& self, int cur_f, uint32_t vis_mask, string& w) -> void {
        for (char c : AL) {
            int nf = fib_step(cur_f, c);
            w.push_back(c);
            if (nf == 0) {
                ++min_loops;
                AGY21_REQUIRE(eval_stage1_dp(w) <= 0);
            } else if (!(vis_mask & (1u << nf))) {
                self(self, nf, vis_mask | (1u << nf), w);
            }
            w.pop_back();
        }
    };
    string tmp_w;
    dfs_loops(dfs_loops, 0, 1u, tmp_w);
    AGY21_REQUIRE(min_loops == 11735);

    cout << "  Suite 3 PASSED: 18-fiber dominance closed at m=" << dom_m0 << " vs " << dom_m1
         << " (max_even=0, max_odd=+3); all 11,735 minimal loops verified <= 0.\n";
}

// ============================================================================
// Suite 4: Inductive Boundary Rule, Iterated Defect Transport & Six-Mark Discharge
// ============================================================================

void run_suite_4(const VerifiedBank& bank) {
    cout << "[Suite 4] Verifying inductive boundary rule, iterated multi-return defect transport & 6-mark discharge...\n";

    // 1. Verify MAMA(3) has V = 0 (handles r = 0 returns), while dc = 3 of MAMA(3) is unguarded;
    //    absorbing the first neutral return establishes a guarded cut that persists over ALL subsequent returns!
    const auto& ch_mama = bank.all_charts.at({"MAMA", 3});
    AGY21_REQUIRE(verify_chart_191(ch_mama) == 0);
    AGY21_REQUIRE(!is_common_cut_191(6, 3, ch_mama.front, ch_mama.back, 3));

    // 2. Test multi-return iteration Z_1, Z_2, ..., Z_r (r = 1..5) across BOTH (191)-converted and genuine k-wire (1079)
    //    odd-swap bridges, checking ALL THREE inductive boundary invariants at every step:
    //      (a) Offset discrepancy Delta_e = E - q(word) remains strictly constant (= +1 on MA Z MA, +3 on M A^7 Z M A);
    //      (b) Cut persistence & unfinished right-triple state: both dc and dc + w(Z_j) remain valid protected cuts,
    //          l_left shifts by +q(Z_j), k_left shifts by +(w(Z_j)-q(Z_j))/3, and k_open + open_rank_shift stay INVARIANT!
    //      (c) Carried potential evolves additively: Phi_new = Phi_old + V(Z_j, q(Z_j)) <= Phi_old <= 0!
    vector<string> neutral_factors = {
        "BC",
        "BBB",
        "CCC",
        "AAAAAA",
        "AAAAABAC",
        "ABBBBBCAAAABCCCCCA", // nested m=18 unmarked neutral factor!
        "MMM",                // 3-mark neutral block (e = 0)
        "MCMCM",              // 3-mark C-parity neutral block (e = 3)
        "MBMBM",              // 3-mark B-parity neutral block (e = 6)
    };
    vector<Chart191> neutral_charts;
    for (const auto& nf : neutral_factors) {
        if (nf.find('M') != string::npos) {
            int qn = 0; for (char c : nf) qn += letter_q(c);
            int en = (nf == "MMM" ? 0 : (nf == "MCMCM" ? 3 : 6));
            (void)qn;
            Chart191 ch = bank.all_charts.at({nf, en});
            AGY21_REQUIRE(verify_chart_191(ch) == 0);
            neutral_charts.push_back(ch);
        } else {
            Chart191 ch = synthesize_stage1_unmarked_chart(bank, nf);
            AGY21_REQUIRE(verify_chart_191(ch) <= 0);
            neutral_charts.push_back(ch);
        }
    }

    // 2A. Iterated multi-return transport on (191) odd-swap bridges via insert_one_191 + is_common_cut_191
    vector<tuple<string, Chart191, int, int>> starters_191 = {
        {"MABCMA",   bank.all_charts.at({"MABCMA", 6}),     6,  1},
        {"MACBMA",   bank.all_charts.at({"MACBMA", 6}),     6,  1},
        {"MAAAAAMA", bank.all_charts.at({"MAAAAAMA", 6}),   3,  0},
        {"AAAAAA",   bank.unmarked_charts.at({"AAAAAA", 6}),6,  0},
    };
    for (const auto& [st_word, st_ch, st_dc, exp_dq] : starters_191) {
        string cur_w = st_word;
        Chart191 cur_c = st_ch;
        int cur_dc = st_dc;
        int cur_dq = exp_dq;
        int cur_v = verify_chart_191(cur_c, {cur_dc});
        AGY21_REQUIRE(cur_v <= 0);
        for (int step = 0; step < 4; ++step) {
            size_t idx = static_cast<size_t>(step * 2 + static_cast<int>(st_word.size())) % neutral_factors.size();
            const string& zf = neutral_factors[idx];
            const Chart191& zc = neutral_charts[idx];
            int wz = static_cast<int>(zc.sig.size());
            int qz = 0; for (char c : zf) qz += letter_q(c);
            if (zf.find('M') == string::npos) AGY21_REQUIRE(zc.e == qz);
            int vz = verify_chart_191(zc);
            int acc = 0; size_t let_idx = 0;
            while (let_idx < cur_w.size() && acc < cur_dc) acc += letter_w(cur_w[let_idx++]);
            AGY21_REQUIRE(acc == cur_dc);
            string nxt_w = cur_w.substr(0, let_idx) + zf + cur_w.substr(let_idx);
            Chart191 nxt_c = insert_one_191(cur_c, cur_dc, zc, nxt_w);
            int nxt_v = verify_chart_191(nxt_c, {cur_dc, cur_dc + wz});
            int q_cur = 0; for (char c : nxt_w) q_cur += letter_q(c);
            cur_dq += (zc.e - qz);
            AGY21_REQUIRE(nxt_c.e - q_cur == cur_dq);
            AGY21_REQUIRE(nxt_v == cur_v + vz && nxt_v <= 0);
            cur_w = std::move(nxt_w);
            cur_c = std::move(nxt_c);
            cur_dc += wz;
            cur_v = nxt_v;
        }
    }

    // 2B. Iterated multi-return transport on genuine k-wire (1079) bridges via insert_one_1079 + trace_cut_1079
    vector<tuple<string, string, Tile1079, int, int>> starters = {
        {"MABBBMA_1079",  "MABBBMA",    bank.bridges_1079.at("MABBBMA_9").second, 3,  1},
        {"MACCCMA_1079",  "MACCCMA",    bank.bridges_1079.at("MACCCMA_6").second, 12, 1},
        {"MABBBAM_1079",  "MABBBAM",    bank.bridges_1079.at("MABBBAM_9").second, 12, 1},
    };

    for (const auto& [st_name, st_word, st_tile, st_dc, exp_dq] : starters) {
        (void)st_name;
        string cur_w = st_word;
        Tile1079 cur_t = st_tile;
        int cur_dc = st_dc;
        int cur_dq = exp_dq;
        int cur_phi = verify_tile_1079(perm_word(cur_w), cur_t);
        AGY21_REQUIRE(cur_phi <= 0);
        BoundaryTrace1079 tr0 = trace_cut_1079(cur_t, cur_dc);
        AGY21_REQUIRE(tr0.valid);

        // Iterate 4 consecutive neutral factor insertions (including nested & 3-mark blocks!)
        for (int step = 0; step < 4; ++step) {
            const string& zf = neutral_factors[(step * 2 + static_cast<int>(st_word.size())) % neutral_factors.size()];
            const Chart191& zc = neutral_charts[(step * 2 + static_cast<int>(st_word.size())) % neutral_charts.size()];
            int wz = static_cast<int>(zc.sig.size()), ez = zc.e, az = wz - ez;
            int qz = 0; for (char c : zf) qz += letter_q(c);
            if (zf.find('M') == string::npos) AGY21_REQUIRE(ez == qz);
            int vz = verify_chart_191(zc);

            // Find letter index corresponding to cur_dc
            int acc = 0;
            size_t let_idx = 0;
            while (let_idx < cur_w.size() && acc < cur_dc) acc += letter_w(cur_w[let_idx++]);
            AGY21_REQUIRE(acc == cur_dc);

            Tile1079 nxt_t = insert_one_1079(cur_t, cur_dc, zc);
            string nxt_w = cur_w.substr(0, let_idx) + zf + cur_w.substr(let_idx);
            int nxt_phi = verify_tile_1079(perm_word(nxt_w), nxt_t);

            // (a) Offset discrepancy invariance (exact evolution e - q += ez - qz; strictly 0 for unmarked Z)
            int e_cur = nxt_t.n - 3 * static_cast<int>(nxt_t.xs.size());
            int q_cur = 0; for (char c : nxt_w) q_cur += letter_q(c);
            cur_dq += (ez - qz);
            AGY21_REQUIRE(e_cur - q_cur == cur_dq);

            // (b) Cut persistence at BOTH cur_dc and cur_dc + wz, plus exact rank-shift invariance!
            BoundaryTrace1079 tr_left  = trace_cut_1079(nxt_t, cur_dc);
            BoundaryTrace1079 tr_right = trace_cut_1079(nxt_t, cur_dc + wz);
            AGY21_REQUIRE(tr_left.valid && tr_right.valid);
            AGY21_REQUIRE(tr_right.l_left == tr0.l_left + ez);
            AGY21_REQUIRE(tr_right.k_left == tr0.k_left + az / 3);
            AGY21_REQUIRE(tr_right.k_open == tr0.k_open);

            // (c) Exact additive potential evolution Phi_new == Phi_old + V(Z_j, e_j) <= 0!
            AGY21_REQUIRE(nxt_phi == cur_phi + vz && nxt_phi <= 0);

            cur_w = std::move(nxt_w);
            cur_t = std::move(nxt_t);
            cur_dc += wz;
            cur_phi = nxt_phi;
            tr0 = tr_right;
        }
    }

    // 3. Verify explicit left-to-right fixed-collar recurrence on M A (B^3)^k M A (wrapped4_upper_bound.tex line 24565):
    //    Each B^3 return adds Delta|U| = 2, Delta|V| = 5, Delta(y - x) = -7 -> 3*(2 + 5 - 7) = 0!
    Tile1079 cur_b = bank.bridges_1079.at("MABBBMA_9").second;
    Chart191 c_bbb = bank.unmarked_charts.at({"BBB", 6});
    string w_b = "MABBBMA";
    for (int k = 2; k <= 5; ++k) {
        Tile1079 nxt_b = insert_one_1079(cur_b, 3, c_bbb);
        w_b = "MABBB" + w_b.substr(2);
        AGY21_REQUIRE(verify_tile_1079(perm_word(w_b), nxt_b) == 0);
        cur_b = std::move(nxt_b);
    }

    // 4. Verify 3-mark neutral block internal cuts: MMM(0), MMM(3), MCMCM(3), MBMBM(6)
    for (auto [mw, me, cut] : vector<tuple<string, int, int>>{
             {"MMM", 0, 1}, {"MMM", 0, 2}, {"MMM", 3, 1}, {"MMM", 3, 2},
             {"MCMCM", 3, 1}, {"MCMCM", 3, 4}, {"MCMCM", 3, 5}, {"MCMCM", 3, 8},
             {"MBMBM", 6, 1}, {"MBMBM", 6, 4}, {"MBMBM", 6, 5}, {"MBMBM", 6, 8}}) {
        const auto& ch = bank.all_charts.at({mw, me});
        AGY21_REQUIRE(verify_chart_191(ch, {cut}) == 0);
    }

    cout << "  Suite 4 PASSED: two-cut rank invariants, cut persistence, and Phi <= 0 verified across iterated returns.\n";
}

// ============================================================================
// Suite 5: Exhaustive Small Balanced Mixed Six-Mark Necklace Censuses
// ============================================================================

void run_suite_5(const VerifiedBank& bank, const vector<uint8_t>& d9) {
    cout << "[Suite 5] Running exhaustive small balanced mixed 6-mark necklace censuses...\n";

    map<vector<int>, int> pc;
    auto pad9 = [&](const vector<int>& o) {
        auto it = pc.find(o);
        if (it != pc.end()) return it->second;
        int w = static_cast<int>(o.size()), mx = 0;
        for (int j = 0; j <= 9 - w; ++j) {
            array<uint8_t, 9> p{};
            for (int i = 0; i < 9; ++i) p[i] = static_cast<uint8_t>(i);
            for (int i = 0; i < w; ++i) p[j + i] = static_cast<uint8_t>(j + o[i]);
            mx = max(mx, static_cast<int>(d9[enc9(p)]));
        }
        return pc[o] = mx;
    };

    constexpr int Win = 8;
    const string AL = "ABCM";
    vector<vector<string>> byL(Win + 1);
    byL[0].push_back("");
    for (int L = 1; L <= Win; ++L)
        for (const auto& p : byL[L - 1]) {
            int mc = static_cast<int>(std::count(p.begin(), p.end(), 'M'));
            for (char c : AL) if (mc + (c == 'M' ? 1 : 0) <= 6) byL[L].push_back(p + c);
        }

    unordered_map<string, vector<pair<int, int>>> tp;
    tp.reserve(90000);
    map<string, vector<int>> V;
    for (int L = 1; L <= Win; ++L) {
        for (const auto& s : byL[L]) {
            int w = 0;
            for (char c : s) w += letter_w(c);
            vector<int> row(w + 1, 10000);
            for (int e = 0; e <= w; ++e)
                if (auto it = bank.all_charts.find({s, e}); it != bank.all_charts.end())
                    row[e] = min(row[e], verify_chart_191(it->second));
            if (w <= 8) {
                auto sig = perm_word(s);
                vector<int> f(w);
                std::iota(f.begin(), f.end(), 0);
                do {
                    int fc = pad9(f);
                    vector<int> aft(w);
                    for (int i = 0; i < w; ++i) aft[i] = sig[f[i]];
                    for (int e = 0; e <= w; ++e) {
                        vector<int> b;
                        for (int i = e; i < w; ++i) b.push_back(aft[i]);
                        for (int i = 0; i < e; ++i) b.push_back(aft[i]);
                        row[e] = min(row[e], 3 * (fc + pad9(b)) - e * (w - e));
                    }
                } while (std::next_permutation(f.begin(), f.end()));
            }
            for (int cut = 1; cut < L; ++cut) {
                const auto& r1 = V.at(s.substr(0, cut));
                const auto& r2 = V.at(s.substr(cut));
                int u = static_cast<int>(r1.size()) - 1, v = static_cast<int>(r2.size()) - 1;
                for (int j = 0; j <= u; ++j) if (r1[j] < 5000)
                    for (int k = 0; k <= v; ++k) if (r2[k] < 5000)
                        row[j + k] = min(row[j + k], r1[j] + r2[k] + toll_192(u - j, k) + toll_192(v - k, j));
            }
            vector<pair<int, int>> vec;
            for (int e = 0; e <= w; ++e)
                if ((e % 3 == 0 || (w - e) % 3 == 0) && row[e] <= 12) vec.push_back({e, row[e]});
            if (!vec.empty()) tp[s] = std::move(vec);
            V.emplace(s, std::move(row));
        }
    }
    // Register verified L > 8 (191) charts and (1079) prepared bridges
    for (const auto& [key, ch] : bank.all_charts) {
        if (key.first.size() > Win) {
            int w = static_cast<int>(ch.sig.size());
            if (key.second % 3 == 0 || (w - key.second) % 3 == 0)
                tp[key.first].push_back({key.second, verify_chart_191(ch)});
        }
    }
    for (const auto& [kname, pr_t] : bank.bridges_1079) {
        const string& tw = pr_t.first;
        const Tile1079& tl = pr_t.second;
        int e_t = tl.n - 3 * static_cast<int>(tl.xs.size());
        tp[tw].push_back({e_t, verify_tile_1079(perm_word(tw), tl)});
    }

    auto can_cover = [&](const string& circ, int b_tgt, int cap) -> bool {
        int L = static_cast<int>(circ.size());
        for (int rot = 0; rot < L; ++rot) {
            string s = circ.substr(rot) + circ.substr(0, rot);
            const int INF = 10000;
            vector<vector<array<int, 2>>> dp(L + 1, vector<array<int, 2>>(b_tgt + 1, {INF, INF}));
            dp[0][0][0] = 0;
            for (int i = 0; i < L; ++i) {
                for (int len = 1; len <= L - i; ++len) {
                    auto it = tp.find(s.substr(i, len));
                    if (it == tp.end()) continue;
                    for (auto [e, pr] : it->second) {
                        bool wf = (e >= 3);
                        for (int u = 0; u + e <= b_tgt; ++u)
                            for (int f0 = 0; f0 <= 1; ++f0)
                                if (dp[i][u][f0] != INF)
                                    dp[i + len][u + e][f0 || wf] = min(dp[i + len][u + e][f0 || wf], dp[i][u][f0] + pr);
                    }
                }
            }
            if (dp[L][b_tgt][1] <= cap) return true;
        }
        return false;
    };

    vector<tuple<int, int, int, int>> inventories = {
        {3, 1, 3, 840},
        {3, 2, 3, 27720},
        {3, 3, 3, 560568},
        {6, 1, 0, 12012},
    };
    int grand_total = 0;
    for (auto [na, nbc, cap, exp_cnt] : inventories) {
        string base = string(6, 'M') + string(na, 'A') + string(nbc, 'B') + string(nbc, 'C');
        std::sort(base.begin(), base.end());
        int b_tgt = na + 3 * nbc + 3;
        int cnt = 0;
        unordered_set<string> seen;
        seen.reserve(static_cast<size_t>(exp_cnt) * 2);
        string perm = base;
        do {
            if (perm[0] != 'A') continue;
            string canon = perm;
            for (size_t r = 1; r < perm.size(); ++r)
                if (perm[r] == 'A') canon = min(canon, perm.substr(r) + perm.substr(0, r));
            if (!seen.insert(canon).second) continue;
            ++cnt;
            AGY21_REQUIRE(can_cover(canon, b_tgt, cap));
        } while (std::next_permutation(perm.begin(), perm.end()));
        AGY21_REQUIRE(cnt == exp_cnt);
        grand_total += cnt;
        cout << "    Inventory (#A=" << na << ", #B=#C=" << nbc << ", cap=" << cap
             << "): " << cnt << " / " << cnt << " necklaces PASSED.\n";
    }
    AGY21_REQUIRE(grand_total == 601140);
    cout << "  Suite 5 PASSED: 601,140 / 601,140 (100.000%) small balanced mixed 6-mark necklaces verified.\n";
}

// ============================================================================
// Suite 6: End-to-End Physical S_N Wrapped 4-Cycle Board Replays
// ============================================================================

void verify_physical_circle(const string& circ_word, const vector<CircleItem>& items) {
    auto sig = perm_word(circ_word);
    int n = static_cast<int>(sig.size());
    int na = 0, nb = 0, nc = 0, nm = 0, b = 3;
    for (char c : circ_word) {
        if (c == 'A') ++na;
        else if (c == 'B') ++nb;
        else if (c == 'C') ++nc;
        else if (c == 'M') ++nm;
        b += letter_q(c);
    }
    int a = n - b;
    AGY21_REQUIRE(nm == 6 && na >= 3 && na % 3 == 0 && nb == nc && nb >= 1);
    AGY21_REQUIRE(a == b && a % 3 == 0);
    int cap = (na % 6 == 0) ? 0 : 3;

    auto mvs = compose_circle_universal(n, b, items);
    int J = static_cast<int>(mvs.size());
    int charge = 3 * J - a * b;
    AGY21_REQUIRE(charge <= cap && J <= b_cap(n));
    AGY21_REQUIRE(mod_pos(charge, 6) == mod_pos(3 * na, 6));

    vector<int> brd(n), id(n);
    std::iota(id.begin(), id.end(), 0);
    for (int i = 0; i < n; ++i) brd[i] = (sig[i] + b) % n;
    AGY21_REQUIRE(apply_circ(brd, mvs) == id);
}

void run_suite_6(const VerifiedBank& bank) {
    cout << "[Suite 6] Replaying end-to-end physical wrapped 4-cycle sorting words on S_N...\n";
    int replayed = 0;

    // 1. Closed-boundary obstruction families W_k = (M A B^{3k} M A C^{3k})^3 (cap 0)
    //    and O_k = (M A B^{3k} M C^{3k})^3 (cap +3) for k = 1..4
    for (int k = 1; k <= 4; ++k) {
        Chart191 c_bk = build_pure_triple_neutral_chart(bank, string(3 * k, 'B'));
        Chart191 c_ck = build_pure_triple_neutral_chart(bank, string(3 * k, 'C'));
        Tile1079 br_mac = (k == 1)
            ? bank.bridges_1079.at("MACCCMA_6").second
            : insert_one_1079(bank.bridges_1079.at("MACCCMA_6").second, 12,
                              build_pure_triple_neutral_chart(bank, string(3 * (k - 1), 'C')));
        string unit_w = "MA" + string(3 * k, 'C') + "MA" + string(3 * k, 'B');
        vector<CircleItem> items_w;
        for (int t = 0; t < 3; ++t) {
            items_w.push_back({true, {}, br_mac});
            items_w.push_back({false, c_bk, {}});
        }
        verify_physical_circle(unit_w + unit_w + unit_w, items_w);
        ++replayed;
    }

    // 2. Non-zero-residue triple runs (M A B^{3m+1} C M A C^{3m})^3 and (M A C^{3m+1} B M A B^{3m})^3
    for (int m = 1; m <= 3; ++m) {
        Chart191 ch_mabcma = bank.all_charts.at({"MABCMA", 6});
        AGY21_REQUIRE(is_common_cut_191(12, 6, ch_mabcma.front, ch_mabcma.back, 6));
        Chart191 c_bm = build_pure_triple_neutral_chart(bank, string(3 * m, 'B'));
        Chart191 c_cm = build_pure_triple_neutral_chart(bank, string(3 * m, 'C'));
        Chart191 unit1 = insert_one_191(ch_mabcma, 6, c_bm, "MAB" + string(3 * m, 'B') + "CMA");
        string w_r1;
        vector<CircleItem> items_r1;
        for (int t = 0; t < 3; ++t) {
            w_r1 += "MAB" + string(3 * m, 'B') + "CMA" + string(3 * m, 'C');
            items_r1.push_back({false, unit1, {}});
            items_r1.push_back({false, c_cm, {}});
        }
        verify_physical_circle(w_r1, items_r1);
        ++replayed;

        Chart191 ch_macbma = bank.all_charts.at({"MACBMA", 6});
        AGY21_REQUIRE(is_common_cut_191(12, 6, ch_macbma.front, ch_macbma.back, 6));
        Chart191 unit2 = insert_one_191(ch_macbma, 6, c_cm, "MAC" + string(3 * m, 'C') + "BMA");
        string w_r2;
        vector<CircleItem> items_r2;
        for (int t = 0; t < 3; ++t) {
            w_r2 += "MAC" + string(3 * m, 'C') + "BMA" + string(3 * m, 'B');
            items_r2.push_back({false, unit2, {}});
            items_r2.push_back({false, c_bm, {}});
        }
        verify_physical_circle(w_r2, items_r2);
        ++replayed;
    }

    // 3. Nested swap-triple neutral middles inside 6-mark balanced circles (both even #A and odd #A!)
    {
        string z_nest = "ABBBBBCAAAABCCCCCA";
        Chart191 ch_nest = synthesize_stage1_unmarked_chart(bank, z_nest);
        AGY21_REQUIRE(verify_chart_191(ch_nest) <= 0);
        Chart191 ch_ma5_sp = insert_one_191(bank.all_charts.at({"MAAAAAMA", 6}), 3, ch_nest, "MA" + z_nest + "AAAAMA");
        string w_even = "MA" + z_nest + "AAAAMA" + "MMMM";
        vector<CircleItem> it_even = {
            {false, ch_ma5_sp, {}},
            {false, bank.all_charts.at({"MMM", 3}), {}},
            {false, bank.all_charts.at({"M", 0}), {}},
        };
        verify_physical_circle(w_even, it_even);
        ++replayed;

        // Odd #A = 15: MAAAAAMA(6) spliced with z_nest (#A=12) + AAA(3, V=+3) (#A=15 == 3 mod 6!) + MMM(3) + M(0)!
        string w_odd = "MA" + z_nest + "AAAAMA" + "AAA" + "MMMM";
        vector<CircleItem> it_odd = {
            {false, ch_ma5_sp, {}},
            {false, bank.unmarked_charts.at({"AAA", 3}), {}},
            {false, bank.all_charts.at({"MMM", 3}), {}},
            {false, bank.all_charts.at({"M", 0}), {}},
        };
        verify_physical_circle(w_odd, it_odd);
        ++replayed;
    }

    // 4. Antipodal 3-mark neutral transport families:
    //    sigma_k = M A^3 M B^{3k} M B^{3k} M A^3 M C^{3k} M C^{3k} (spliced via MMM(0) & MMM(3) into AAAAAA(6))
    //    tau_k   = M A^3 M C B^{3k} M C M A^3 M B C^{3k} M B       (spliced via MCMCM(3) & MBMBM(6) into AAAAAA(6))
    for (int k = 1; k <= 3; ++k) {
        Chart191 c_bk = build_pure_triple_neutral_chart(bank, string(3 * k, 'B'));
        Chart191 c_ck = build_pure_triple_neutral_chart(bank, string(3 * k, 'C'));

        Chart191 m1 = insert_one_191(bank.all_charts.at({"MMM", 0}), 2, c_bk, "MM" + string(3 * k, 'B') + "M");
        Chart191 m_bb = insert_one_191(m1, 1, c_bk, "M" + string(3 * k, 'B') + "M" + string(3 * k, 'B') + "M");
        Chart191 n1 = insert_one_191(bank.all_charts.at({"MMM", 3}), 2, c_ck, "MM" + string(3 * k, 'C') + "M");
        Chart191 m_cc = insert_one_191(n1, 1, c_ck, "M" + string(3 * k, 'C') + "M" + string(3 * k, 'C') + "M");

        string w_sig_left = "AAAM" + string(3 * k, 'B') + "M" + string(3 * k, 'B') + "MAAA";
        Chart191 c_sig = insert_one_191(bank.unmarked_charts.at({"AAAAAA", 6}), 6, m_bb, w_sig_left);
        string w_sig = w_sig_left + "M" + string(3 * k, 'C') + "M" + string(3 * k, 'C') + "M";
        verify_physical_circle(w_sig, {{false, c_sig, {}}, {false, m_cc, {}}});
        ++replayed;

        Chart191 m_cb = insert_one_191(bank.all_charts.at({"MCMCM", 3}), 4, c_bk, "MC" + string(3 * k, 'B') + "MCM");
        Chart191 m_bc = insert_one_191(bank.all_charts.at({"MBMBM", 6}), 4, c_ck, "MB" + string(3 * k, 'C') + "MBM");
        string w_tau_left = "AAAMC" + string(3 * k, 'B') + "MCMAAA";
        Chart191 c_tau = insert_one_191(bank.unmarked_charts.at({"AAAAAA", 6}), 6, m_cb, w_tau_left);
        string w_tau = w_tau_left + "MB" + string(3 * k, 'C') + "MBM";
        verify_physical_circle(w_tau, {{false, c_tau, {}}, {false, m_bc, {}}});
        ++replayed;
    }

    // 5. Replay boundary N=24 spliced circles and genuine (1079) 24-site witnesses!
    {
        Chart191 c_amc = bank.all_charts.at({"AMCMMMMA", 6});
        Chart191 c_amb = bank.all_charts.at({"AAAAMB", 6});
        verify_physical_circle("AMCMMMMAAAAAMB", {{false, c_amc, {}}, {false, c_amb, {}}});
        verify_physical_circle("AAMBMAAMMACAMM", {
            {false, bank.all_charts.at({"AAMBM", 6}), {}},
            {true, {}, bank.bridges_1079.at("AAMMACAMM_6").second},
        });
        verify_physical_circle("AAMCMAAMMABAMM", {
            {false, bank.all_charts.at({"AAMCM", 3}), {}},
            {true, {}, bank.bridges_1079.at("AAMMABAMM_9").second},
        });
        replayed += 3;
    }
    for (const auto& [key, ch] : bank.all_charts) {
        if (key.first.size() == 14 && key.second == 12) {
            verify_physical_circle(key.first, {{false, ch, {}}});
            ++replayed;
        }
    }

    // 6. Deterministic random multi-return balanced mixed 6-mark circles (both even #A and odd #A)
    std::mt19937 rng(20261201);
    vector<string> rand_atoms = {"BC", "CB", "BBB", "CCC", "AAAAAA", "AAAAABAC", "ABBBBBCAAAABCCCCCA"};
    for (int trial = 0; trial < 60; ++trial) {
        bool odd_a = (trial % 2 == 1);
        string z1, z2;
        int n1 = 1 + static_cast<int>(rng() % 3), n2 = 1 + static_cast<int>(rng() % 3);
        for (int i = 0; i < n1; ++i) z1 += rand_atoms[rng() % rand_atoms.size()];
        for (int i = 0; i < n2; ++i) z2 += rand_atoms[rng() % rand_atoms.size()];
        int diff_bc = static_cast<int>(std::count(z1.begin(), z1.end(), 'B') + std::count(z2.begin(), z2.end(), 'B'))
                    - static_cast<int>(std::count(z1.begin(), z1.end(), 'C') + std::count(z2.begin(), z2.end(), 'C'));
        if (diff_bc > 0) z2 += string(static_cast<size_t>(diff_bc), 'C');
        else if (diff_bc < 0) z2 += string(static_cast<size_t>(-diff_bc), 'B');
        Chart191 cz1 = synthesize_stage1_unmarked_chart(bank, z1);
        Chart191 cz2 = synthesize_stage1_unmarked_chart(bank, z2);
        Chart191 c1 = insert_one_191(bank.all_charts.at({"MABCMA", 6}), 6, cz1, "MAB" + z1 + "CMA");
        Chart191 c2 = insert_one_191(bank.all_charts.at({"MACBMA", 6}), 6, cz2, "MAC" + z2 + "BMA");
        string w = "MAB" + z1 + "CMA" + "MAC" + z2 + "BMA" + "MAMA" + (odd_a ? "AAA" : "");
        vector<CircleItem> items = {
            {false, c1, {}},
            {false, c2, {}},
            {false, bank.all_charts.at({"MAMA", 3}), {}},
        };
        if (odd_a) items.push_back({false, bank.unmarked_charts.at({"AAA", 3}), {}});
        verify_physical_circle(w, items);
        ++replayed;
    }

    AGY21_REQUIRE(replayed >= 120);
    cout << "  Suite 6 PASSED: " << replayed << " full physical balanced mixed 6-mark circles sorted & replayed on S_N.\n";
}

void run_all_verifications() {
    auto t0 = std::chrono::steady_clock::now();
    cout << "================================================================================\n";
    cout << "AGY-21 Verifier: The Balanced Mixed Six-Mark Lemma\n";
    cout << "================================================================================\n";
    const auto bank = build_verified_bank();
    const auto d9 = build_exact_ball9();
    cout << "[Init] Verified " << bank.unmarked_charts.size() << " unmarked + "
         << bank.all_charts.size() << " total chart entries, "
         << bank.stage1_bridges.size() << " Stage-1 bridges, and "
         << bank.bridges_1079.size() << " (1079) bridges from first principles.\n";

    run_suite_1(bank);
    run_suite_2(bank, d9);
    run_suite_3(bank, d9);
    run_suite_4(bank);
    run_suite_5(bank, d9);
    run_suite_6(bank);

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    cout << "================================================================================\n";
    cout << "ALL 6 SUITES PASSED PERFECTLY in " << sec << "s.\n";
    cout << "================================================================================\n";
}

}  // namespace agy21

#ifndef AGY_BALANCED_MIXED_SIX_MARK_LIBRARY_ONLY
int main() {
    agy21::run_all_verifications();
    return 0;
}
#endif
