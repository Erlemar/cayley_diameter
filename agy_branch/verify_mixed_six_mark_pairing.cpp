// ============================================================================
// AGY-20 Standalone C++17 Verifier: The Central Mixed Six-Mark Pairing Lemma
// ============================================================================
// Zero-dependency C++17 verifier (`clang++ -O3 -std=c++17 -Wall -Wextra -Werror`)
// for AGY-20 on wrapped 4-cycle words R_b * sigma over {A=10, B=120, C=201, M=0}
// with six fixed sites M, both swaps and triples (#A >= 1, #B + #C >= 1), and
// |#B - #C| <= 8, priced strictly against the original parent budget
//   Lambda(N, d_orig) = 3 * B_N - a * b,   b = q(sigma) + 3,   a = N - b,
//   B_N = ceil((N^2 + 4) / 12).
//
// Suites:
//   1. Parent Allowance Table Lambda(N, d_orig), 9-Residue Ledger, & Core-Only Unsoundness
//   2. Boundary-Description Obstructions, Incompatible Continuations, & 2-Bit Distinguishing Tag
//   3. General (1079) Protected-Cut Splicing Theorem & Uniform Pairing Across All Z in {B,C}^{<=10}
//   4. Unmarked Mixed Zero-Charge Theorem & Z_6 x Z_3 Loop-Erasure Shell Reduction (11,735 / 34,484)
//   5. Six-Mark Cyclic Iteration, Remaining Odd-Swap Piece, & Multi-Mark Arc Frontier
//   6. End-to-End Physical S_N Circle Replays (108 Concrete 6-Mark Boards Across |d| <= 8)
// ============================================================================

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#define REQUIRE(cond)                                                                      \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            std::cerr << "REQUIRE failed at line " << __LINE__ << ": " #cond << std::endl; \
            std::exit(1);                                                                  \
        }                                                                                  \
    } while (0)

namespace {

using std::array;
using std::cout;
using std::map;
using std::max;
using std::min;
using std::pair;
using std::set;
using std::string;
using std::tuple;
using std::vector;

int mod_pos(int a, int m) {
    int r = a % m;
    return r < 0 ? r + m : r;
}

int floor_div(int a, int b) {
    int q = a / b;
    int r = a % b;
    if (r != 0 && ((r > 0) != (b > 0))) --q;
    return q;
}

int letter_w(char ch) {
    if (ch == 'M') return 1;
    if (ch == 'A') return 2;
    return 3;
}

int letter_q(char ch) {
    if (ch == 'M') return 0;
    if (ch == 'B') return 2;
    return 1;
}

int b_cap(int n) { return (n * n + 15) / 12; }

int parent_lambda(int n, int b) { return 3 * b_cap(n) - (n - b) * b; }

pair<vector<int>, vector<int>> perm_word(const string& word) {
    vector<int> out;
    vector<int> cuts;
    for (size_t idx = 0; idx < word.size(); ++idx) {
        int off = static_cast<int>(out.size());
        if (idx > 0) cuts.push_back(off);
        char ch = word[idx];
        if (ch == 'M') {
            out.push_back(off);
        } else if (ch == 'A') {
            out.push_back(off + 1);
            out.push_back(off);
        } else if (ch == 'B') {
            out.push_back(off + 1);
            out.push_back(off + 2);
            out.push_back(off);
        } else if (ch == 'C') {
            out.push_back(off + 2);
            out.push_back(off);
            out.push_back(off + 1);
        } else {
            REQUIRE(false);
        }
    }
    return {out, cuts};
}

void rot_linear_inplace(vector<int>& arr, int mv) {
    int s = std::abs(mv) - 1;
    int v0 = arr[s], v1 = arr[s + 1], v2 = arr[s + 2], v3 = arr[s + 3];
    if (mv > 0) {
        arr[s] = v1; arr[s + 1] = v2; arr[s + 2] = v3; arr[s + 3] = v0;
    } else {
        arr[s] = v3; arr[s + 1] = v0; arr[s + 2] = v1; arr[s + 3] = v2;
    }
}

vector<int> apply_circ(const vector<int>& perm, const vector<int>& word) {
    int n = static_cast<int>(perm.size());
    vector<int> arr = perm;
    for (int mv : word) {
        REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n);
        int s = std::abs(mv) - 1;
        int i0 = s % n, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
        int v0 = arr[i0], v1 = arr[i1], v2 = arr[i2], v3 = arr[i3];
        if (mv > 0) {
            arr[i0] = v1; arr[i1] = v2; arr[i2] = v3; arr[i3] = v0;
        } else {
            arr[i0] = v3; arr[i1] = v0; arr[i2] = v1; arr[i3] = v2;
        }
    }
    return arr;
}

vector<int> shift_word(int n, int offset, const vector<int>& word) {
    vector<int> out;
    out.reserve(word.size());
    for (int mv : word) {
        int st = mod_pos(offset + std::abs(mv) - 1, n) + 1;
        out.push_back(mv > 0 ? st : -st);
    }
    return out;
}

vector<int> invert_word(const vector<int>& word) {
    vector<int> out;
    out.reserve(word.size());
    for (auto it = word.rbegin(); it != word.rend(); ++it) out.push_back(-(*it));
    return out;
}

int step_cut(int n, int cut, int direction, int mv) {
    int ins = mod_pos(cut - std::abs(mv) + 1, n);
    if (ins < 1 || ins > 3) return cut;
    if (mv > 0) return cut + (direction > 0 ? (4 - ins) : -1);
    return cut + (direction > 0 ? 1 : -ins);
}

struct Chart191 {
    vector<int> sig;
    int e = 0;
    vector<int> front;
    vector<int> back;
};

struct Tile1079 {
    int n = 0;
    vector<int> U;
    vector<int> xs;
    vector<int> ys;
    vector<int> undo_V;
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
    REQUIRE(0 <= ch.e && ch.e <= n);
    vector<int> p(n);
    for (int i = 0; i < n; ++i) p[i] = i;
    for (int mv : ch.front) {
        REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    vector<int> aft(n), q(n);
    for (int i = 0; i < n; ++i) aft[i] = ch.sig[p[i]];
    int idx = 0;
    for (int i = ch.e; i < n; ++i) q[idx++] = aft[i];
    for (int i = 0; i < ch.e; ++i) q[idx++] = aft[i];
    for (int mv : ch.back) {
        REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    for (int i = 0; i < n; ++i) REQUIRE(q[i] == i);
    for (int dc : req_cuts) REQUIRE(is_common_cut_191(n, ch.e, ch.front, ch.back, dc));
    return 3 * static_cast<int>(ch.front.size() + ch.back.size()) - ch.e * (n - ch.e);
}

array<tuple<string, int, vector<int>, vector<int>>, 4> dihedral_4(
    const string& word, int e, const vector<int>& front, const vector<int>& back) {
    vector<int> sig = perm_word(word).first;
    int n = static_cast<int>(sig.size());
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
        REQUIRE(false);
    }
    return out;
}

Chart191 join_two(const Chart191& left, const Chart191& right) {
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

bool can_join_two(const Chart191& left, const Chart191& right) {
    int n = static_cast<int>(left.sig.size());
    int h = static_cast<int>(right.sig.size());
    bool c1 = (n == left.e) || (right.e == 0) || ((n - left.e) % 3 == 0) || (right.e % 3 == 0);
    bool c2 = (n == left.e) || (h == right.e) || ((h - right.e) % 3 == 0) || (left.e % 3 == 0);
    return c1 && c2;
}

Chart191 concatenate_charts(const vector<Chart191>& tiles) {
    REQUIRE(!tiles.empty());
    vector<Chart191> layer = tiles;
    while (layer.size() > 1) {
        bool merged = false;
        for (int pass_id : {0, 1}) {
            for (size_t i = 0; i + 1 < layer.size(); ++i) {
                int n = static_cast<int>(layer[i].sig.size());
                int h = static_cast<int>(layer[i + 1].sig.size());
                int b = layer[i].e, d = layer[i + 1].e;
                bool bi_l = (b % 3 == 0 && (n - b) % 3 == 0) || b == 0 || b == n;
                bool bi_r = (d % 3 == 0 && (h - d) % 3 == 0) || d == 0 || d == h;
                if (pass_id == 0 && !(bi_l && bi_r)) continue;
                if (can_join_two(layer[i], layer[i + 1])) {
                    Chart191 jt = join_two(layer[i], layer[i + 1]);
                    layer[i] = std::move(jt);
                    layer.erase(layer.begin() + static_cast<long>(i + 1));
                    merged = true;
                    break;
                }
            }
            if (merged) break;
        }
        REQUIRE(merged);
    }
    return layer[0];
}

// ============================================================================
// Packet Inflation & General (1079) Protected-Cut Splicing Theorem
// ============================================================================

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
            if (left == 1 && right == 3) {
                emit(i, 1);
            } else if (left == 3 && right == 1) {
                emit(i, -1);
            } else {
                for (int k = 0; k < 3; ++k) emit(i + k, -1);
            }
            moved = true;
            break;
        }
        if (!moved) {
            for (int i = 0; i < size; ++i) REQUIRE(w[i] == i);
            return res;
        }
    }
}

Chart191 insert_many_charts_191(const Chart191& tile, const vector<pair<int, Chart191>>& raw_intervals) {
    vector<pair<int, Chart191>> intervals;
    for (const auto& iv : raw_intervals)
        if (!iv.second.sig.empty()) intervals.push_back(iv);
    std::sort(intervals.begin(), intervals.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    if (intervals.empty()) return tile;

    int n = static_cast<int>(tile.sig.size());
    int b = tile.e;
    struct Piece { int d, at; Chart191 inner; };
    vector<Piece> pieces;
    vector<pair<int, int>> packets;
    int extra = 0, added_left = 0;
    for (const auto& [d, inner] : intervals) {
        int h = static_cast<int>(inner.sig.size());
        REQUIRE(h % 3 == 0 && inner.e % 3 == 0 && is_common_cut_191(n, b, tile.front, tile.back, d));
        pieces.push_back({d, d + extra, inner});
        for (int j = 0; j < inner.e / 3; ++j) packets.push_back({d, -1});
        for (int j = 0; j < (h - inner.e) / 3; ++j) packets.push_back({d, 1});
        extra += h;
        added_left += inner.e;
    }
    int size = n + extra, offset = b + added_left;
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

    vector<int> first;
    for (const auto& pc : pieces) {
        auto sh = shift_word(size, pc.at, pc.inner.front);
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
        auto sh = shift_word(size, pc.at, pc.inner.back);
        second.insert(second.end(), sh.begin(), sh.end());
    }
    vector<int> old(n, 0);
    for (int i = 0; i < n; ++i) {
        int s = i;
        for (const auto& pc : pieces) if (pc.d <= i) s += static_cast<int>(pc.inner.sig.size());
        old[i] = s;
    }
    vector<int> emb(size, 0);
    for (int i = 0; i < n; ++i) emb[old[i]] = old[tile.sig[i]];
    for (const auto& pc : pieces)
        for (size_t j = 0; j < pc.inner.sig.size(); ++j)
            emb[pc.at + static_cast<int>(j)] = pc.at + pc.inner.sig[j];
    return {emb, offset, first, second};
}

int verify_tile_1079(const vector<int>& sig, const Tile1079& tile) {
    int n = tile.n;
    REQUIRE(n == static_cast<int>(sig.size()) && tile.xs.size() == tile.ys.size());
    for (size_t j = 0; j < tile.xs.size(); ++j) {
        REQUIRE(0 <= tile.xs[j] && tile.xs[j] + 3 <= n);
        REQUIRE(0 <= tile.ys[j] && tile.ys[j] + 3 <= n);
        if (j > 0) REQUIRE(tile.xs[j - 1] + 3 <= tile.xs[j] && tile.ys[j - 1] + 3 <= tile.ys[j]);
    }
    vector<int> p(n), q(n), aft(n);
    for (int i = 0; i < n; ++i) p[i] = q[i] = i;
    for (int mv : tile.U) {
        REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(p, mv);
    }
    for (int i = 0; i < n; ++i) aft[i] = sig[p[i]];
    for (int mv : invert_word(tile.undo_V)) {
        REQUIRE(1 <= std::abs(mv) && std::abs(mv) <= n - 3);
        rot_linear_inplace(q, mv);
    }
    vector<int> pos_q(n, 0);
    for (int i = 0; i < n; ++i) pos_q[q[i]] = i;
    for (size_t j = 0; j < tile.xs.size(); ++j)
        for (int t = 0; t < 3; ++t) REQUIRE(pos_q[aft[tile.xs[j] + t]] == tile.ys[j] + t);

    vector<bool> rx(n, false), ry(n, false);
    for (int x : tile.xs) for (int t = 0; t < 3; ++t) rx[x + t] = true;
    for (int y : tile.ys) for (int t = 0; t < 3; ++t) ry[y + t] = true;
    vector<int> la, lq;
    for (int i = 0; i < n; ++i) if (!rx[i]) la.push_back(aft[i]);
    for (int i = 0; i < n; ++i) if (!ry[i]) lq.push_back(q[i]);
    REQUIRE(la == lq);

    int phi = 3 * static_cast<int>(tile.U.size() + tile.undo_V.size());
    for (size_t j = 0; j < tile.xs.size(); ++j) phi += 3 * (tile.ys[j] - tile.xs[j]);
    return phi;
}

bool is_common_cut_1079(const Tile1079& tile, int dc) {
    int n = tile.n;
    auto V_fwd = invert_word(tile.undo_V);
    int la = dc, ra = dc;
    for (int mv : tile.U) {
        la = step_cut(n, la, -1, mv);
        ra = step_cut(n, ra, 1, mv);
    }
    int lc = dc, rc = dc;
    for (int mv : V_fwd) {
        lc = step_cut(n, lc, -1, mv);
        rc = step_cut(n, rc, 1, mv);
    }
    if (!(0 <= la && la <= dc && dc <= ra && ra <= n)) return false;
    if (!(0 <= lc && lc <= dc && dc <= rc && rc <= n)) return false;
    for (int x : tile.xs) if ((x < la && la < x + 3) || (x < ra && ra < x + 3)) return false;
    for (int y : tile.ys) if ((y < lc && lc < y + 3) || (y < rc && rc < y + 3)) return false;
    vector<bool> rx(n, false), ry(n, false);
    for (int x : tile.xs) for (int t = 0; t < 3; ++t) rx[x + t] = true;
    for (int y : tile.ys) for (int t = 0; t < 3; ++t) ry[y + t] = true;
    int l_aft = 0, l_q = 0;
    for (int i = 0; i < la; ++i) if (!rx[i]) ++l_aft;
    for (int i = 0; i < rc; ++i) if (!ry[i]) ++l_q;
    if (l_aft != l_q) return false;
    int px = 0, py = 0;
    for (int x : tile.xs) if (x < ra) ++px;
    for (int y : tile.ys) if (y < lc) ++py;
    return px == py;
}

Tile1079 insert_one_1079(const Tile1079& tile, int dc, const Chart191& inner) {
    int n = tile.n;
    int h = static_cast<int>(inner.sig.size());
    int e_z = inner.e, a_z = h - e_z;
    REQUIRE(h % 3 == 0 && e_z % 3 == 0 && is_common_cut_1079(tile, dc));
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

Tile1079 insert_many_1079(const Tile1079& tile, const vector<pair<int, Chart191>>& raw_intervals) {
    vector<pair<int, Chart191>> intervals = raw_intervals;
    std::sort(intervals.begin(), intervals.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    Tile1079 cur = tile;
    int shift = 0;
    for (const auto& [dc, ch] : intervals) {
        if (ch.sig.empty()) continue;
        cur = insert_one_1079(cur, dc + shift, ch);
        shift += static_cast<int>(ch.sig.size());
    }
    return cur;
}

Tile1079 from_191_to_1079(const Chart191& ch) {
    int n = static_cast<int>(ch.sig.size());
    REQUIRE((n - ch.e) % 3 == 0);
    int kt = (n - ch.e) / 3;
    vector<int> xs(kt), ys(kt);
    for (int j = 0; j < kt; ++j) {
        xs[j] = ch.e + 3 * j;
        ys[j] = 3 * j;
    }
    return {n, ch.front, xs, ys, ch.back};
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
        REQUIRE(rem_d[i] >= 0 && rem_d[i] % hi == 0);
        size_t ni = (i + 1) % m_cnt;
        int nx = cur_x[ni] + (ni == 0 ? n : 0);
        int gi = nx - cur_x[i] - cur_w[i];
        REQUIRE(gi >= 0 && gi + rem_d[ni] - rem_d[i] >= 0);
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
        REQUIRE(prog);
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
    REQUIRE(off == n);
    auto mid = schedule_1069(n, atoms);
    vector<int> out = U_all;
    out.insert(out.end(), mid.begin(), mid.end());
    out.insert(out.end(), V_all.begin(), V_all.end());
    return out;
}

// ============================================================================
// Seed Bank & Uniform {B, C}^* Pairing Builder
// ============================================================================

struct SeedBank {
    map<pair<string, int>, Chart191> charts_191;
    map<string, pair<string, Tile1079>> tiles_1079;
    int n191 = 0;
};

SeedBank load_seed_tables() {
    SeedBank B;
    B.charts_191[{"M", 0}] = {{0}, 0, {}, {}};
    B.charts_191[{"M", 1}] = {{0}, 1, {}, {}};
    B.charts_191[{"MMM", 0}] = {{0, 1, 2}, 0, {}, {}};
    B.charts_191[{"MMM", 3}] = {{0, 1, 2}, 3, {}, {}};
    B.charts_191[{"A", 1}] = {{1, 0}, 1, {}, {}};
    B.charts_191[{"B", 2}] = {{1, 2, 0}, 2, {}, {}};
    B.charts_191[{"C", 1}] = {{2, 0, 1}, 1, {}, {}};

    struct Raw191 { string w; int e; vector<int> f, bk; };
    const vector<Raw191> raw_191 = {
        {"BC", 3, {3}, {2, 1}},
        {"CB", 3, {-1, -2}, {-3}},
        {"BBB", 6, {-6, 3, -6}, {-2, -2, 5}},
        {"CCC", 3, {1, -4, 1}, {5, 5, -2}},
        {"BBCC", 6, {-8, 5, 5, 3, -9, -6}, {6, 9, -3, -4, 2, -5}},
        {"CCBB", 6, {5, -2, 4, 3, -9, -6}, {6, 9, -3, -5, -5, 8}},
        {"BCBC", 6, {-3, 6, 4}, {4, -3, 7, -4, 2, -5, -6, -8, -9}},
        {"AAAAAA", 6, {2, -5, -6}, {6, -3, 6, -4, 9, 8, 6, 5, 2}},
        {"MAMA", 3, {-2}, {-1, -3}},
        {"MAMAMAMA", 6, {-1, -2, -3, -5, -7, -8, 6, 4}, {-4, -5, 8, -5}},
        {"MABCMA", 6, {-8, 5, 4}, {-4, -1, -6, -3, 8, 7, -4, -5, 2}},
        {"MACBMA", 6, {5, 5}, {-4, -1, -5, -2, 7, -5, -2, -6, -8, -9}},
        {"MABBBMA", 9, {6, 8, 8}, {-4, -1, -5, -2, -6, -7, -8, 5, -2, 4, 10, -8, -9, -11, -12}},
        {"MABMA", 3, {-5, 3, 1}, {-4, 2, -5}},
        {"MACMA", 6, {5, 5}, {-1, -2, 5, -2}},
        {"BBM", 3, {-3}, {-2, -3, -4}},
        {"BBM", 4, {2}, {-1, 4, -1}},
        {"BBM", 6, {-3, 4}, {}},
        {"MBB", 3, {}, {4, -1, 4, 3}},
        {"MBB", 6, {}, {1, -2}},
        {"CCM", 3, {1}, {4, -1, -2}},
        {"CCM", 4, {}, {-1, 4, -1, -2}},
        {"MCC", 3, {-3}, {4, -1, 4}},
        {"MCC", 4, {2}, {-1, -2, -3}},
        {"MBBM", 4, {-2}, {4, -1, -3, -5, 4}},
        {"MAMBC", 5, {3, -5}, {5, -2, 1, -3, -4, -6}},
        {"MABBBM", 8, {-9, 6}, {-3, -4, 7, -4, 2, 1, -5, -6, -8, -9, -10}},
        {"MCCCAM", 5, {2, -5}, {8, 7, -4, -1, 7, -9, 6, 5, -2, -3, -10}},
        {"MACBBM", 8, {5, -8}, {-3, -4, 7, -4, 2, 1, -5, 10, 8, -5, 8}},
        {"ABB", 4, {1, -4}, {4, -1, 4}},
        {"BBA", 4, {2, -5, 2}, {-2, 5}},
        {"BAB", 4, {-3, -4}, {-3, -3, 2}},
        {"ACC", 4, {-4, 1, -4}, {4, -1}},
        {"CCA", 4, {-5, 2}, {-2, 5, -2}},
        {"CAC", 4, {3, 2}, {3, 3, -4}},
        {"ABC", 4, {1, -4, 1, -4}, {4}},
        {"ACB", 4, {-4}, {4, -1, 4, -1}},
        {"AB", 3, {1, 1}, {-2}},
        {"AC", 2, {}, {-1, 2, -1}},
        {"MCCCA", 6, {-5}, {-4, -1, -5, -2, -6, -8, 9, -7, -8, 5, -2, -3}},
        {"MABBB", 6, {-5}, {-4, -1, -5, -2, -6, 8, 7, -9, 7, 5, -2, 5}},
        {"MAABAA", 6, {4, 3, -6}, {-4, -1, 6, 9, 6, -3, -4, 7, 8}},
        {"ACAAMA", 6, {5, 4}, {-4, -1, -5, -6, 8, -7, 4, -1, -7, -9}},
        {"MAAAMAAA", 6, {3, -6}, {8, 7, -4, -1, -9, 7, -4, 7, 11, -9, 6, 5, 3, -10}},
        {"AAMAAAAM", 6, {-7, 4}, {-6, 9, 8, -5, 8, 6, 3, -1, -2, -4, -5, -10, -7, -11}},
        {"AMAAAAAM", 6, {-5, -9, -6}, {-6, -3, -7, -8, 6, -3, 2, -4, 1, 11, -8, -5, -9}},
        {"MAAAAMAAAA", 9, {5, -8, -12, -9}, {-7, -4, -1, -8, -5, -2, -9, -6, -10, -7, -11, -12, 9, -8, 5, -2, -8, 5, 15, -12, -9, 15, -12}},
        {"ABAAACAA", 9, {-2, -12, -14, 7, 11, 10, -3, -4, -5, -6, -7, -8, -9}, {-7, -8, -4, -5, 2, 2, -9, -10, 13, -10, 8, -11, -14, 7}},
        {"AAAAABAC", 9, {-3, 4, -7, 4, -13, 10, 9, 8, 7}, {9, 8, 7, 6, 5, 12, 11, 10, 9, 8, 4, -1, 7, 4, -1, -13, -14, 12}},
    };

    for (const auto& r : raw_191) {
        for (const auto& [w2, e2, f2, bk2] : dihedral_4(r.w, r.e, r.f, r.bk)) {
            auto [sig2, _] = perm_word(w2);
            Chart191 ch{sig2, e2, f2, bk2};
            int v2 = verify_chart_191(ch);
            ++B.n191;
            auto it = B.charts_191.find({w2, e2});
            if (it == B.charts_191.end()) {
                B.charts_191[{w2, e2}] = ch;
            } else {
                int n2 = static_cast<int>(sig2.size());
                int v_old = 3 * static_cast<int>(it->second.front.size() + it->second.back.size()) - e2 * (n2 - e2);
                if (v2 < v_old) it->second = ch;
            }
        }
        auto [sig0, _] = perm_word(r.w);
        B.charts_191[{r.w, r.e}] = {sig0, r.e, r.f, r.bk};
    }

    struct Raw1079 { string name, w; vector<int> U, xs, ys, V_fwd, cuts; };
    const vector<Raw1079> raw_1079 = {
        {"MAMA_c1", "MAMA", {-2}, {3}, {1}, {3}, {1}},
        {"MABBBMA_139", "MABBBMA", {-11, 9, 7, 6, -8}, {9, 12}, {2, 9}, {-5, 2, -5, 11, 11}, {1, 3, 9}},
        {"MABBBMA_13_13", "MABBBMA", {-12, 9}, {5, 11}, {2, 7}, {-5, 2, 7, -5, -10}, {1, 3, 13}},
        {"MACCCMA_16_12", "MACCCMA", {-7, -5, 2, -8}, {4, 9, 12}, {2, 6, 9}, {12, 10, 9, -11}, {1, 6, 12}},
        {"MACCCMA_19", "MACCCMA", {4, 11, 11}, {2, 6, 12}, {1, 4, 8}, {3, 6, 8, -11}, {1, 9}},
        {"MABBBAM", "MABBBAM", {2, 8, -11, 8}, {4, 10}, {2, 7}, {-5}, {1, 12, 14}},
        {"MACCCAM", "MACCCAM", {4}, {2, 6, 10}, {1, 4, 8}, {3, 6, 8, -11}, {1, 9, 14}},
        {"MCCCAMA", "MCCCAMA", {-3, -4, 1}, {3, 8, 12}, {0, 7, 10}, {11, 10, -12}, {4, 7, 12}},
        {"MBBBAMA", "MBBBAMA", {-12, 10}, {3, 11}, {1, 7}, {-3, -4, -8, -10}, {1}},
        {"AMBBBMA", "AMBBBMA", {-6, 3, -12, 9}, {5, 11}, {1, 7}, {1, 7, -4, -10}, {}},
        {"MAAAAAMA", "MAAAAAMA", {3, -11, 8}, {5, 10}, {1, 6}, {-3, 7, -4, 6, -9}, {}},
        {"ACCMMBBA", "ACCMMBBA", {2, 8, 7, 12}, {2, 9, 14}, {1, 5, 12}, {1, -8, -15}, {}},
        {"BBAMMCCMA", "BBAMMCCMA", {2, 1, 8, -16}, {3, 10, 14}, {1, 6, 13}, {-8, -9, -15}, {}},
        {"MMBBAMACC", "MMBBAMACC", {4, 3, -9, 14}, {5, 10, 16}, {3, 8, 15}, {10}, {}},
        {"MACCMMBBA", "MACCMMBBA", {3, 9, 8, 13}, {3, 10, 15}, {2, 6, 13}, {2, -9, -16}, {}},
    };

    for (const auto& r : raw_1079) {
        auto [sig, _] = perm_word(r.w);
        Tile1079 tile{static_cast<int>(sig.size()), r.U, r.xs, r.ys, invert_word(r.V_fwd)};
        REQUIRE(verify_tile_1079(sig, tile) <= 0);
        for (int dc : r.cuts) REQUIRE(is_common_cut_1079(tile, dc));
        B.tiles_1079[r.name] = {r.w, tile};
    }
    return B;
}

Chart191 build_first_return_bc(const string& sub, const SeedBank& B) {
    if (sub == "BC") return B.charts_191.at({"BC", 3});
    if (sub == "CB") return B.charts_191.at({"CB", 3});
    if (sub == "BBB") return B.charts_191.at({"BBB", 6});
    if (sub == "CCC") return B.charts_191.at({"CCC", 3});
    if (sub == "BBCC") return B.charts_191.at({"BBCC", 6});
    if (sub == "CCBB") return B.charts_191.at({"CCBB", 6});

    auto rep_chart = [&](const string& unit, int m) {
        vector<Chart191> v(m, B.charts_191.at({unit, 3}));
        return concatenate_charts(v);
    };

    if (sub.front() == 'B' && sub.back() == 'C') {
        int m = static_cast<int>(sub.size()) / 2 - 2;
        string exp = "BB";
        for (int i = 0; i < m; ++i) exp += "CB";
        exp += "CC";
        REQUIRE(sub == exp);
        return insert_many_charts_191(B.charts_191.at({"BBCC", 6}), {{6, rep_chart("CB", m)}});
    }
    if (sub.front() == 'C' && sub.back() == 'B') {
        int m = static_cast<int>(sub.size()) / 2 - 2;
        string exp = "CC";
        for (int i = 0; i < m; ++i) exp += "BC";
        exp += "BB";
        REQUIRE(sub == exp);
        return insert_many_charts_191(B.charts_191.at({"CCBB", 6}), {{6, rep_chart("BC", m)}});
    }
    if (sub.front() == 'B' && sub.back() == 'B') {
        int m = (static_cast<int>(sub.size()) - 3) / 2;
        string exp = "BB";
        for (int i = 0; i < m; ++i) exp += "CB";
        exp += "B";
        REQUIRE(sub == exp);
        return insert_many_charts_191(B.charts_191.at({"BBB", 6}), {{6, rep_chart("CB", m)}});
    }
    int m = (static_cast<int>(sub.size()) - 3) / 2;
    string exp = "CC";
    for (int i = 0; i < m; ++i) exp += "BC";
    exp += "C";
    REQUIRE(sub == exp);
    return insert_many_charts_191(B.charts_191.at({"CCC", 3}), {{6, rep_chart("BC", m)}});
}

Chart191 build_bc_zero_chart(const string& z_str, const SeedBank& B) {
    int diff = 0;
    for (char c : z_str) {
        REQUIRE(c == 'B' || c == 'C');
        diff += (c == 'B' ? 1 : -1);
    }
    REQUIRE(mod_pos(diff, 3) == 0);
    if (z_str.empty()) return {{}, 0, {}, {}};

    vector<Chart191> pieces;
    size_t i = 0, n = z_str.size();
    while (i < n) {
        int s = 0;
        size_t j = i;
        while (j < n) {
            s = mod_pos(s + (z_str[j] == 'B' ? 1 : -1), 3);
            ++j;
            if (s == 0) break;
        }
        pieces.push_back(build_first_return_bc(z_str.substr(i, j - i), B));
        i = j;
    }
    return concatenate_charts(pieces);
}

Tile1079 pair_odd_gaps_across_bc(const string& z0, const string& z, const string& z2, const SeedBank& B) {
    Chart191 ch_z0 = build_bc_zero_chart(z0, B);
    Chart191 ch_z2 = build_bc_zero_chart(z2, B);
    if (z.empty()) {
        REQUIRE(z2.empty());
        return insert_many_1079(B.tiles_1079.at("MAMA_c1").second, {{1, ch_z0}});
    }
    if (z.front() == 'C') {
        int s = 0;
        size_t t1 = 0;
        while (t1 < z.size()) {
            s = mod_pos(s + (z[t1] == 'B' ? 1 : -1), 3);
            ++t1;
            if (s == 0) break;
        }
        string first = z.substr(0, t1);
        string z_rem = z.substr(t1);
        Chart191 ch_rem = build_bc_zero_chart(z_rem, B);
        if (first.back() == 'B') {
            Chart191 ch_mid = build_bc_zero_chart(first.substr(1, first.size() - 2), B);
            auto t191 = insert_many_charts_191(
                B.charts_191.at({"MACBMA", 6}), {{1, ch_z0}, {6, ch_mid}, {9, ch_rem}, {10, ch_z2}});
            return from_191_to_1079(t191);
        }
        int m = (static_cast<int>(first.size()) - 3) / 2;
        string bcm;
        for (int i = 0; i < m; ++i) bcm += "BC";
        REQUIRE(first == "CC" + bcm + "C");
        Chart191 ch_bcm = build_bc_zero_chart(bcm, B);
        if (z_rem.empty() && z2.empty()) {
            return insert_many_1079(B.tiles_1079.at("MACCCMA_19").second, {{1, ch_z0}, {9, ch_bcm}});
        }
        auto t191 = insert_many_charts_191(
            B.charts_191.at({"MACCCMA", 6}), {{1, ch_z0}, {9, ch_bcm}, {12, ch_rem}, {13, ch_z2}});
        return from_191_to_1079(t191);
    }

    if (z.back() == 'C') {
        Chart191 ch_mid = build_bc_zero_chart(z.substr(1, z.size() - 2), B);
        auto t191 = insert_many_charts_191(B.charts_191.at({"MABCMA", 6}), {{1, ch_z0}, {6, ch_mid}, {10, ch_z2}});
        return from_191_to_1079(t191);
    }

    int s = 0;
    size_t last_zero = 0;
    for (size_t idx = 0; idx + 1 < z.size(); ++idx) {
        s = mod_pos(s + (z[idx] == 'B' ? 1 : -1), 3);
        if (s == 0) last_zero = idx + 1;
    }
    string z_pre = z.substr(0, last_zero);
    string suff = z.substr(last_zero);
    Chart191 ch_pre = build_bc_zero_chart(z_pre, B);
    if (suff.front() == 'C') {
        Chart191 ch_mid = build_bc_zero_chart(suff.substr(1, suff.size() - 2), B);
        auto t191 = insert_many_charts_191(
            B.charts_191.at({"MACBMA", 6}), {{1, ch_z0}, {3, ch_pre}, {6, ch_mid}, {10, ch_z2}});
        return from_191_to_1079(t191);
    }
    int m = (static_cast<int>(suff.size()) - 3) / 2;
    string cbm;
    for (int i = 0; i < m; ++i) cbm += "CB";
    REQUIRE(suff == "BB" + cbm + "B");
    Chart191 ch_cbm = build_bc_zero_chart(cbm, B);
    if (z2.empty()) {
        return insert_many_1079(B.tiles_1079.at("MABBBMA_139").second, {{1, ch_z0}, {3, ch_pre}, {9, ch_cbm}});
    }
    auto t191 = insert_many_charts_191(
        B.charts_191.at({"MABBBMA", 9}), {{1, ch_z0}, {3, ch_pre}, {9, ch_cbm}, {13, ch_z2}});
    return from_191_to_1079(t191);
}

// ============================================================================
// Suite 1: Parent Allowance, 9-Residue Ledger, & Core-Only Unsoundness
// ============================================================================

void run_suite_1(const SeedBank& B) {
    cout << "[Suite 1] Verifying parent allowance Lambda(N, d_orig), 9-residue ledger & core-only unsoundness...\n";
    const int kappa[6] = {12, 11, 8, 15, 8, 11};
    int checked = 0;
    for (int n = 9; n <= 300; ++n) {
        if (n == 10) continue;
        for (int d = -8; d <= 8; ++d) {
            if (mod_pos(n - d, 2) != 0) continue;
            int b = (n + d) / 2, a = n - b;
            if (a < 0 || b < 0) continue;
            REQUIRE(parent_lambda(n, b) == (d * d + kappa[n % 6]) / 4);
            ++checked;
        }
    }
    REQUIRE(checked >= 2400);

    struct RouterChk { int ra, rb; string w; int e, max_v; };
    const vector<RouterChk> routers = {
        {0, 1, "MCC", 4, 0},
        {0, 2, "AC", 2, 3},
        {1, 0, "CCM", 3, 0},
        {2, 0, "AB", 3, 3},
        {2, 1, "C", 1, -2},
        {1, 2, "B", 2, -2},
        {1, 1, "ABB", 4, -1},
        {1, 1, "MBBM", 4, 2},
        {2, 2, "MAMBC", 5, -1},
        {2, 2, "MABBBM", 8, -1},
        {2, 2, "MCCCAM", 5, -1},
        {2, 2, "MACBBM", 8, -1},
    };
    for (const auto& rc : routers) {
        const auto& ch = B.charts_191.at({rc.w, rc.e});
        int v = verify_chart_191(ch);
        int a_c = static_cast<int>(ch.sig.size()) - ch.e;
        REQUIRE(a_c % 3 == rc.ra && ch.e % 3 == rc.rb && v <= rc.max_v);
    }

    string w_orig = string("MABBBMAMABBBMAMABBBMA") + string(9, 'C');
    int n_orig = 0, q_orig = 0, d_orig = 0;
    for (char c : w_orig) {
        n_orig += letter_w(c); q_orig += letter_q(c);
        if (c == 'B') ++d_orig; else if (c == 'C') --d_orig;
    }
    int lam_orig = parent_lambda(n_orig, q_orig + 3);

    string w_core = "MABBBMAMABBBMAMABBBMA";
    int n_core = 0, q_core = 0, d_core = 0;
    for (char c : w_core) {
        n_core += letter_w(c); q_core += letter_q(c);
        if (c == 'B') ++d_core; else if (c == 'C') --d_core;
    }
    int lam_core = parent_lambda(n_core, q_core + 3);

    REQUIRE(n_orig == 72 && d_orig == 0 && lam_orig == 3);
    REQUIRE(n_core == 45 && d_core == 9 && lam_core == 24);
    REQUIRE(18 <= lam_core && 18 > lam_orig);

    cout << "  [PASS] Suite 1: " << checked << " (N, d) parent allowances verified; core-only unsoundness "
         << "(Lambda_core=" << lam_core << " vs Lambda_orig=" << lam_orig << " at charge +18) proved.\n";
}

// ============================================================================
// Suite 2: Boundary Obstructions, Incompatible Continuations, & 2-Bit Tag
// ============================================================================

int min_two_part_charge_exact(const string& word, int e) {
    vector<int> sig = perm_word(word).first;
    int n = static_cast<int>(sig.size());

    auto inv_cnt = [&](const vector<int>& arr) {
        int c = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (arr[i] > arr[j]) ++c;
        return c;
    };

    auto ida = [&](auto& self, vector<int>& q, int rem, int inv, int lm) -> bool {
        if (inv == 0) return true;
        if (inv > 3 * rem) return false;
        for (int s = 1; s + 3 <= n; ++s) {
            for (int sg : {1, -1}) {
                int mv = sg * s;
                if (mv == -lm) continue;
                int i = s - 1;
                int x0 = q[i], x1 = q[i + 1], x2 = q[i + 2], x3 = q[i + 3];
                int di = (sg > 0)
                    ? ((x0 < x1 ? 1 : -1) + (x0 < x2 ? 1 : -1) + (x0 < x3 ? 1 : -1))
                    : ((x0 < x3 ? 1 : -1) + (x1 < x3 ? 1 : -1) + (x2 < x3 ? 1 : -1));
                if (inv + di <= 3 * (rem - 1)) {
                    rot_linear_inplace(q, mv);
                    if (self(self, q, rem - 1, inv + di, mv)) {
                        rot_linear_inplace(q, -mv);
                        return true;
                    }
                    rot_linear_inplace(q, -mv);
                }
            }
        }
        return false;
    };

    int start_m = (e * (n - e)) / 3;
    for (int m_tot = start_m; m_tot < start_m + 4; ++m_tot) {
        for (int df = 0; df <= min(4, m_tot); ++df) {
            vector<int> p(n);
            for (int i = 0; i < n; ++i) p[i] = i;
            auto dfs_f = [&](auto& self, int d, int lm) -> bool {
                if (d == df) {
                    vector<int> aft(n), q(n);
                    for (int i = 0; i < n; ++i) aft[i] = sig[p[i]];
                    int idx = 0;
                    for (int i = e; i < n; ++i) q[idx++] = aft[i];
                    for (int i = 0; i < e; ++i) q[idx++] = aft[i];
                    int tb = m_tot - df;
                    int iv = inv_cnt(q);
                    return (iv % 2 == tb % 2) && iv <= 3 * tb && ida(ida, q, tb, iv, 0);
                }
                int s_lo = (d + 1 == df) ? max(1, e - 2) : 1;
                int s_hi = (d + 1 == df) ? min(n - 3, e) : (n - 3);
                for (int s = s_lo; s <= s_hi; ++s) {
                    for (int sg : {1, -1}) {
                        int mv = sg * s;
                        if (mv == -lm) continue;
                        rot_linear_inplace(p, mv);
                        if (self(self, d + 1, mv)) {
                            rot_linear_inplace(p, -mv);
                            return true;
                        }
                        rot_linear_inplace(p, -mv);
                    }
                }
                return false;
            };
            if (dfs_f(dfs_f, 0, 0)) return 3 * m_tot - e * (n - e);
        }
    }
    return 999;
}

void run_suite_2(const SeedBank& B) {
    cout << "[Suite 2] Proving boundary-description obstructions, incompatible continuations & 2-bit tag...\n";

    // Obstruction A1: Exhaustive check of all 6^3 = 216 3-move two-part charts of MAMA(3) on S_6:
    auto [sig6, _] = perm_word("MAMA");
    vector<int> mvs6;
    for (int s = 1; s <= 3; ++s) { mvs6.push_back(s); mvs6.push_back(-s); }
    int v0_cnt = 0, dc3_cnt = 0;
    auto enum_words = [&](auto& self, int ln) -> vector<vector<int>> {
        if (ln == 0) return {{}};
        auto sub = self(self, ln - 1);
        vector<vector<int>> out;
        for (const auto& w : sub)
            for (int m : mvs6) {
                auto nw = w; nw.push_back(m); out.push_back(std::move(nw));
            }
        return out;
    };
    for (int df = 0; df <= 3; ++df) {
        auto fs = enum_words(enum_words, df);
        auto bks = enum_words(enum_words, 3 - df);
        for (const auto& f : fs) {
            vector<int> p = {0, 1, 2, 3, 4, 5};
            for (int m : f) rot_linear_inplace(p, m);
            vector<int> q0 = {sig6[p[3]], sig6[p[4]], sig6[p[5]], sig6[p[0]], sig6[p[1]], sig6[p[2]]};
            for (const auto& bk : bks) {
                auto q = q0;
                for (int m : bk) rot_linear_inplace(q, m);
                if (q == vector<int>{0, 1, 2, 3, 4, 5}) {
                    ++v0_cnt;
                    if (is_common_cut_191(6, 3, f, bk, 3)) ++dc3_cnt;
                }
            }
        }
    }
    REQUIRE(v0_cnt == 2 && dc3_cnt == 0);

    // Obstruction A2: Equinumerous incompatible continuations after X = "MAAA" (Y1="MAAA" -> 0 vs Y2="AAMA" -> +6)
    REQUIRE(min_two_part_charge_exact("MAAAMAAA", 6) == 0);
    REQUIRE(min_two_part_charge_exact("MAAAAAMA", 6) == 6);
    auto [sig14, _c14] = perm_word("MAAAAAMA");
    REQUIRE(verify_tile_1079(sig14, B.tiles_1079.at("MAAAAAMA").second) == 0);

    // Obstruction B: Single color-blind 1-move boundary ports fail across {BC, CB, BBB, CCC, AAAAAA}
    const vector<pair<string, int>> basics = {{"BC", 3}, {"CB", 3}, {"BBB", 6}, {"CCC", 3}, {"AAAAAA", 6}};
    for (int kv_off : {-3, -2, -1, 1, 2, 3}) {
        for (int kv_sg : {1, -1}) {
            int worst_delta = -999;
            for (const auto& [bname, e_z] : basics) {
                vector<int> sig = perm_word("MA" + bname + "MA").first;
                int n = static_cast<int>(sig.size());
                int kt = (n - (3 + e_z)) / 3;
                int st = n - 3 + kv_off;
                if (!(1 <= st && st <= n - 3)) { worst_delta = 999; break; }
                vector<int> q(n);
                for (int i = 0; i < n; ++i) q[i] = i;
                rot_linear_inplace(q, kv_sg * st);
                vector<int> pos_q(n);
                for (int i = 0; i < n; ++i) pos_q[q[i]] = i;
                bool found_le0 = false;
                vector<int> xs, ys;
                auto search_xs = [&](auto& self, int idx, int min_x) -> void {
                    if (found_le0) return;
                    if (idx == kt) {
                        vector<bool> rx(n, false), ry(n, false);
                        for (int x : xs) for (int t = 0; t < 3; ++t) rx[x + t] = true;
                        for (int y : ys) for (int t = 0; t < 3; ++t) ry[y + t] = true;
                        vector<int> la, lq;
                        for (int i = 0; i < n; ++i) if (!rx[i]) la.push_back(sig[i]);
                        for (int i = 0; i < n; ++i) if (!ry[i]) lq.push_back(q[i]);
                        if (la == lq) {
                            int phi = 3;
                            for (int j = 0; j < kt; ++j) phi += 3 * (ys[j] - xs[j]);
                            if (phi <= 0) found_le0 = true;
                        }
                        return;
                    }
                    for (int x = min_x; x <= n - 3 * (kt - idx); ++x) {
                        int y0 = pos_q[sig[x]];
                        if (y0 + 2 < n && pos_q[sig[x + 1]] == y0 + 1 && pos_q[sig[x + 2]] == y0 + 2) {
                            if (ys.empty() || y0 >= ys.back() + 3) {
                                xs.push_back(x); ys.push_back(y0);
                                self(self, idx + 1, x + 3);
                                xs.pop_back(); ys.pop_back();
                            }
                        }
                    }
                };
                search_xs(search_xs, 0, 0);
                if (!found_le0) worst_delta = max(worst_delta, 6);
            }
            REQUIRE(worst_delta > 0);
        }
    }

    for (size_t i = 0; i < 4; ++i) {
        auto tile = pair_odd_gaps_across_bc("", basics[i].first, "", B);
        auto [sig, _lc] = perm_word("MA" + basics[i].first + "MA");
        REQUIRE(verify_tile_1079(sig, tile) == 0);
    }

    cout << "  [PASS] Suite 2: Proved Obstruction A (MAMA(3) dc=3 unguarded; V_191(MAAAAAMA,6)=+6 vs V_191(MAAAMAAA,6)=0), "
         << "Obstruction B (all color-blind 1-move ports fail), & 2-bit tag Phi=0 resolution.\n";
}

// ============================================================================
// Suite 3: (1079) Protected-Cut Splicing & Exhaustive Z in {B,C}^{<=10} Pairing
// ============================================================================

void run_suite_3(const SeedBank& B) {
    cout << "[Suite 3] Verifying (1079) protected-cut splicing & uniform pairing across ALL bi-aligned Z in {B,C}^{<=10}...\n";

    for (const string& w : {"MABCMA", "MACBMA"}) {
        const auto& ch = B.charts_191.at({w, 6});
        for (int dc : {1, 3, 6, 9, 10})
            REQUIRE(is_common_cut_191(static_cast<int>(ch.sig.size()), ch.e, ch.front, ch.back, dc));
    }
    for (const auto& [w, e] : vector<pair<string, int>>{{"BBB", 6}, {"CCC", 3}}) {
        const auto& ch = B.charts_191.at({w, e});
        for (int dc : {3, 6})
            REQUIRE(is_common_cut_191(static_cast<int>(ch.sig.size()), ch.e, ch.front, ch.back, dc));
    }

    int bc_tested = 0;
    for (int length = 0; length <= 10; ++length) {
        for (int mask = 0; mask < (1 << length); ++mask) {
            string z;
            int diff = 0;
            for (int bit = 0; bit < length; ++bit) {
                if ((mask >> bit) & 1) { z += 'B'; ++diff; }
                else                   { z += 'C'; --diff; }
            }
            if (mod_pos(diff, 3) != 0) continue;
            Tile1079 tile = pair_odd_gaps_across_bc("", z, "", B);
            string w_full = "MA" + z + "MA";
            auto [sig, _lc] = perm_word(w_full);
            int phi = verify_tile_1079(sig, tile);
            int e_out = static_cast<int>(sig.size()) - 3 * static_cast<int>(tile.xs.size());
            int q_out = 0;
            for (char c : w_full) q_out += letter_q(c);
            REQUIRE(phi == 0 && e_out == q_out + 1 && e_out % 3 == 0);
            ++bc_tested;
        }
    }
    REQUIRE(bc_tested == 683);

    const vector<tuple<string, string, string>> multi_cases = {
        {"BC", "BC", "CB"},
        {"BBB", "CB", "CCC"},
        {"CCC", "BCBBCC", "BC"},
        {"BCBC", "BBBBBB", "CCC"},
        {"CB", "CCBCCBC", "CB"},
        {"BBB", "BBCBCBB", "BC"},
    };
    for (const auto& [z0, z, z2] : multi_cases) {
        Tile1079 tile = pair_odd_gaps_across_bc(z0, z, z2, B);
        auto [sig, _lc] = perm_word("M" + z0 + "A" + z + "M" + z2 + "A");
        REQUIRE(verify_tile_1079(sig, tile) == 0);
    }

    auto split_abaaacaa = concatenate_charts({B.charts_191.at({"MAABAA", 6}), B.charts_191.at({"ACAAMA", 6})});
    auto [sig_m1, _lc1] = perm_word("MAABAAACAAMA");
    REQUIRE(split_abaaacaa.sig == sig_m1 && verify_chart_191(split_abaaacaa) == 0);

    auto ma7ma = insert_one_1079(B.tiles_1079.at("MAMA_c1").second, 1, B.charts_191.at({"AAAAAA", 6}));
    auto [sig_ma7, _lc7] = perm_word("MAAAAAAAMA");
    REQUIRE(verify_tile_1079(sig_ma7, ma7ma) == 0);

    auto a12 = concatenate_charts({B.charts_191.at({"AAAAAA", 6}), B.charts_191.at({"AAAAAA", 6})});
    auto ma13ma = insert_one_1079(B.tiles_1079.at("MAMA_c1").second, 1, a12);
    auto [sig_ma13, _lc13] = perm_word("M" + string(13, 'A') + "MA");
    REQUIRE(verify_tile_1079(sig_ma13, ma13ma) == 0);

    cout << "  [PASS] Suite 3: All " << bc_tested
         << " bi-aligned Z in {B,C}^{<=10}, simultaneous (Z0,Z,Z2) splices, & M A^(6k+1) M A / mixed #A=6 bridges verified at exact Phi = 0.\n";
}

// ============================================================================
// Suite 4: Unmarked Z_6 x Z_3 Loop-Erasure Shell Reduction (11,735 / 34,484)
// ============================================================================

pair<string, vector<pair<int, string>>> loop_erase_z6_z3(const string& gap) {
    string shell;
    vector<pair<int, int>> states = {{0, 0}};
    map<pair<int, int>, int> pos_map;
    pos_map[{0, 0}] = 0;
    vector<pair<int, string>> chunks;
    for (char ch : gap) {
        auto [ra, rd] = states.back();
        int na = (ra + (ch == 'A' ? 1 : 0)) % 6;
        int nd = (rd + (ch == 'B' ? 1 : (ch == 'C' ? 2 : 0))) % 3;
        pair<int, int> st = {na, nd};
        shell.push_back(ch);
        states.push_back(st);
        auto it = pos_map.find(st);
        if (it != pos_map.end()) {
            int k = it->second;
            string excised = shell.substr(k);
            for (size_t idx = static_cast<size_t>(k + 1); idx < states.size(); ++idx) {
                auto jt = pos_map.find(states[idx]);
                if (jt != pos_map.end() && jt->second > k) pos_map.erase(jt);
            }
            shell.resize(k);
            states.resize(k + 1);
            pos_map[st] = k;
            chunks.push_back({k, excised});
        } else {
            pos_map[st] = static_cast<int>(shell.size());
        }
    }
    return {shell, chunks};
}

void run_suite_4(const SeedBank& B) {
    cout << "[Suite 4] Enumerating Z_6 x Z_3 loop-free shells (34,484) & minimal zero-fiber loops (11,735)...\n";

    int shell_by_a[18] = {};
    int total_shells = 0, min_loops_a0 = 0, min_loops_a6 = 0, min_loops_a12 = 0, max_shell_len = 0;
    array<array<int, 3>, 18> trans{};
    for (int st_id = 0; st_id < 18; ++st_id) {
        int ra = st_id / 3, rd = st_id % 3;
        trans[st_id] = {{((ra + 1) % 6) * 3 + rd, ra * 3 + (rd + 1) % 3, ra * 3 + (rd + 2) % 3}};
    }

    struct Frame { int ln, na, u, mask; };
    vector<Frame> stack = {{0, 0, 0, 1}};
    while (!stack.empty()) {
        auto [ln, na, u, mask] = stack.back();
        stack.pop_back();
        ++total_shells;
        ++shell_by_a[na];
        max_shell_len = max(max_shell_len, ln);
        auto [ta, tb, tc] = trans[u];
        if (ta == 0) {
            if (na + 1 == 6) {
                if (ln + 1 == 6) ++min_loops_a0;
                else             ++min_loops_a6;
            } else if (na + 1 >= 12) {
                ++min_loops_a12;
            }
        } else if (!((mask >> ta) & 1)) {
            stack.push_back({ln + 1, na + 1, ta, mask | (1 << ta)});
        }
        for (int t_bc : {tb, tc}) {
            if (t_bc == 0) {
                if (na == 0)      ++min_loops_a0;
                else if (na == 6) ++min_loops_a6;
                else              ++min_loops_a12;
            } else if (!((mask >> t_bc) & 1)) {
                stack.push_back({ln + 1, na, t_bc, mask | (1 << t_bc)});
            }
        }
    }

    REQUIRE(total_shells == 34484 && max_shell_len == 17);
    const int exp_shells[6] = {5, 25, 125, 625, 3125, 15625};
    for (int k = 0; k < 6; ++k) REQUIRE(shell_by_a[k] == exp_shells[k]);
    REQUIRE(min_loops_a0 == 5 && min_loops_a6 == 11460 && min_loops_a12 == 270);
    REQUIRE(min_loops_a0 + min_loops_a6 + min_loops_a12 == 11735);

    for (const string& wl : {"ABAAACAA", "AAAAABAC"})
        REQUIRE(verify_chart_191(B.charts_191.at({wl, 9})) == 0);

    const vector<string> test_gaps = {
        "BBBBBBCCCCCCAAAAAACBCBA",
        string("BBAABAAACAA") + string(15, 'C') + "AAAAABACCB",
        string(19, 'A') + string(14, 'B') + string(11, 'C'),
        "BCABACABACBBACCCAAABBBCCCAAA",
    };
    for (const auto& g : test_gaps) {
        auto [sh, chs] = loop_erase_z6_z3(g);
        REQUIRE(sh.size() <= 17);
        for (const auto& [_k, z] : chs) {
            int na = 0, d = 0;
            for (char c : z) {
                if (c == 'A') ++na; else if (c == 'B') ++d; else --d;
            }
            REQUIRE(z.size() >= 2 && na % 6 == 0 && mod_pos(d, 3) == 0);
        }
    }

    cout << "  [PASS] Suite 4: Verified exact Z_6 x Z_3 shell counts (" << total_shells
         << " shells <= " << max_shell_len << ", 5+11460+270 = 11,735 minimal zero-fiber loops) & loop-erasure.\n";
}

// ============================================================================
// Suite 5 & Suite 6: Six-Mark Cyclic Iteration & 108 Physical S_N Replays
// ============================================================================

struct CircleSpec {
    string desc;
    string w_str;
    vector<CircleItem> items;
};

vector<CircleSpec> build_verified_circle_specs(const SeedBank& B) {
    auto t191 = [&](const string& w, int e) -> CircleItem {
        return {false, B.charts_191.at({w, e}), {}};
    };
    auto t1079_named = [&](const string& name) -> CircleItem {
        return {true, {}, B.tiles_1079.at(name).second};
    };
    auto t1079_raw = [&](const Tile1079& t) -> CircleItem {
        return {true, {}, t};
    };

    vector<CircleSpec> specs = {
        {"d=0 #A=5 (2,2) MAMBC+MABBBMA+MACCCMA",
         "MAMBCMABBBMAMACCCMA",
         {t191("MAMBC", 5), t1079_named("MABBBMA_13_13"), t1079_named("MACCCMA_16_12")}},
        {"d=0 #A=5 (2,2) MABBBM(8)+MACCCMA(6)+M(BC)AMA(6)",
         "MABBBMMACCCMAMBCAMA",
         {t191("MABBBM", 8), t1079_named("MACCCMA_16_12"), t1079_raw(pair_odd_gaps_across_bc("BC", "", "", B))}},
        {"d=0 #A=5 (2,2) MCCCAM+MABBBMA+MABCMA",
         "MCCCAMMABBBMAMABCMA",
         {t191("MCCCAM", 5), t1079_named("MABBBMA_13_13"), t191("MABCMA", 6)}},
        {"d=0 #A=7 (1,1) ACB(4)+3x MABCMA(6)",
         "ACBMABCMAMABCMAMABCMA",
         {t191("ACB", 4), t191("MABCMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
        {"d=0 #A=7 (1,1) ACB(4)+MABBBMA+MACCCMA+MAAAAAAAMA",
         "ACBMABBBMAMACCCMAMAAAAAAAMA",
         {t191("ACB", 4), t1079_named("MABBBMA_13_13"), t1079_named("MACCCMA_16_12"),
          t1079_raw(insert_one_1079(B.tiles_1079.at("MAMA_c1").second, 1, B.charts_191.at({"AAAAAA", 6})))}},
        {"d=0 #A=6 (0,0) (MABBBMA+CCC)^3",
         "MABBBMACCCMABBBMACCCMABBBMACCC",
         {t1079_named("MABBBMA_13_13"), t191("CCC", 3),
          t1079_named("MABBBMA_13_13"), t191("CCC", 3),
          t1079_named("MABBBMA_13_13"), t191("CCC", 3)}},
        {"d=0 #A=24 (0,0) (M A^4)^6 B^3 C^3",
         "MAAAAMAAAAMAAAAMAAAAMAAAAMAAAABBBCCC",
         {t191("MAAAAMAAAA", 9), t191("MAAAAMAAAA", 9), t191("MAAAAMAAAA", 9), t191("BBB", 6), t191("CCC", 3)}},
        {"d=0 #A=10 (1,1) MCCM(4)+MABCMA(6)+2x MAABAA(6)",
         "MCCMMABCMAMAABAAMAABAA",
         {t191("MCCM", 4), t191("MABCMA", 6), t191("MAABAA", 6), t191("MAABAA", 6)}},
        {"d=+2 #A=2 (1,0) dual of MMBBAMCCCCCCMCCMBBBBBBMACC",
         "ACCMMBBAMCCCCCCMBBMBBBBBBM",
         {t1079_named("ACCMMBBA"), t191("M", 0), t191("CCC", 3), t191("CCC", 3),
          t191("MBB", 6), t191("M", 0), t191("BBB", 6), t191("BBB", 6), t191("M", 0)}},
        {"d=-1 #A=6 (2,1) C(1)+3x MABCMA(6)",
         "CMABCMAMABCMAMABCMA",
         {t191("C", 1), t191("MABCMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
        {"d=+1 #A=6 (1,2) B(2)+MABBBMA(9)+MACCCMA(6)+MABCMA(6)",
         "BMABBBMAMACCCMAMABCMA",
         {t191("B", 2), t1079_named("MABBBMA_13_13"), t1079_named("MACCCMA_16_12"), t191("MABCMA", 6)}},
        {"d=-2 #A=2 (0,1) MCC(4)+MABCMA(6)+MMM(0)",
         "MCCMABCMAMMM",
         {t191("MCC", 4), t191("MABCMA", 6), t191("MMM", 0)}},
        {"d=-3 #A=3 (0,0) MCCCA(6)+MABBBMA(9)+MMM(0)+CCC(3)",
         "MCCCAMABBBMAMMMCCC",
         {t191("MCCCA", 6), t1079_named("MABBBMA_13_13"), t191("MMM", 0), t191("CCC", 3)}},
        {"d=+3 #A=3 (0,0) MCCCA(6)+MABBBMA(9)+MMM(0)+BBB(6)",
         "MCCCAMABBBMAMMMBBB",
         {t191("MCCCA", 6), t1079_named("MABBBMA_13_13"), t191("MMM", 0), t191("BBB", 6)}},
        {"d=-4 #A=6 (2,1) C(1)+CCC(3)+3x MABCMA(6)",
         "CCCCMABCMAMABCMAMABCMA",
         {t191("C", 1), t191("CCC", 3), t191("MABCMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
        {"d=+4 #A=6 (1,2) B(2)+BBB(6)+3x MABCMA(6)",
         "BBBBMABCMAMABCMAMABCMA",
         {t191("B", 2), t191("BBB", 6), t191("MABCMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
        {"d=-5 #A=2 (0,1) MCC(4)+CCC(3)+MABCMA(6)+MMM(0)",
         "MCCCCCMABCMAMMM",
         {t191("MCC", 4), t191("CCC", 3), t191("MABCMA", 6), t191("MMM", 0)}},
        {"d=+6 #A=6 (0,0) 2x MABBBMA(9)+MABCMA(6)",
         "MABBBMAMABBBMAMABCMA",
         {t1079_named("MABBBMA_13_13"), t1079_named("MABBBMA_13_13"), t191("MABCMA", 6)}},
        {"d=-7 #A=6 (2,1) C(1)+2x CCC(3)+3x MABCMA(6)",
         "CCCCCCCMABCMAMABCMAMABCMA",
         {t191("C", 1), t191("CCC", 3), t191("CCC", 3), t191("MABCMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
        {"d=-8 #A=2 (0,1) MCC(4)+2x CCC(3)+MABCMA(6)+MMM(0)",
         "MCCCCCCCCMABCMAMMM",
         {t191("MCC", 4), t191("CCC", 3), t191("CCC", 3), t191("MABCMA", 6), t191("MMM", 0)}},
        {"topology 6-consecutive M^6+A^6+B^3+C^3",
         "MMMMMMAAAAAABBBCCC",
         {t191("MMM", 3), t191("MMM", 0), t191("AAAAAA", 6), t191("BBB", 6), t191("CCC", 3)}},
        {"topology 4+1+1 MMM(0)+M(BCBBCC)AMA+BBM(6)",
         "MMMMBCBBCCAMABBM",
         {t191("MMM", 0), t1079_raw(pair_odd_gaps_across_bc("BCBBCC", "", "", B)), t191("BBM", 6)}},
        {"topology 3+3 MMM(3)+A^6+MMM(0)+B^3+C^3",
         "MMMAAAAAAMMMBBBCCC",
         {t191("MMM", 3), t191("AAAAAA", 6), t191("MMM", 0), t191("BBB", 6), t191("CCC", 3)}},
        {"topology 2+1+1+1+1 ACCMMBBA+MABCMA+MAMA+B^3+C^3",
         "ACCMMBBAMABCMAMAMABBBCCC",
         {t1079_named("ACCMMBBA"), t191("MABCMA", 6), t191("MAMA", 3), t191("BBB", 6), t191("CCC", 3)}},
        {"spliced d=0 1^6 MA(BBCBCBB)MA+MA(CCBCCBC)MA+MABCMA",
         "MABBCBCBBMAMACCBCCBCMAMABCMA",
         {t1079_raw(pair_odd_gaps_across_bc("", "BBCBCBB", "", B)),
          t1079_raw(pair_odd_gaps_across_bc("", "CCBCCBC", "", B)),
          t191("MABCMA", 6)}},
        {"spliced simultaneous (Z0,Z,Z2) M(BC)A(BBB)M(CB)A+MACCCMA+MABCMA",
         "MBCABBBMCBAMACCCMAMABCMA",
         {t1079_raw(pair_odd_gaps_across_bc("BC", "BBB", "CB", B)),
          t1079_named("MACCCMA_16_12"),
          t191("MABCMA", 6)}},
        {"spliced mixed #A=6 middle MA(ABAAACAA)MA+2x MABCMA",
         "MAABAAACAAMAMABCMAMABCMA",
         {t191("MAABAA", 6), t191("ACAAMA", 6), t191("MABCMA", 6), t191("MABCMA", 6)}},
    };
    return specs;
}

void run_suite_5_and_6(const SeedBank& B) {
    cout << "[Suite 5] Verifying six-mark cyclic iteration across |d|<=8, #A parities & multi-mark frontier...\n";
    auto specs = build_verified_circle_specs(B);

    set<int> seen_abs_d;
    int replayed_boards = 0;
    long long total_moves = 0;

    for (const auto& sp : specs) {
        int m_cnt = 0, a_cnt = 0, b_cnt = 0, c_cnt = 0;
        for (char c : sp.w_str) {
            if (c == 'M') ++m_cnt;
            else if (c == 'A') ++a_cnt;
            else if (c == 'B') ++b_cnt;
            else if (c == 'C') ++c_cnt;
        }
        REQUIRE(m_cnt == 6 && a_cnt >= 1 && (b_cnt + c_cnt) >= 1);
        int d_orig = b_cnt - c_cnt;
        REQUIRE(std::abs(d_orig) <= 8);
        seen_abs_d.insert(std::abs(d_orig));

        auto [sig, _lc] = perm_word(sp.w_str);
        int n = static_cast<int>(sig.size());
        int q_sum = 0;
        for (char c : sp.w_str) q_sum += letter_q(c);
        int b = q_sum + 3;
        int cap = b_cap(n);
        int lam = parent_lambda(n, b);

        auto pw = compose_circle_universal(n, b, sp.items);
        int charge = 3 * static_cast<int>(pw.size()) - (n - b) * b;
        REQUIRE(charge <= lam && static_cast<int>(pw.size()) <= cap);

        vector<int> id_n(n);
        for (int i = 0; i < n; ++i) id_n[i] = i;

        // Replay 1: Direct physical board R_b * sigma
        vector<int> board0(n);
        for (int i = 0; i < n; ++i) board0[i] = (sig[i] + b) % n;
        REQUIRE(apply_circ(board0, pw) == id_n);
        ++replayed_boards;
        total_moves += static_cast<long long>(pw.size());

        // Replay 2: Cyclic shift conjugation by +5
        int sh = 5 % n;
        vector<int> board_rot(n);
        for (int i = 0; i < n; ++i) board_rot[i] = (board0[mod_pos(i - sh, n)] + sh) % n;
        auto pw_rot = shift_word(n, sh, pw);
        REQUIRE(apply_circ(board_rot, pw_rot) == id_n);
        ++replayed_boards;
        total_moves += static_cast<long long>(pw_rot.size());

        // Replay 3: Physical inverse board (R_b * sigma)^{-1}
        vector<int> board_inv(n);
        for (int i = 0; i < n; ++i) board_inv[board0[i]] = i;
        auto pw_inv = invert_word(pw);
        REQUIRE(apply_circ(board_inv, pw_inv) == id_n);
        ++replayed_boards;
        total_moves += static_cast<long long>(pw_inv.size());

        // Replay 4: Mirrored reflection J * (R_b * sigma) * J
        vector<int> board_mir(n);
        for (int i = 0; i < n; ++i) board_mir[i] = n - 1 - board0[n - 1 - i];
        vector<int> pw_mir;
        pw_mir.reserve(pw.size());
        for (int m : pw) pw_mir.push_back((m > 0 ? -1 : 1) * (mod_pos(n - std::abs(m) - 3, n) + 1));
        REQUIRE(apply_circ(board_mir, pw_mir) == id_n);
        ++replayed_boards;
        total_moves += static_cast<long long>(pw_mir.size());
    }

    REQUIRE(seen_abs_d.size() == 9 && replayed_boards == 108);

    const string w_sep = "MCCAMCCMBBBBBBMCCMABBMC";
    int n_sep = 0, q_sep = 0, d_sep = 0;
    for (char c : w_sep) {
        n_sep += letter_w(c); q_sep += letter_q(c);
        if (c == 'B') ++d_sep; else if (c == 'C') --d_sep;
    }
    int b_sep = q_sep + 3;
    REQUIRE(n_sep == 55 && b_sep == 28 && d_sep == 1 && parent_lambda(n_sep, b_sep) == 3);

    cout << "  [PASS] Suite 5: All 9 imbalance magnitudes |d| in 0..8, odd/even #A parities, & multi-mark "
         << "witness (N=" << n_sep << ", d=" << d_sep << ", Lambda=3) verified.\n";
    cout << "[Suite 6] Completed " << replayed_boards << " end-to-end physical 6-mark S_N board replays ("
         << total_moves << " wrapped 4-cycles, 100% sorted to id_N within <= B_N).\n";
}

}  // namespace

#ifndef AGY_MIXED_SIX_MARK_PAIRING_LIBRARY_ONLY
int main() {
    auto t0 = std::chrono::steady_clock::now();
    cout << "=== AGY-20 Standalone C++17 Verifier: Central Mixed Six-Mark Pairing Lemma ===\n";
    SeedBank B = load_seed_tables();
    cout << "[Init] Verified " << B.n191 << " dihedral (191) charts and "
         << B.tiles_1079.size() << " (1079) bridge seeds from first principles.\n";
    run_suite_1(B);
    run_suite_2(B);
    run_suite_3(B);
    run_suite_4(B);
    run_suite_5_and_6(B);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    cout << "=== ALL 6 AGY-20 C++17 VERIFICATION SUITES PASSED IN " << dt << "s ===\n";
    return 0;
}
#endif
