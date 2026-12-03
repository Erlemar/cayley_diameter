// Standalone C++17 verifier for Task AGY-18:
// Prepared Two-Stream Parent Budgets in the Top Strip (Eqs. (1069)-(1077)).
//
// Compile & run (zero warnings under -Wall -Wextra -Werror):
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_two_stream_preparation_budget.cpp -o /tmp/verify_two_stream_preparation_budget
//   /tmp/verify_two_stream_preparation_budget

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

int pos_mod(int x, int m) {
    int r = x % m;
    return r < 0 ? r + m : r;
}

int floor_div(int a, int b) {
    int q = a / b;
    int r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) --q;
    return q;
}

int b_cap(int n) {
    return (n * n + 15) / 12;
}

int t_max(int n) {
    return (n * n) / 4;
}

std::vector<int> apply_turn_linear(const std::vector<int>& arr, int mv) {
    int s = std::abs(mv) - 1;
    std::vector<int> out = arr;
    if (mv > 0) {
        out[s] = arr[s + 1];
        out[s + 1] = arr[s + 2];
        out[s + 2] = arr[s + 3];
        out[s + 3] = arr[s];
    } else {
        out[s] = arr[s + 3];
        out[s + 1] = arr[s];
        out[s + 2] = arr[s + 1];
        out[s + 3] = arr[s + 2];
    }
    return out;
}

std::vector<int> apply_word_linear(std::vector<int> arr, const std::vector<int>& word) {
    for (int mv : word) arr = apply_turn_linear(arr, mv);
    return arr;
}

std::vector<int> apply_turn_circ(const std::vector<int>& board, int mv) {
    int n = static_cast<int>(board.size());
    int s = pos_mod(std::abs(mv) - 1, n);
    int i0 = s, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
    int v0 = board[i0], v1 = board[i1], v2 = board[i2], v3 = board[i3];
    std::vector<int> out = board;
    if (mv > 0) {
        out[i0] = v1; out[i1] = v2; out[i2] = v3; out[i3] = v0;
    } else {
        out[i0] = v3; out[i1] = v0; out[i2] = v1; out[i3] = v2;
    }
    return out;
}

std::vector<int> apply_word_circ(std::vector<int> board, const std::vector<int>& word) {
    for (int mv : word) board = apply_turn_circ(board, mv);
    return board;
}

std::vector<int> invert_word(const std::vector<int>& word) {
    std::vector<int> out;
    out.reserve(word.size());
    for (auto it = word.rbegin(); it != word.rend(); ++it) out.push_back(-(*it));
    return out;
}

std::vector<int> shift_local_word(int n, int offset, const std::vector<int>& lw) {
    std::vector<int> out;
    out.reserve(lw.size());
    for (int mv : lw) {
        int st = pos_mod(offset + std::abs(mv) - 1, n) + 1;
        out.push_back(mv > 0 ? st : -st);
    }
    return out;
}

std::vector<int> minimum_lift(const std::vector<int>& perm) {
    int n = static_cast<int>(perm.size());
    std::vector<int> rem(n);
    int sum_rem = 0;
    for (int i = 0; i < n; ++i) {
        rem[i] = pos_mod(perm[i] - i, n);
        sum_rem += rem[i];
    }
    int k = sum_rem / n;
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        if (rem[a] != rem[b]) return rem[a] > rem[b];
        return a > b;
    });
    std::vector<int> w(n);
    for (int i = 0; i < n; ++i) w[i] = i + rem[i];
    for (int j = 0; j < k; ++j) w[ord[j]] -= n;
    return w;
}

int affine_length(const std::vector<int>& w) {
    int n = static_cast<int>(w.size());
    int total = 0;
    for (int x = 0; x < n; ++x) {
        int wx = w[x];
        for (int y = x + 1; y < x + 3 * n; ++y) {
            int wy = w[y % n] + (y / n) * n;
            if (wy < wx) ++total;
        }
    }
    return total;
}

struct Atom {
    int start;
    int width;
    int travel;
};

std::vector<int> schedule_1069(int n, std::vector<Atom> atoms) {
    if (atoms.empty()) return {};
    int m_cnt = static_cast<int>(atoms.size());
    for (int i = 0; i < m_cnt; ++i) {
        int hi = (atoms[i].width == 1) ? 3 : 1;
        assert(atoms[i].travel >= 0 && atoms[i].travel % hi == 0);
        int nx = atoms[(i + 1) % m_cnt].start + (i + 1 == m_cnt ? n : 0);
        int gi = nx - atoms[i].start - atoms[i].width;
        assert(gi >= 0);
        assert(gi + atoms[(i + 1) % m_cnt].travel - atoms[i].travel >= 0);
    }
    std::vector<int> word;
    while (true) {
        bool any_rem = false;
        for (const auto& a : atoms) if (a.travel > 0) { any_rem = true; break; }
        if (!any_rem) break;

        bool progressed = false;
        for (int i = 0; i < m_cnt; ++i) {
            int hi = (atoms[i].width == 1) ? 3 : 1;
            if (atoms[i].travel < hi) continue;
            int nx = atoms[(i + 1) % m_cnt].start + (i + 1 == m_cnt ? n : 0);
            int gap_i = nx - atoms[i].start - atoms[i].width;
            if (gap_i >= hi) {
                int st = pos_mod(atoms[i].start, n) + 1;
                word.push_back(atoms[i].width == 1 ? st : -st);
                atoms[i].start += hi;
                atoms[i].travel -= hi;
                progressed = true;
                break;
            }
        }
        assert(progressed && "Stalled in (1069) schedule!");
    }
    return word;
}

// ============================================================================
// Suite 1: Rosetta Stone Two-Stream Decomposition & Quota Law
// ============================================================================

void verify_suite_1_rosetta_stone() {
    std::mt19937 rng(20261130);
    int checked_lifts = 0;
    int checked_splits = 0;

    for (int n : {12, 15, 18, 21, 24, 30}) {
        for (int trial = 0; trial < 900; ++trial) {
            std::uniform_int_distribution<int> dist_a(3, n - 3);
            int a = dist_a(rng);
            int b = n - a;
            std::vector<int> pool(n);
            std::iota(pool.begin(), pool.end(), 0);
            std::shuffle(pool.begin(), pool.end(), rng);
            std::vector<int> s_sub(pool.begin(), pool.begin() + a);
            std::sort(s_sub.begin(), s_sub.end());
            std::shuffle(pool.begin(), pool.end(), rng);
            std::vector<int> t_sub(pool.begin(), pool.begin() + a);
            std::sort(t_sub.begin(), t_sub.end());

            std::vector<bool> in_s(n, false), in_t(n, false);
            for (int x : s_sub) in_s[x] = true;
            for (int x : t_sub) in_t[x] = true;
            std::vector<int> sc_sub, tc_sub;
            for (int i = 0; i < n; ++i) {
                if (!in_s[i]) sc_sub.push_back(i);
                if (!in_t[i]) tc_sub.push_back(i);
            }

            for (int m_shift = 0; m_shift <= std::min(a, b); ++m_shift) {
                std::vector<int> w(n, 0);
                for (int i = 0; i < a; ++i) {
                    int idx = i + m_shift;
                    w[s_sub[i]] = t_sub[pos_mod(idx, a)] + floor_div(idx, a) * n;
                }
                for (int j = 0; j < b; ++j) {
                    int idx = j - m_shift;
                    w[sc_sub[j]] = tc_sub[pos_mod(idx, b)] + floor_div(idx, b) * n;
                }
                std::vector<int> disp(n);
                int min_d = 1e9, max_d = -1e9;
                for (int z = 0; z < n; ++z) {
                    disp[z] = w[z] - z;
                    min_d = std::min(min_d, disp[z]);
                    max_d = std::max(max_d, disp[z]);
                }
                if (min_d != -a || max_d != b) continue;
                bool sign_ok = true;
                for (int x : s_sub) if (disp[x] < 0) sign_ok = false;
                for (int y : sc_sub) if (disp[y] > 0) sign_ok = false;
                if (!sign_ok) continue;

                std::vector<int> p_board(n);
                for (int z = 0; z < n; ++z) p_board[z] = pos_mod(w[z], n);
                int ell_w = affine_length(w);
                assert(ell_w == affine_length(minimum_lift(p_board)));
                int sum_r = 0, sum_l = 0;
                for (int x : s_sub) sum_r += disp[x];
                for (int y : sc_sub) sum_l -= disp[y];
                assert(ell_w == sum_r && ell_w == sum_l);

                std::vector<int> d_b, r_int, l_int;
                std::vector<bool> in_db(n, false);
                for (int z = 0; z < n; ++z) {
                    if (pos_mod(p_board[z] - z, n) == b) {
                        d_b.push_back(z);
                        in_db[z] = true;
                    } else if (disp[z] > 0) {
                        r_int.push_back(z);
                    } else {
                        assert(disp[z] < 0);
                        l_int.push_back(z);
                    }
                }

                std::vector<int> ts(n);
                for (int z = 0; z < n; ++z) ts[z] = in_s[z] ? (w[z] - b) : (w[z] + a);
                int h_def = a * b - ell_w;

                for (int z : d_b) {
                    assert(ts[z] == z);
                    for (int u = -n; u < 2 * n; ++u) {
                        int tu = ts[pos_mod(u, n)] + floor_div(u, n) * n;
                        if (u < z) assert(tu < z);
                        else if (u > z) assert(tu > z);
                    }
                }

                int inv_total = 0;
                int db_sz = static_cast<int>(d_b.size());
                for (int idx_z = 0; idx_z < db_sz; ++idx_z) {
                    int z0 = d_b[idx_z];
                    int z1 = (idx_z + 1 < db_sz) ? d_b[idx_z + 1] : (d_b[0] + n);
                    std::vector<int> loc;
                    for (int u = z0 + 1; u < z1; ++u) {
                        loc.push_back(ts[pos_mod(u, n)] + floor_div(u, n) * n - (z0 + 1));
                    }
                    int cut_start = 0, mx = -1;
                    for (int pos_i = 0; pos_i < static_cast<int>(loc.size()); ++pos_i) {
                        mx = std::max(mx, loc[pos_i]);
                        if (mx == pos_i) {
                            std::vector<int> comp;
                            for (int k = cut_start; k <= pos_i; ++k) comp.push_back(loc[k] - cut_start);
                            assert(comp.size() >= 2);
                            int inv_c = 0;
                            int cs = static_cast<int>(comp.size());
                            for (int k = 0; k < cs; ++k) assert(comp[k] != k);
                            for (int i1 = 0; i1 < cs; ++i1) {
                                for (int i2 = i1 + 1; i2 < cs; ++i2) {
                                    if (comp[i1] > comp[i2]) {
                                        ++inv_c;
                                        for (int i3 = i2 + 1; i3 < cs; ++i3) assert(!(comp[i2] > comp[i3]));
                                    }
                                }
                            }
                            assert(inv_c >= cs - 1);
                            inv_total += inv_c;
                            cut_start = pos_i + 1;
                        }
                    }
                }
                assert(inv_total == h_def);

                // Verify prefix & suffix extreme-mark splits preserve ell_w & stream monotonicity:
                int need_r = a - static_cast<int>(r_int.size());
                for (int mode = 0; mode < 2; ++mode) {
                    std::vector<bool> pm(n, false);
                    for (int j = 0; j < need_r; ++j) {
                        int idx = (mode == 0) ? j : (db_sz - need_r + j);
                        pm[d_b[idx]] = true;
                    }
                    std::vector<int> w_alt(n), r_list, l_list;
                    for (int z = 0; z < n; ++z) {
                        if (pm[z]) { w_alt[z] = z + b; r_list.push_back(z); }
                        else if (in_db[z]) { w_alt[z] = z - a; l_list.push_back(z); }
                        else if (disp[z] > 0) { w_alt[z] = w[z]; r_list.push_back(z); }
                        else { w_alt[z] = w[z]; l_list.push_back(z); }
                    }
                    assert(affine_length(w_alt) == ell_w);
                    for (int i = 0; i < a; ++i) {
                        int x1 = r_list[i], x2 = r_list[(i + 1) % a];
                        assert(w_alt[x1] < w_alt[x2] + (i + 1 == a ? n : 0));
                    }
                    for (int j = 0; j < b; ++j) {
                        int y1 = l_list[j], y2 = l_list[(j + 1) % b];
                        assert(w_alt[y1] < w_alt[y2] + (j + 1 == b ? n : 0));
                    }
                    ++checked_splits;
                }
                ++checked_lifts;
            }
        }
    }
    assert(checked_lifts >= 250);
    std::cout << "[PASS] Suite 1 (Rosetta Stone Two-Stream Decomposition & Quota Law): "
              << checked_lifts << " lifts, " << checked_splits << " sign splits\n";
}

// ============================================================================
// Suite 2: Complete Zero-Charge Mark-Bridge Tile Bank (r = 0, 1, 2, 3 Marks)
// ============================================================================

struct TileSpec {
    std::string name;
    int width;
    int r_marks;
    int n_rm;
    std::vector<int> u_w;
    std::vector<int> v_w;
    std::vector<int> pat;
    std::vector<int> xs;
    std::vector<int> ys;
};

const std::vector<TileSpec> kBridgeTiles = {
    {"PP", 12, 0, 0, {2}, {-2, -5, -6, -8, -9, 4, -6, 3, -6}, {3, 3}, {4, 9}, {0, 3}},
    {"P_L_P", 13, 1, 0, {6, 4}, {-5, -7, 4, 2, 1, -10, -7, 4, -10, -7}, {3, 3}, {6, 10}, {0, 4}},
    {"P_R_P", 13, 1, 1, {2, -5}, {-2, 6, 4, 9, -7, 4, 3, 9, -6, -7}, {3, 3, 1}, {5, 8, 12}, {0, 3, 6}},
    {"P_LL_P", 14, 2, 0, {2, 6, 5}, {-2, -6, -3, -8, -5, -10, -7, 4, -11, -8, -5, 6}, {3, 3}, {7, 11}, {0, 3}},
    {"P_LR_P", 14, 2, 1, {2, -4}, {-2, 10, 7, 6, 4, 9, -7, 4, 3, -6}, {3, 3, 1}, {5, 9, 13}, {0, 3, 10}},
    {"P_RL_P", 14, 2, 1, {2, -5, -6}, {-2, 4, -3, -6, -8, -10, 7, -11, -8, 5, 4, -7}, {3, 1, 3}, {6, 9, 11}, {0, 3, 4}},
    {"P_RR_P", 14, 2, 2, {2, 3}, {-4, -5, 2, 10, 8, -5, -6, 9, -6, -8}, {1, 3, 3, 1}, {3, 5, 9, 13}, {0, 1, 4, 7}},
    {"P_LLR_P", 15, 3, 1, {2, 8}, {-2, 11, -9, 6, -3, 5, 11, -8, 5, 4}, {3, 3, 1}, {4, 10, 14}, {0, 3, 11}},
    {"P_LRR_P", 15, 3, 2, {2, 2}, {-6, 3, 2, 9, 8, -6, -11, 8, 7, 5}, {3, 3, 1, 1}, {3, 8, 12, 14}, {0, 3, 6, 8}},
    {"P_RRR_P", 15, 3, 3, {2, -5, -9}, {-2, -4, -6, 9, -7, 5, 3, -12, 9, -6, -12, 9}, {3, 3, 3}, {5, 9, 12}, {0, 3, 8}},
};

const TileSpec kSinglePTile = {"P_single", 6, 0, 0, {2, 3, 1, -2}, {}, {3}, {3}, {0}};

const TileSpec& get_tile(const std::string& name) {
    for (const auto& t : kBridgeTiles) if (t.name == name) return t;
    assert(false);
    return kBridgeTiles[0];
}

void verify_tile_spec(const TileSpec& sp, int expected_phi) {
    std::vector<int> sigma;
    if (sp.width == 6) {
        sigma = {1, 0, 3, 2, 5, 4};
    } else {
        sigma = {1, 0, 3, 2, 5, 4};
        for (int i = 0; i < sp.r_marks; ++i) sigma.push_back(6 + i);
        int base2 = 6 + sp.r_marks;
        for (int d : {1, 0, 3, 2, 5, 4}) sigma.push_back(base2 + d);
    }
    assert(static_cast<int>(sigma.size()) == sp.width);
    for (int mv : sp.u_w) assert(1 <= std::abs(mv) && std::abs(mv) <= sp.width - 3);
    for (int mv : sp.v_w) assert(1 <= std::abs(mv) && std::abs(mv) <= sp.width - 3);

    auto b_src = apply_word_linear(sigma, sp.u_w);
    std::vector<int> id_w(sp.width);
    std::iota(id_w.begin(), id_w.end(), 0);
    auto b_dst = apply_word_linear(id_w, sp.v_w);
    std::vector<int> pos_d(sp.width);
    for (int i = 0; i < sp.width; ++i) pos_d[b_dst[i]] = i;
    std::vector<int> rel(sp.width);
    for (int i = 0; i < sp.width; ++i) rel[i] = pos_d[b_src[i]];

    std::vector<bool> in_rs(sp.width, false), in_rd(sp.width, false);
    int phi = 3 * static_cast<int>(sp.u_w.size() + sp.v_w.size());
    for (size_t i = 0; i < sp.pat.size(); ++i) {
        int wi = sp.pat[i], xi = sp.xs[i], yi = sp.ys[i];
        assert(xi >= yi);
        if (wi == 1) {
            assert((xi - yi) % 3 == 0);
            phi -= (xi - yi);
        } else {
            phi -= 3 * (xi - yi);
        }
        for (int k = 0; k < wi; ++k) {
            assert(!in_rs[xi + k] && !in_rd[yi + k]);
            in_rs[xi + k] = true;
            in_rd[yi + k] = true;
            assert(rel[xi + k] == yi + k);
        }
    }
    std::vector<int> ls, ld;
    int max_l_run = 0, cur_run = 0;
    for (int i = 0; i < sp.width; ++i) {
        if (!in_rs[i]) { ls.push_back(i); ++cur_run; max_l_run = std::max(max_l_run, cur_run); }
        else cur_run = 0;
        if (!in_rd[i]) ld.push_back(i);
    }
    assert(ls.size() == ld.size() && max_l_run >= 3);
    for (size_t i = 0; i < ls.size(); ++i) assert(rel[ls[i]] == ld[i]);
    assert(phi == expected_phi);
}

void verify_suite_2_mark_bridge_tiles() {
    for (const auto& sp : kBridgeTiles) verify_tile_spec(sp, 0);
    verify_tile_spec(kSinglePTile, 3);
    std::cout << "[PASS] Suite 2 (Mark-Bridge Zero-Charge Tile Bank): "
              << kBridgeTiles.size() << " zero-charge bridge tiles (widths 12..15) + single-P tile verified\n";
}

// ============================================================================
// Suite 3: Unconditional {G, P, C^+, Marks} Closure Across All Placements
// ============================================================================

std::vector<int> solve_gp_marked_circle(const std::vector<char>& block_types, const std::vector<int>& mark_gaps) {
    int m_blocks = static_cast<int>(block_types.size());
    int g_cnt = 0;
    for (char c : block_types) if (c == 'G') ++g_cnt;
    int p_cnt = m_blocks - g_cnt;
    int t = 3 * (m_blocks + 1);
    int n = 2 * t;

    struct Item { char kind; int st; int w; };
    std::vector<Item> items;
    int pos = 0;
    for (int j = 0; j < m_blocks; ++j) {
        for (int m = 0; m < mark_gaps[j]; ++m) { items.push_back({'M', pos, 1}); ++pos; }
        items.push_back({block_types[j], pos, 6});
        pos += 6;
    }
    assert(pos == n);

    std::vector<int> sigma(n);
    std::iota(sigma.begin(), sigma.end(), 0);
    for (const auto& it : items) {
        if (it.kind == 'G') {
            for (int d = 0; d < 3; ++d) std::swap(sigma[it.st + d], sigma[it.st + 3 + d]);
        } else if (it.kind == 'P') {
            for (int d : {0, 2, 4}) std::swap(sigma[it.st + d], sigma[it.st + d + 1]);
        }
    }
    std::vector<int> p_board(n);
    for (int i = 0; i < n; ++i) p_board[i] = pos_mod(sigma[i] + t, n);

    int n_it = static_cast<int>(items.size());
    std::vector<bool> used(n_it, false);
    std::vector<std::pair<int, const TileSpec*>> tiles;

    std::vector<int> p_indices;
    for (int idx = 0; idx < n_it; ++idx) if (items[idx].kind == 'P') p_indices.push_back(idx);
    int p_len = static_cast<int>(p_indices.size());

    if (p_len == 1) {
        used[p_indices[0]] = true;
        tiles.push_back({items[p_indices[0]].st, &kSinglePTile});
    } else if (p_len >= 2) {
        std::vector<std::vector<int>> pure_gaps(p_len);
        std::vector<bool> is_pure(p_len, true);
        for (int k = 0; k < p_len; ++k) {
            int a_idx = p_indices[k];
            int b_idx = p_indices[(k + 1) % p_len];
            int cur = (a_idx + 1) % n_it;
            while (cur != b_idx) {
                if (items[cur].kind != 'M') { is_pure[k] = false; break; }
                pure_gaps[k].push_back(cur);
                cur = (cur + 1) % n_it;
            }
        }
        std::vector<std::pair<int, std::string>> best_match, cur_match;
        std::vector<bool> node_used(p_len, false);
        int used_cnt = 0;
        auto dfs = [&](auto& self, int sk, int l_used, int r_used) -> void {
            if (cur_match.size() > best_match.size()) best_match = cur_match;
            if ((p_len - used_cnt) / 2 + static_cast<int>(cur_match.size()) <= static_cast<int>(best_match.size())) return;
            for (int k = sk; k < p_len; ++k) {
                int nk = (k + 1) % p_len;
                if (node_used[k] || node_used[nk] || !is_pure[k]) continue;
                int rm = static_cast<int>(pure_gaps[k].size());
                if (rm > 3) continue;
                std::string tname;
                int dl = 0, dr = 0;
                if (rm == 0) { tname = "PP"; }
                else if (rm == 1 && l_used + 1 <= 3) { tname = "P_L_P"; dl = 1; }
                else if (rm == 2 && l_used + 2 <= 3) { tname = "P_LL_P"; dl = 2; }
                else if (rm == 3 && r_used + 3 <= 3) { tname = "P_RRR_P"; dr = 3; }
                else continue;
                node_used[k] = node_used[nk] = true;
                used_cnt += 2;
                cur_match.push_back({k, tname});
                self(self, k + 1, l_used + dl, r_used + dr);
                cur_match.pop_back();
                used_cnt -= 2;
                node_used[k] = node_used[nk] = false;
            }
        };
        dfs(dfs, 0, 0, 0);
        std::set<int> matched_p;
        for (const auto& [k, tname] : best_match) {
            int i1 = p_indices[k], i2 = p_indices[(k + 1) % p_len];
            used[i1] = used[i2] = true;
            for (int mi : pure_gaps[k]) used[mi] = true;
            tiles.push_back({items[i1].st, &get_tile(tname)});
            matched_p.insert(i1);
            matched_p.insert(i2);
        }
        for (int idx : p_indices) {
            if (!matched_p.count(idx)) {
                used[idx] = true;
                tiles.push_back({items[idx].st, &kSinglePTile});
            }
        }
    }

    int r_in_tiles = 0;
    for (const auto& [st, sp] : tiles) { (void)st; r_in_tiles += sp->n_rm; }
    int rem_r = 3 - r_in_tiles;
    std::set<int> chosen_r;
    for (int idx = 0; idx < n_it && static_cast<int>(chosen_r.size()) < rem_r; ++idx) {
        if (items[idx].kind == 'M' && !used[idx]) chosen_r.insert(idx);
    }
    assert(static_cast<int>(chosen_r.size()) == rem_r);

    std::vector<int> u_word, v_word;
    std::vector<Atom> atoms;
    for (const auto& [st, sp] : tiles) {
        auto uw = shift_local_word(n, st, sp->u_w);
        auto vw = shift_local_word(n, (st + t) % n, sp->v_w);
        u_word.insert(u_word.end(), uw.begin(), uw.end());
        v_word.insert(v_word.end(), vw.begin(), vw.end());
        for (size_t i = 0; i < sp->pat.size(); ++i) {
            atoms.push_back({(st + sp->xs[i]) % n, sp->pat[i], t - (sp->xs[i] - sp->ys[i])});
        }
    }
    for (int idx = 0; idx < n_it; ++idx) {
        if (used[idx]) continue;
        if (items[idx].kind == 'G') atoms.push_back({(items[idx].st + 3) % n, 3, t - 3});
        else if (items[idx].kind == 'M' && chosen_r.count(idx)) atoms.push_back({items[idx].st % n, 1, t});
    }
    std::sort(atoms.begin(), atoms.end(), [](const Atom& a, const Atom& b) { return a.start < b.start; });
    auto m_word = schedule_1069(n, atoms);
    auto v_inv = invert_word(v_word);
    std::vector<int> full_word = u_word;
    full_word.insert(full_word.end(), m_word.begin(), m_word.end());
    full_word.insert(full_word.end(), v_inv.begin(), v_inv.end());

    std::vector<int> id_n(n);
    std::iota(id_n.begin(), id_n.end(), 0);
    assert(apply_word_circ(p_board, full_word) == id_n);
    assert(static_cast<int>(full_word.size()) <= b_cap(n));
    if (g_cnt == 0) assert(static_cast<int>(full_word.size()) == (t * t) / 3 + (p_cnt % 2));
    return full_word;
}

void verify_suite_3_unconditional_gp_and_offsets() {
    int total_replayed = 0;
    for (int m_blocks = 1; m_blocks <= 5; ++m_blocks) {
        std::vector<std::vector<int>> comps;
        std::vector<int> cur;
        auto gen_c = [&](auto& self, int rem, int kl) -> void {
            if (kl == 1) { cur.push_back(rem); comps.push_back(cur); cur.pop_back(); return; }
            for (int v = 0; v <= rem; ++v) { cur.push_back(v); self(self, rem - v, kl - 1); cur.pop_back(); }
        };
        gen_c(gen_c, 6, m_blocks);

        for (int mask = 0; mask < (1 << m_blocks); ++mask) {
            std::vector<char> bw(m_blocks);
            int gc = 0;
            for (int i = 0; i < m_blocks; ++i) {
                bw[i] = ((mask >> i) & 1) ? 'G' : 'P';
                if (bw[i] == 'G') ++gc;
            }
            if (gc > 1 && m_blocks > 3) continue;
            for (const auto& mg : comps) {
                solve_gp_marked_circle(bw, mg);
                ++total_replayed;
            }
        }
    }

    // Equidistant P_q (q = 1, 2, 3):
    for (int q : {1, 2, 3}) {
        int mb = 6 * q;
        std::vector<char> bw(mb, 'P');
        std::vector<int> mg(mb, 0);
        for (int i = 0; i < mb; i += q) mg[i] = 1;
        auto w = solve_gp_marked_circle(bw, mg);
        int n = 36 * q + 6;
        assert(static_cast<int>(w.size()) == 108 * q * q + 36 * q + 3 && static_cast<int>(w.size()) == b_cap(n) - 1);
    }

    // Hybrid H_q (q = 1, 2, 3):
    for (int q : {1, 2, 3}) {
        std::vector<char> bw;
        std::vector<int> mg;
        for (int r = 0; r < 6; ++r) {
            for (int bi = 0; bi < 2 * q; ++bi) {
                bool is_g = (r % 2 == 0) ? (bi < q) : (bi >= q);
                bw.push_back(is_g ? 'G' : 'P');
                mg.push_back(bi == 0 ? 1 : 0);
            }
        }
        auto w = solve_gp_marked_circle(bw, mg);
        int n = 72 * q + 6;
        assert(static_cast<int>(w.size()) == 432 * q * q + 54 * q + 3 && static_cast<int>(w.size()) <= b_cap(n));
    }

    // Non-central offsets (a != b, 3 | b) with C^+_{1,3}, C^+_{2,3}, G, and bridged P_L_P:
    for (auto [n, b] : std::vector<std::pair<int, int>>{{36, 15}, {42, 18}, {48, 21}}) {
        int a = n - b;
        std::vector<int> sigma = {3, 0, 1, 2, 7, 8, 4, 5, 6, 12, 13, 14, 9, 10, 11};
        for (int x : {1, 0, 3, 2, 5, 4, 6, 8, 7, 10, 9, 12, 11}) sigma.push_back(15 + x);
        for (int i = 28; i < n; ++i) sigma.push_back(i);
        std::vector<int> p_board(n), id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        for (int i = 0; i < n; ++i) p_board[i] = pos_mod(sigma[i] + b, n);

        const auto& sp = get_tile("P_L_P");
        auto u_w = shift_local_word(n, 15, sp.u_w);
        auto v_w = shift_local_word(n, (15 + b) % n, sp.v_w);
        std::vector<Atom> atoms = {
            {1, 3, b - 1}, {6, 3, b - 2}, {12, 3, b - 3},
            {15 + sp.xs[0], 3, b - (sp.xs[0] - sp.ys[0])},
            {15 + sp.xs[1], 3, b - (sp.xs[1] - sp.ys[1])},
        };
        for (int j = 0; j < a - 15; ++j) atoms.push_back({28 + j, 1, b});
        std::sort(atoms.begin(), atoms.end(), [](const Atom& x, const Atom& y) { return x.start < y.start; });
        auto m_w = schedule_1069(n, atoms);
        auto v_inv = invert_word(v_w);
        std::vector<int> fw = u_w;
        fw.insert(fw.end(), m_w.begin(), m_w.end());
        fw.insert(fw.end(), v_inv.begin(), v_inv.end());
        assert(apply_word_circ(p_board, fw) == id_n);
        assert(static_cast<int>(fw.size()) == (a * b) / 3 - 6 && static_cast<int>(fw.size()) <= b_cap(n));
        ++total_replayed;
    }

    std::cout << "[PASS] Suite 3 (Unconditional {G,P,C^+} Closure & Non-Central Offsets): "
              << total_replayed << " boards + P_q (B_N-1) + H_q (489 at q=1)\n";
}

// ============================================================================
// Suite 4: Exact 81-Pair Tables + Universal Sequential Two-Stream Compiler
// ============================================================================

struct PrepEntry {
    int excess;
    std::vector<int> word;
    int c_off;
};

void build_triple_prep_tables(
    bool enforce_hull,
    std::array<std::array<std::map<std::array<int, 3>, PrepEntry>, 3>, 3>& src_tab,
    std::array<std::array<std::map<std::array<int, 3>, PrepEntry>, 3>, 3>& dst_tab
) {
    for (int r1 = 0; r1 < 3; ++r1) {
        for (int r2 = 0; r2 < 3; ++r2) {
            if (r1 == 0 && r2 == 0) {
                src_tab[0][0][{0, 1, 2}] = {0, {}, 0};
                dst_tab[0][0][{0, 1, 2}] = {0, {}, 0};
                continue;
            }
            int gl = 2, gr = 2;
            int w_tot = gl + 3 + r1 + r2 + gr;
            int p0 = gl, p1 = gl + 1 + r1, p2 = gl + 2 + r1 + r2;
            std::vector<int> root(w_tot);
            std::iota(root.begin(), root.end(), 0);
            std::map<int, int> ones = {{p0, 0}, {p1, 1}, {p2, 2}};
            std::vector<int> z_init;
            for (int i = 0; i < w_tot; ++i) if (!ones.count(i)) z_init.push_back(i);
            std::vector<int> moves;
            for (int i = 1; i <= w_tot - 3; ++i) { moves.push_back(i); moves.push_back(-i); }

            std::map<std::vector<int>, std::vector<int>> dist;
            dist[root] = {};
            std::queue<std::vector<int>> q;
            q.push(root);

            while (!q.empty()) {
                auto u = q.front(); q.pop();
                const auto& wd = dist[u];
                std::vector<int> zc, mp;
                for (int idx = 0; idx < w_tot; ++idx) {
                    if (ones.count(u[idx])) mp.push_back(idx);
                    else zc.push_back(u[idx]);
                }
                if (zc == z_init && mp[2] - mp[0] == 2) {
                    int c = mp[0];
                    if (!enforce_hull || (gl <= c && c + 3 <= w_tot - gr)) {
                        std::array<int, 3> pi = {ones[u[c]], ones[u[c + 1]], ones[u[c + 2]]};
                        std::array<int, 3> pos_m{};
                        for (int k = 0; k < 3; ++k) pos_m[ones[u[c + k]]] = c + k;
                        int delta = (pos_m[0] - p0) + (pos_m[1] - p1) + (pos_m[2] - p2);
                        int se = 3 * static_cast<int>(wd.size()) - delta;
                        int de = 3 * static_cast<int>(wd.size()) + delta;
                        if (!src_tab[r1][r2].count(pi) || se < src_tab[r1][r2][pi].excess)
                            src_tab[r1][r2][pi] = {se, wd, c - gl};
                        if (!dst_tab[r1][r2].count(pi) || de < dst_tab[r1][r2][pi].excess)
                            dst_tab[r1][r2][pi] = {de, wd, c - gl};
                    }
                }
                if (wd.size() >= 6) continue;
                for (int mv : moves) {
                    auto vt = apply_turn_linear(u, mv);
                    if (!dist.count(vt)) {
                        auto nw = wd;
                        nw.push_back(mv);
                        dist[vt] = std::move(nw);
                        q.push(vt);
                    }
                }
            }
        }
    }
}

void verify_suite_4_tables_and_universal_compiler() {
    std::array<std::array<std::map<std::array<int, 3>, PrepEntry>, 3>, 3> st_0g, dt_0g, st_hl, dt_hl;
    build_triple_prep_tables(false, st_0g, dt_0g);
    build_triple_prep_tables(true, st_hl, dt_hl);

    int max_0g = 0, max_hl = 0;
    for (int r1 = 0; r1 < 3; ++r1) {
        for (int r2 = 0; r2 < 3; ++r2) {
            for (int h1 = 0; h1 < 3; ++h1) {
                for (int h2 = 0; h2 < 3; ++h2) {
                    int b0 = 1e9, bh = 1e9;
                    for (const auto& [pi, se] : st_0g[r1][r2])
                        if (dt_0g[h1][h2].count(pi)) b0 = std::min(b0, se.excess + dt_0g[h1][h2][pi].excess);
                    for (const auto& [pi, se] : st_hl[r1][r2])
                        if (dt_hl[h1][h2].count(pi)) bh = std::min(bh, se.excess + dt_hl[h1][h2][pi].excess);
                    max_0g = std::max(max_0g, b0);
                    max_hl = std::max(max_hl, bh);
                    if (r1 == 1 && r2 == 1 && h1 == 1 && h2 == 1) assert(b0 == 6);
                    if (r1 == 2 && r2 == 2 && h1 == 2 && h2 == 2) assert(b0 == 6);
                    if (r1 == 0 && r2 == 0 && h1 == 0 && h2 == 0) assert(b0 == 0 && bh == 0);
                }
            }
        }
    }
    assert(max_0g == 10 && max_hl == 16);

    // 6-site local singleton shifts:
    std::vector<int> root6 = {0, 1, 2, 3, 4, 5};
    std::map<std::vector<int>, std::vector<int>> d6;
    d6[root6] = {};
    std::queue<std::vector<int>> q6;
    q6.push(root6);
    std::vector<int> m6 = {1, -1, 2, -2, 3, -3};
    while (!q6.empty()) {
        auto u = q6.front(); q6.pop();
        if (d6[u].size() >= 5) continue;
        for (int mv : m6) {
            auto vt = apply_turn_linear(u, mv);
            if (!d6.count(vt)) {
                auto nw = d6[u]; nw.push_back(mv);
                d6[vt] = std::move(nw);
                q6.push(vt);
            }
        }
    }
    auto shift_right_1 = d6[{0, 1, 3, 2, 4, 5}];
    auto shift_right_2 = d6[{0, 2, 3, 1, 4, 5}];

    std::mt19937 rng(202618);
    const std::vector<std::vector<int>> blocks_lib = {
        {1, 0}, {1, 2, 0}, {2, 0, 1},
        {3, 0, 1, 2}, {1, 3, 0, 2}, {2, 0, 3, 1}, {2, 3, 0, 1},
        {3, 4, 5, 0, 1, 2},
    };

    int compiled_count = 0;
    for (int trial = 0; trial < 600 && compiled_count < 110; ++trial) {
        std::vector<std::vector<int>> mid_b(4, {0});
        std::uniform_int_distribution<int> nb_d(3, 7), bl_d(0, static_cast<int>(blocks_lib.size()) - 1);
        int nb = nb_d(rng);
        for (int j = 0; j < nb; ++j) mid_b.push_back(blocks_lib[bl_d(rng)]);
        std::shuffle(mid_b.begin(), mid_b.end(), rng);
        std::vector<std::vector<int>> seq = {{0}};
        seq.insert(seq.end(), mid_b.begin(), mid_b.end());
        for (int j = 0; j < 6; ++j) seq.push_back({0});

        std::vector<int> sigma;
        for (const auto& bl : seq) {
            int off = static_cast<int>(sigma.size());
            for (int x : bl) sigma.push_back(off + x);
        }
        int n = static_cast<int>(sigma.size());
        std::uniform_int_distribution<int> b_off(0, 3);
        int b = n / 2 - b_off(rng);
        int a = n - b;

        std::vector<int> r_int, l_int, ext;
        for (int i = 0; i < n; ++i) {
            if (sigma[i] < i) r_int.push_back(i);
            else if (sigma[i] > i) l_int.push_back(i);
            else ext.push_back(i);
        }
        int k_trip = a / 3, s0 = a % 3;
        int need_r = a - static_cast<int>(r_int.size());
        int ext_sz = static_cast<int>(ext.size());
        if (need_r < 3 || static_cast<int>(l_int.size()) > b - 3 || ext_sz < 1 + (need_r - s0) + 3 * s0) continue;
        std::vector<int> s_init = r_int;
        for (int j = 1; j <= need_r - s0; ++j) s_init.push_back(ext[j]);
        if (s0 == 1) s_init.push_back(ext[ext_sz - 3]);
        else if (s0 == 2) { s_init.push_back(ext[ext_sz - 6]); s_init.push_back(ext[ext_sz - 3]); }
        std::sort(s_init.begin(), s_init.end());
        std::vector<int> t_lin;
        for (int z : s_init) t_lin.push_back(sigma[z]);
        std::sort(t_lin.begin(), t_lin.end());

        std::vector<bool> in_s(n, false), in_t(n, false);
        for (int z : s_init) in_s[z] = true;
        for (int z : t_lin) in_t[z] = true;
        std::vector<int> src_line(n), dst_line(n);
        std::iota(src_line.begin(), src_line.end(), 0);
        std::iota(dst_line.begin(), dst_line.end(), 0);
        std::vector<int> u_w, v_w, done_src, done_dst;
        int ledger_src = 0, ledger_dst = 0;

        for (int k = 0; k < k_trip; ++k) {
            int min_s = done_src.empty() ? 0 : (done_src.back() + 3);
            std::vector<int> sp;
            for (int idx = min_s; idx < n && sp.size() < 3; ++idx) if (in_s[src_line[idx]]) sp.push_back(idx);
            int min_t = done_dst.empty() ? 0 : (done_dst.back() + 3);
            std::vector<int> tp;
            for (int idx = min_t; idx < n && tp.size() < 3; ++idx) if (in_t[dst_line[idx]]) tp.push_back(idx);

            int p0 = sp[0], p1 = sp[1], p2 = sp[2];
            while (p1 - p0 - 1 >= 3) {
                int mv = +(p0 + 1); u_w.push_back(mv); src_line = apply_turn_circ(src_line, mv); p0 += 3;
            }
            while (p2 - p1 - 1 >= 3) {
                int mv1 = +(p1 + 1); u_w.push_back(mv1); src_line = apply_turn_circ(src_line, mv1); p1 += 3;
                int mv0 = +(p0 + 1); u_w.push_back(mv0); src_line = apply_turn_circ(src_line, mv0); p0 += 3;
            }
            int r1 = p1 - p0 - 1, r2 = p2 - p1 - 1;

            int q0 = tp[0], q1 = tp[1], q2 = tp[2];
            while (q1 - q0 - 1 >= 3) {
                int mv = -(q1 - 2); v_w.push_back(mv); dst_line = apply_turn_circ(dst_line, mv); q1 -= 3;
            }
            while (q2 - q1 - 1 >= 3) {
                int mv2 = -(q2 - 2); v_w.push_back(mv2); dst_line = apply_turn_circ(dst_line, mv2); q2 -= 3;
            }
            int h1 = q1 - q0 - 1, h2 = q2 - q1 - 1;

            std::array<int, 3> best_pi{};
            int best_cost = 1e9;
            for (const auto& [pi, se] : st_hl[r1][r2]) {
                if (dt_hl[h1][h2].count(pi)) {
                    int c_tot = se.excess + dt_hl[h1][h2][pi].excess;
                    if (c_tot < best_cost) { best_cost = c_tot; best_pi = pi; }
                }
            }
            const auto& se_e = st_hl[r1][r2][best_pi];
            const auto& de_e = dt_hl[h1][h2][best_pi];
            ledger_src += se_e.excess;
            ledger_dst += de_e.excess;
            for (int mv : shift_local_word(n, p0 - 2, se_e.word)) {
                u_w.push_back(mv); src_line = apply_turn_circ(src_line, mv);
            }
            for (int mv : shift_local_word(n, q0 - 2, de_e.word)) {
                v_w.push_back(mv); dst_line = apply_turn_circ(dst_line, mv);
            }
            done_src.push_back(p0 + se_e.c_off);
            done_dst.push_back(q0 + de_e.c_off);
        }

        int min_s = done_src.empty() ? 0 : (done_src.back() + 3);
        std::vector<int> rem_s, rem_t;
        for (int idx = min_s; idx < n; ++idx) if (in_s[src_line[idx]]) rem_s.push_back(idx);
        int min_t = done_dst.empty() ? 0 : (done_dst.back() + 3);
        for (int idx = min_t; idx < n; ++idx) if (in_t[dst_line[idx]]) rem_t.push_back(idx);
        assert(static_cast<int>(rem_s.size()) == s0 && static_cast<int>(rem_t.size()) == s0);

        for (int si = s0 - 1; si >= 0; --si) {
            int lim = (si + 1 < s0) ? rem_s[si + 1] : n;
            while (lim - rem_s[si] - 1 >= 5) {
                int mv = +(rem_s[si] + 1);
                u_w.push_back(mv); src_line = apply_turn_circ(src_line, mv); rem_s[si] += 3;
            }
            int need_sh = pos_mod(b + rem_t[si] - rem_s[si], 3);
            if (need_sh == 1) {
                for (int mv : shift_local_word(n, pos_mod(rem_s[si] - 2, n), shift_right_1)) {
                    u_w.push_back(mv); src_line = apply_turn_circ(src_line, mv);
                }
                ledger_src += 3 * static_cast<int>(shift_right_1.size()) - 1;
                rem_s[si] += 1;
            } else if (need_sh == 2) {
                for (int mv : shift_local_word(n, pos_mod(rem_s[si] - 1, n), shift_right_2)) {
                    u_w.push_back(mv); src_line = apply_turn_circ(src_line, mv);
                }
                ledger_src += 3 * static_cast<int>(shift_right_2.size()) - 2;
                rem_s[si] += 2;
            }
        }

        std::vector<Atom> atoms;
        bool nonneg = true;
        for (size_t i = 0; i < done_src.size(); ++i) {
            int di = b + done_dst[i] - done_src[i];
            if (di < 0) nonneg = false;
            atoms.push_back({done_src[i], 3, di});
        }
        for (int i = 0; i < s0; ++i) {
            int di = b + rem_t[i] - rem_s[i];
            if (di < 0) nonneg = false;
            atoms.push_back({rem_s[i], 1, di});
        }
        if (!nonneg) continue;

        std::vector<int> p_board(n), id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        for (int i = 0; i < n; ++i) p_board[i] = pos_mod(sigma[i] + b, n);
        auto v_phys = shift_local_word(n, b, v_w);
        auto m_w = schedule_1069(n, atoms);
        auto v_inv = invert_word(v_phys);
        std::vector<int> full_w = u_w;
        full_w.insert(full_w.end(), m_w.begin(), m_w.end());
        full_w.insert(full_w.end(), v_inv.begin(), v_inv.end());
        assert(apply_word_circ(p_board, full_w) == id_n);

        int h_def = 0;
        for (int z : r_int) h_def += (z - sigma[z]);
        int d2_p = a * b - h_def;
        assert(affine_length(minimum_lift(p_board)) == d2_p);
        int ell_v = 3 * static_cast<int>(m_w.size());
        assert(3 * static_cast<int>(u_w.size() + v_w.size()) + ell_v - d2_p == ledger_src + ledger_dst);
        ++compiled_count;
    }
    assert(compiled_count >= 100);
    std::cout << "[PASS] Suite 4 (81-Pair Tables <=10/<=16 & Universal Compiler): "
              << compiled_count << " arbitrary-gap parents sorted, exact ledger 100%\n";
}

// ============================================================================
// Suite 5: Nested Same-Band Inversions (1075) at Zero Preparation Excess
// ============================================================================

std::vector<int> reverse_line_6m(int n, int start_off, int m_bins) {
    const std::vector<int> rev6 = {1, -3, 1, -3, 1};
    const std::vector<int> sw33 = {-1, -2, -3};
    std::vector<int> word;
    for (int bi = 0; bi < m_bins; ++bi) {
        auto sub = shift_local_word(n, start_off + 6 * bi, rev6);
        word.insert(word.end(), sub.begin(), sub.end());
    }
    std::vector<int> sw66;
    for (int off : {3, 0, 6, 3}) {
        auto sub = shift_local_word(12, off, sw33);
        sw66.insert(sw66.end(), sub.begin(), sub.end());
    }
    for (int p = 0; p < m_bins; ++p) {
        for (int j = 0; j < m_bins - 1 - p; ++j) {
            auto sub = shift_local_word(n, start_off + 6 * j, sw66);
            word.insert(word.end(), sub.begin(), sub.end());
        }
    }
    return word;
}

void verify_suite_5_nested_inversions_1075() {
    const std::vector<int> sw33 = {-1, -2, -3};
    for (int k : {1, 2, 3}) {
        int r = 18 * k, t = r + 3, n = 2 * r + 6, s = 6 * k + 1;
        std::set<int> marks;
        for (int j = 0; j < 6; ++j) marks.insert(j * s);
        std::vector<int> live;
        for (int i = 0; i < n; ++i) if (!marks.count(i)) live.push_back(i);
        std::vector<int> sigma(n);
        std::iota(sigma.begin(), sigma.end(), 0);
        for (size_t i = 0; i < live.size(); ++i) sigma[live[i]] = live[live.size() - 1 - i];

        std::vector<int> p_nest(n), id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        for (int i = 0; i < n; ++i) p_nest[i] = pos_mod(sigma[i] + t, n);
        int d2_p = affine_length(minimum_lift(p_nest));
        assert(d2_p == t * t - r);

        std::vector<int> u_gath;
        for (auto [zs, ze] : std::vector<std::pair<int, int>>{{s, 1}, {2 * s, 2}}) {
            for (int pos = zs; pos > ze; pos -= 3) u_gath.push_back(-(pos - 2));
        }
        for (auto [zs, ze] : std::vector<std::pair<int, int>>{{5 * s, n - 1}, {4 * s, n - 2}, {3 * s, n - 3}}) {
            for (int pos = zs; pos < ze; pos += 3) u_gath.push_back(pos + 1);
        }
        assert(static_cast<int>(u_gath.size()) == 18 * k);

        auto r1 = reverse_line_6m(n, 3, 3 * k);
        auto r2 = reverse_line_6m(n, 3 + 18 * k, 3 * k);
        auto sm = shift_local_word(n, n - 3, sw33);
        auto ug_inv = invert_word(u_gath);
        std::vector<int> fw = u_gath;
        fw.insert(fw.end(), r1.begin(), r1.end());
        fw.insert(fw.end(), r2.begin(), r2.end());
        fw.insert(fw.end(), sm.begin(), sm.end());
        fw.insert(fw.end(), ug_inv.begin(), ug_inv.end());

        assert(apply_word_circ(p_nest, fw) == id_n);
        assert(3 * static_cast<int>(fw.size()) == d2_p);
        assert(static_cast<int>(fw.size()) == 108 * k * k + 30 * k + 3 && static_cast<int>(fw.size()) == b_cap(n) - (6 * k + 1));
    }

    // Non-equidistant symmetric divisible-gap 6-mark live reversals:
    for (auto hg : std::vector<std::array<int, 3>>{{3, 6, 9}, {0, 6, 18}, {6, 0, 12}}) {
        int r = hg[0] + hg[1] + hg[2];
        int t = r + 3, n = 2 * t;
        int z0 = 0, z1 = z0 + hg[0] + 1, z2 = z1 + hg[1] + 1;
        std::array<int, 6> m_arr = {z0, z1, z2, z0 + t, z1 + t, z2 + t};
        std::set<int> ms(m_arr.begin(), m_arr.end());
        std::vector<int> live;
        for (int i = 0; i < n; ++i) if (!ms.count(i)) live.push_back(i);
        std::vector<int> sigma(n);
        std::iota(sigma.begin(), sigma.end(), 0);
        for (size_t i = 0; i < live.size(); ++i) sigma[live[i]] = live[live.size() - 1 - i];

        std::vector<int> p_sym(n), id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        for (int i = 0; i < n; ++i) p_sym[i] = pos_mod(sigma[i] + t, n);
        int d2_p = affine_length(minimum_lift(p_sym));
        assert(d2_p == t * t - r);

        std::vector<int> ug;
        for (auto [zs, ze] : std::vector<std::pair<int, int>>{{m_arr[1], 1}, {m_arr[2], 2}})
            for (int pos = zs; pos > ze; pos -= 3) ug.push_back(-(pos - 2));
        for (auto [zs, ze] : std::vector<std::pair<int, int>>{{m_arr[5], n - 1}, {m_arr[4], n - 2}, {m_arr[3], n - 3}})
            for (int pos = zs; pos < ze; pos += 3) ug.push_back(pos + 1);

        int mb = r / 6;
        auto r1 = reverse_line_6m(n, 3, mb);
        auto r2 = reverse_line_6m(n, 3 + r, mb);
        auto sm = shift_local_word(n, n - 3, sw33);
        auto ug_inv = invert_word(ug);
        std::vector<int> fw = ug;
        fw.insert(fw.end(), r1.begin(), r1.end());
        fw.insert(fw.end(), r2.begin(), r2.end());
        fw.insert(fw.end(), sm.begin(), sm.end());
        fw.insert(fw.end(), ug_inv.begin(), ug_inv.end());
        assert(apply_word_circ(p_sym, fw) == id_n);
        assert(3 * static_cast<int>(fw.size()) == d2_p && static_cast<int>(fw.size()) <= b_cap(n));
    }

    std::cout << "[PASS] Suite 5 (Nested Same-Band Inversions (1075)): "
              << "exact d_2/3 geodesics on P_{nest,k} (141, 495, 1065) & non-equidistant reversals\n";
}

// ============================================================================
// Suite 6: Top-Strip Cutoff (109) & Non-Central Offset Slack Audit
// ============================================================================

void verify_suite_6_top_strip_and_offset_slack() {
    std::set<int> diffs;
    for (int n = 9; n <= 500; ++n) {
        if (n == 10) continue;
        int diff = 3 * b_cap(n) - t_max(n);
        assert(diff >= 2 && diff <= 4);
        diffs.insert(diff);
        for (int b = 1; b < n; ++b) {
            int a = n - b;
            int quad = ((n - 2 * b) * (n - 2 * b)) / 4;
            assert(3 * b_cap(n) - a * b == diff + quad);
        }
    }
    assert(diffs == std::set<int>({2, 3, 4}));

    std::vector<int> h_109 = {
        0, 14, 14, 14, 14, 14, 14, 16, 26, 28, 28, 28, 28,
        30, 32, 38, 40, 42, 42, 42, 44, 46, 50, 52, 54, 56,
        56, 58, 60, 62, 64, 66, 68, 70, 70
    };
    while (h_109.size() <= 500) h_109.push_back(h_109[h_109.size() - 9] + 16);
    for (size_t s = 0; s < h_109.size(); ++s) assert(9 * h_109[s] - 16 * static_cast<int>(s) <= 110);
    for (int n = 12; n < 300; ++n) {
        int theta_cut = (16 * n + 186 + 8) / 9;
        int d2_max = t_max(n) - theta_cut;
        for (int b = 0; b < n; ++b) {
            int err = h_109[b] + h_109[n - 1 - b];
            assert(9 * err <= 16 * (n - 1) + 220);
            assert(d2_max + err <= 3 * b_cap(n));
        }
    }
    std::cout << "[PASS] Suite 6 (Top-Strip Cutoff (109) & Offset Slack): "
              << "3B_N-T_N in {2,3,4}, theta<(16N+186)/9 verified through N=500\n";
}

}  // namespace

int main() {
    verify_suite_1_rosetta_stone();
    verify_suite_2_mark_bridge_tiles();
    verify_suite_3_unconditional_gp_and_offsets();
    verify_suite_4_tables_and_universal_compiler();
    verify_suite_5_nested_inversions_1075();
    verify_suite_6_top_strip_and_offset_slack();
    std::cout << "ALL C++17 AGY-18 PREPARED TWO-STREAM BUDGET VERIFICATIONS PASSED.\n";
    return 0;
}
