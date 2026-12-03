// Standalone C++17 verifier for the Six-Site Induction Scattered Transport Lemma (AGY-16).
//
// Build & run:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_six_site_scattered_transport.cpp -o /tmp/verify_six_site_scattered_transport
//   /tmp/verify_six_site_scattered_transport

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace {

int floor_div(int a, int b) {
    assert(b > 0);
    int q = a / b;
    int r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) --q;
    return q;
}

int pos_mod(int a, int b) {
    assert(b > 0);
    int r = a % b;
    return r < 0 ? r + b : r;
}

int b_cap(int n) {
    return (n * n + 4 + 11) / 12;
}

std::vector<int> apply_turn(const std::vector<int>& board, int move) {
    int n = static_cast<int>(board.size());
    int s = std::abs(move) - 1;
    std::vector<int> out = board;
    if (move > 0) {
        for (int k = 0; k < 4; ++k) out[(s + k) % n] = board[(s + ((k + 1) & 3)) % n];
    } else {
        for (int k = 0; k < 4; ++k) out[(s + k) % n] = board[(s + ((k + 3) & 3)) % n];
    }
    return out;
}

std::vector<int> apply_word(std::vector<int> cur, const std::vector<int>& word) {
    for (int mv : word) cur = apply_turn(cur, mv);
    return cur;
}

std::vector<int> invert_word(const std::vector<int>& word) {
    std::vector<int> out;
    out.reserve(word.size());
    for (auto it = word.rbegin(); it != word.rend(); ++it) out.push_back(-(*it));
    return out;
}

int f_embed(int m, int c0, int c1, int i) {
    return i + 3 * (1 + floor_div(i - c0, m)) + 3 * (1 + floor_div(i - c1, m));
}

int chi_chamber(int m, int c0, int c1, int tie) {
    int d = c0 - c1;
    if (pos_mod(d, m) != 0) return floor_div(d, m);
    int q = floor_div(d, m);
    return tie == 0 ? q - 1 : q;
}

std::pair<int, int> packet_starts_2(int m, int c0, int c1, int tie) {
    int ch = chi_chamber(m, c0, c1, tie);
    return {c0 + 3 + 3 * ch, c1 - 3 * ch};
}

// Compile either a pure free-cut step (child_move == 0) or a pass-through child move.
std::vector<int> compile_pass_or_free_step(
    int m, int b0, int b1, int b_tie, int a0, int a1, int a_tie, int child_move) {
    int n = m + 6;
    std::vector<int> w(n, -999999);
    std::vector<int> lengths(n, 0);

    auto assign_blk = [&](int src, int dst, int width) {
        lengths[pos_mod(dst, n)] = width;
        for (int j = 0; j < width; ++j) {
            int sj = src + j;
            w[pos_mod(sj, n)] = (dst + j) - floor_div(sj, n) * n;
        }
    };

    int s = std::abs(child_move) - 1;
    for (int i = 0; i < m; ++i) {
        int target = i;
        int k = pos_mod(i - s, m);
        if (child_move != 0 && k < 4) {
            if (child_move > 0) target += (k == 0 ? 3 : -1);
            else target += (k == 3 ? -3 : 1);
        }
        int src_i = f_embed(m, b0, b1, i);
        int dst_i = f_embed(m, a0, a1, pos_mod(target, m)) + floor_div(target, m) * n;
        assign_blk(src_i, dst_i, 1);
    }
    auto [ps0, ps1] = packet_starts_2(m, b0, b1, b_tie);
    auto [pd0, pd1] = packet_starts_2(m, a0, a1, a_tie);
    assign_blk(ps0, pd0, 3);
    assign_blk(ps1, pd1, 3);

    long long sum_w = 0;
    for (int v : w) sum_w += v;
    assert(sum_w == 1LL * n * (n - 1) / 2);

    std::vector<int> res;
    auto rotate_aff = [&](int mv) {
        int idx = std::abs(mv) - 1;
        std::array<int, 4> blk{};
        for (int j = 0; j < 4; ++j) {
            int ij = idx + j;
            blk[j] = w[pos_mod(ij, n)] + floor_div(ij, n) * n;
        }
        std::array<int, 4> out{};
        if (mv > 0) out = {blk[1], blk[2], blk[3], blk[0]};
        else out = {blk[3], blk[0], blk[1], blk[2]};
        for (int j = 0; j < 4; ++j) {
            int ij = idx + j;
            w[pos_mod(ij, n)] = out[j] - floor_div(ij, n) * n;
        }
    };
    auto emit = [&](int at, int sgn) {
        int mv = sgn * (pos_mod(at, n) + 1);
        rotate_aff(mv);
        res.push_back(mv);
    };

    if (child_move != 0) {
        int span = f_embed(m, b0, b1, s + 3) - f_embed(m, b0, b1, s);
        assert(span % 3 == 0);
        for (int off = 0; off < span; off += 3) {
            if (child_move > 0) emit(f_embed(m, b0, b1, s) + off, 1);
            else emit(f_embed(m, b0, b1, s + 3) - 3 - off, -1);
        }
    }

    while (true) {
        bool changed = false;
        for (int i = 0; i < n; ++i) {
            int a = w[i];
            int left = lengths[pos_mod(a, n)];
            if (left == 0) continue;
            int j = i + left;
            int b = w[pos_mod(j, n)] + floor_div(j, n) * n;
            if (a < b) continue;
            int right = lengths[pos_mod(b, n)];
            if (left == 1 && right == 3) {
                emit(i, 1);
            } else if (left == 3 && right == 1) {
                emit(i, -1);
            } else {
                assert(left == 3 && right == 3);
                for (int k = 0; k < 3; ++k) emit(i + k, -1);
            }
            changed = true;
            break;
        }
        if (!changed) {
            for (int i = 0; i < n; ++i) assert(w[i] == i);
            return res;
        }
    }
}

std::vector<int> compile_two_phase_step(
    int m, int b0, int b1, int b_tie, int a0, int a1, int a_tie, int child_move) {
    if (child_move == 0) return compile_pass_or_free_step(m, b0, b1, b_tie, a0, a1, a_tie, 0);
    int s = std::abs(child_move) - 1;
    int mid0 = b0, mid1 = b1;
    auto check_evac = [&](int bc, int ac, int& mc) {
        int j = pos_mod(bc - s, m);
        if (j >= 1 && j <= 3) {
            if (child_move > 0 && ac == bc + (4 - j)) mc = ac;
            else if (child_move < 0 && ac == bc - j) mc = ac;
        }
    };
    check_evac(b0, a0, mid0);
    check_evac(b1, a1, mid1);

    int mid_tie = 0;
    if (pos_mod(mid0 - mid1, m) != 0) {
        mid_tie = 0;
    } else if (mid0 == a0 && mid1 == a1) {
        mid_tie = a_tie;
    } else if (mid0 == b0 && mid1 == b1) {
        mid_tie = b_tie;
    } else {
        int ch_b = chi_chamber(m, b0, b1, b_tie);
        int ch_a = chi_chamber(m, a0, a1, a_tie);
        int lo = std::min(ch_b, ch_a), hi = std::max(ch_b, ch_a);
        for (int cand : {0, 1}) {
            int ch_m = chi_chamber(m, mid0, mid1, cand);
            if (lo <= ch_m && ch_m <= hi) {
                mid_tie = cand;
                break;
            }
        }
    }
    std::vector<int> w1;
    if (!(mid0 == b0 && mid1 == b1 && mid_tie == b_tie)) {
        w1 = compile_pass_or_free_step(m, b0, b1, b_tie, mid0, mid1, mid_tie, 0);
    }
    std::vector<int> w2 = compile_pass_or_free_step(m, mid0, mid1, mid_tie, a0, a1, a_tie, child_move);
    w1.insert(w1.end(), w2.begin(), w2.end());
    return w1;
}

int single_packet_dp(int m, const std::vector<int>& word, int a, int e, bool allow_mid_free = false) {
    int margin = 3 * static_cast<int>(word.size()) + 8;
    int lo = std::min(a, e) - margin;
    int hi = std::max(a, e) + margin;
    int width = hi - lo + 1;
    const int INF = 1000000000;
    std::vector<int> dp(width, INF);
    dp[a - lo] = 0;

    auto relax = [&](std::vector<int>& vec) {
        for (int i = 1; i < width; ++i) vec[i] = std::min(vec[i], vec[i - 1] + 1);
        for (int i = width - 2; i >= 0; --i) vec[i] = std::min(vec[i], vec[i + 1] + 1);
    };
    if (allow_mid_free) relax(dp);

    for (int mv : word) {
        int s = std::abs(mv) - 1;
        std::vector<int> nxt(width, INF);
        for (int idx = 0; idx < width; ++idx) {
            if (dp[idx] >= INF) continue;
            int c = lo + idx;
            int j = pos_mod(c - s, m);
            if (j < 1 || j > 3) {
                nxt[idx] = std::min(nxt[idx], dp[idx]);
            } else if (mv > 0) {
                int c_r = c + (4 - j);
                int c_l = c - 1;
                if (c_r <= hi) nxt[c_r - lo] = std::min(nxt[c_r - lo], dp[idx] + (4 - j));
                if (c_l >= lo) nxt[c_l - lo] = std::min(nxt[c_l - lo], dp[idx] + 1);
            } else {
                int c_r = c + 1;
                int c_l = c - j;
                if (c_r <= hi) nxt[c_r - lo] = std::min(nxt[c_r - lo], dp[idx] + 1);
                if (c_l >= lo) nxt[c_l - lo] = std::min(nxt[c_l - lo], dp[idx] + j);
            }
        }
        if (allow_mid_free) relax(nxt);
        dp.swap(nxt);
    }
    if (allow_mid_free) return dp[e - lo];
    int best = INF;
    for (int idx = 0; idx < width; ++idx) {
        if (dp[idx] < INF) best = std::min(best, dp[idx] + std::abs((lo + idx) - e));
    }
    return best;
}

using State2 = std::tuple<int, int, int>;

std::pair<int, std::vector<State2>> coupled_two_packet_dp(
    int m, const std::vector<int>& word, int a0, int a1, int ts, int e0, int e1, int te) {
    int margin = 2 * static_cast<int>(word.size()) + 6;
    int lo0 = std::min(a0, e0) - margin, hi0 = std::max(a0, e0) + margin;
    int lo1 = std::min(a1, e1) - margin, hi1 = std::max(a1, e1) + margin;

    auto step_opts = [&](int c, int mv) {
        std::vector<std::pair<int, int>> out;
        int s = std::abs(mv) - 1;
        int j = pos_mod(c - s, m);
        if (j < 1 || j > 3) out.push_back({c, 0});
        else if (mv > 0) { out.push_back({c + 4 - j, 4 - j}); out.push_back({c - 1, 1}); }
        else { out.push_back({c + 1, 1}); out.push_back({c - j, j}); }
        return out;
    };

    int s_tie = (pos_mod(a0 - a1, m) == 0 ? ts : 0);
    std::map<State2, int> dp;
    dp[{a0, a1, s_tie}] = 0;
    std::vector<std::map<State2, State2>> par_list;

    for (int mv : word) {
        std::map<State2, int> nxt;
        std::map<State2, State2> par;
        for (const auto& [st, cost] : dp) {
            auto [c0, c1, tie] = st;
            int ch_b = chi_chamber(m, c0, c1, tie);
            for (auto [c0_n, add0] : step_opts(c0, mv)) {
                if (c0_n < lo0 || c0_n > hi0) continue;
                for (auto [c1_n, add1] : step_opts(c1, mv)) {
                    if (c1_n < lo1 || c1_n > hi1) continue;
                    int max_t = (pos_mod(c0_n - c1_n, m) == 0 ? 1 : 0);
                    for (int tie_n = 0; tie_n <= max_t; ++tie_n) {
                        int ch_a = chi_chamber(m, c0_n, c1_n, tie_n);
                        int nc = cost + add0 + add1 + 3 * std::abs(ch_a - ch_b);
                        State2 nst{c0_n, c1_n, tie_n};
                        auto it = nxt.find(nst);
                        if (it == nxt.end() || nc < it->second) {
                            nxt[nst] = nc;
                            par[nst] = st;
                        }
                    }
                }
            }
        }
        dp.swap(nxt);
        par_list.push_back(std::move(par));
    }

    int e_tie = (pos_mod(e0 - e1, m) == 0 ? te : 0);
    int ch_end = chi_chamber(m, e0, e1, e_tie);
    State2 best_st{0, 0, 0};
    int best_tot = 1000000000;
    for (const auto& [st, cost] : dp) {
        auto [c0, c1, tie] = st;
        int ch_cur = chi_chamber(m, c0, c1, tie);
        int tot = cost + std::abs(e0 - c0) + std::abs(e1 - c1) + 3 * std::abs(ch_end - ch_cur);
        if (tot < best_tot) {
            best_tot = tot;
            best_st = st;
        }
    }
    std::vector<State2> seq{best_st};
    State2 cur = best_st;
    for (int t = static_cast<int>(word.size()) - 1; t >= 0; --t) {
        cur = par_list[t].at(cur);
        seq.push_back(cur);
    }
    std::reverse(seq.begin(), seq.end());
    return {best_tot, seq};
}

std::vector<int> compile_two_packet_word(
    int m, const std::vector<int>& word, int a0, int a1, int ts, int e0, int e1, int te) {
    auto [_, seq] = coupled_two_packet_dp(m, word, a0, a1, ts, e0, e1, te);
    (void)_;
    std::vector<int> phys;
    for (size_t t = 0; t < word.size(); ++t) {
        auto [b0, b1, bt] = seq[t];
        auto [c0, c1, ct] = seq[t + 1];
        auto part = compile_two_phase_step(m, b0, b1, bt, c0, c1, ct, word[t]);
        phys.insert(phys.end(), part.begin(), part.end());
    }
    auto [lb0, lb1, lbt] = seq.back();
    int e_tie = (pos_mod(e0 - e1, m) == 0 ? te : 0);
    auto tail = compile_two_phase_step(m, lb0, lb1, lbt, e0, e1, e_tie, 0);
    phys.insert(phys.end(), tail.begin(), tail.end());
    return phys;
}

void verify_check1_winding() {
    long long checked_states = 0;
    long long checked_lattice = 0;
    for (int m = 4; m <= 24; ++m) {
        int n = m + 6;
        long long exp_sum = 1LL * n * (n - 1) / 2;
        for (int c0 = -m - 2; c0 <= m + 2; ++c0) {
            for (int c1 = -m - 2; c1 <= m + 2; ++c1) {
                int max_t = (pos_mod(c0 - c1, m) == 0 ? 1 : 0);
                for (int tie = 0; tie <= max_t; ++tie) {
                    auto [p0, p1] = packet_starts_2(m, c0, c1, tie);
                    long long s = 0;
                    for (int i = 0; i < m; ++i) s += f_embed(m, c0, c1, i);
                    for (int j = 0; j < 3; ++j) s += (p0 + j) + (p1 + j);
                    assert(s == exp_sum);
                    assert(floor_div(p0 - p1, n) == chi_chamber(m, c0, c1, tie));
                    ++checked_states;
                }
            }
        }
        if (m <= 7) {
            for (int c0 : {0, 2}) {
                for (int c1 : {0, 1, 2}) {
                    int max_t = (pos_mod(c0 - c1, m) == 0 ? 1 : 0);
                    for (int tie = 0; tie <= max_t; ++tie) {
                        auto [pb0, pb1] = packet_starts_2(m, c0, c1, tie);
                        int t0 = pos_mod(pb0, n), t1 = pos_mod(pb1, n);
                        std::set<State2> lat;
                        for (int q0 = -3; q0 <= 3; ++q0) {
                            for (int q1 = -3; q1 <= 3; ++q1) {
                                int w = q0 + q1;
                                int e0 = c0 + m * q0 + 3 * w;
                                int e1 = c1 + m * q1 + 3 * w;
                                for (int i = -m; i < 2 * m; ++i) {
                                    assert(f_embed(m, e0, e1, i + 3 * w) == f_embed(m, c0, c1, i));
                                }
                                lat.insert({e0, e1, tie});
                            }
                        }
                        for (int e0 = c0 - n; e0 <= c0 + n; ++e0) {
                            for (int e1 = c1 - n; e1 <= c1 + n; ++e1) {
                                int mt = (pos_mod(e0 - e1, m) == 0 ? 1 : 0);
                                for (int te = 0; te <= mt; ++te) {
                                    auto [pe0, pe1] = packet_starts_2(m, e0, e1, te);
                                    bool same = (pos_mod(pe0, n) == t0 && pos_mod(pe1, n) == t1);
                                    assert(same == (lat.count({e0, e1, te}) > 0));
                                    ++checked_lattice;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    std::cout << "[PASS] Check 1 (Winding & Affine Invariant): " << checked_states
              << " states, " << checked_lattice << " iff-lattice checks\n";
}

void verify_check2_dynamic_transport() {
    std::mt19937 rng(20261129);
    for (int iter = 0; iter < 500; ++iter) {
        int m = 4 + static_cast<int>(rng() % 11);
        int len = 1 + static_cast<int>(rng() % 14);
        std::vector<int> word(len);
        for (int& mv : word) {
            int s = 1 + static_cast<int>(rng() % m);
            mv = (rng() & 1) ? s : -s;
        }
        int a = static_cast<int>(rng() % (2 * m + 1)) - m;
        int e = a + static_cast<int>(rng() % (2 * m + 7)) - (m + 3);
        int c_mid = single_packet_dp(m, word, a, e, true);
        int c_end = single_packet_dp(m, word, a, e, false);
        int c_rev = single_packet_dp(m, invert_word(word), e, a, false);
        assert(c_mid == c_end && c_end == c_rev);
    }

    for (int iter = 0; iter < 500; ++iter) {
        int m = 4 + static_cast<int>(rng() % 10);
        int len = 1 + static_cast<int>(rng() % 12);
        std::vector<int> word(len);
        for (int& mv : word) {
            int s = 1 + static_cast<int>(rng() % m);
            mv = (rng() & 1) ? s : -s;
        }
        int x0 = static_cast<int>(rng() % (2 * m + 1)) - m;
        int y0 = x0 + static_cast<int>(rng() % (m + 1));
        int y1 = static_cast<int>(rng() % (2 * m + 1)) - m;
        int x1 = y1 + static_cast<int>(rng() % (m + 1));
        int lhs = single_packet_dp(m, word, x0, y1) + single_packet_dp(m, word, y0, x1);
        int rhs = single_packet_dp(m, word, x0, x1) + single_packet_dp(m, word, y0, y1);
        assert(lhs <= rhs);
    }

    long long total_turns = 0;
    for (int iter = 0; iter < 1000; ++iter) {
        int m = 4 + static_cast<int>(rng() % 10);
        int n = m + 6;
        int len = 1 + static_cast<int>(rng() % 8);
        std::vector<int> word(len);
        for (int& mv : word) {
            int s = 1 + static_cast<int>(rng() % m);
            mv = (rng() & 1) ? s : -s;
        }
        int a0 = static_cast<int>(rng() % m);
        int a1 = static_cast<int>(rng() % m);
        int ts = (pos_mod(a0 - a1, m) == 0 ? static_cast<int>(rng() & 1) : 0);
        int e0 = a0 + static_cast<int>(rng() % (2 * m + 7)) - (m + 3);
        int e1 = a1 + static_cast<int>(rng() % (2 * m + 7)) - (m + 3);
        int te = (pos_mod(e0 - e1, m) == 0 ? static_cast<int>(rng() & 1) : 0);

        int c0_c = single_packet_dp(m, word, a0, e0);
        int c1_c = single_packet_dp(m, word, a1, e1);
        int xm = std::abs(chi_chamber(m, e0, e1, te) - chi_chamber(m, a0, a1, ts));
        int form = c0_c + c1_c + 3 * xm;
        auto [dp_c, _] = coupled_two_packet_dp(m, word, a0, a1, ts, e0, e1, te);
        (void)_;
        assert(form == dp_c);

        std::vector<int> phys = compile_two_packet_word(m, word, a0, a1, ts, e0, e1, te);
        assert(static_cast<int>(phys.size()) == len + form);
        total_turns += static_cast<long long>(phys.size());

        std::vector<int> board(n, -1);
        for (int i = 0; i < m; ++i) board[pos_mod(f_embed(m, a0, a1, i), n)] = i;
        auto [ps0, ps1] = packet_starts_2(m, a0, a1, ts);
        for (int j = 0; j < 3; ++j) {
            board[pos_mod(ps0 + j, n)] = 100 + j;
            board[pos_mod(ps1 + j, n)] = 200 + j;
        }
        std::vector<int> out = apply_word(board, phys);
        std::vector<int> ch_id(m);
        std::iota(ch_id.begin(), ch_id.end(), 0);
        std::vector<int> ch_out = apply_word(ch_id, word);
        std::vector<int> exp(n, -1);
        for (int i = 0; i < m; ++i) exp[pos_mod(f_embed(m, e0, e1, i), n)] = ch_out[i];
        auto [pe0, pe1] = packet_starts_2(m, e0, e1, te);
        for (int j = 0; j < 3; ++j) {
            exp[pos_mod(pe0 + j, n)] = 100 + j;
            exp[pos_mod(pe1 + j, n)] = 200 + j;
        }
        assert(out == exp);
    }
    std::cout << "[PASS] Check 2 (Dynamic Cut-Transport & Monge Decoupling): 1000 exact replays ("
              << total_turns << " turns)\n";
}

void verify_check3_tables_and_scattered() {
    // S_6 linear 4-cycle table:
    using Arr6 = std::array<int, 6>;
    Arr6 id6{0, 1, 2, 3, 4, 5};
    std::map<Arr6, int> dist6;
    std::queue<Arr6> q6;
    dist6[id6] = 0;
    q6.push(id6);
    const int mvs6[6] = {1, -1, 2, -2, 3, -3};
    while (!q6.empty()) {
        Arr6 u = q6.front();
        q6.pop();
        int d = dist6[u];
        for (int mv : mvs6) {
            int s = std::abs(mv) - 1;
            Arr6 v = u;
            if (mv > 0) { v[s] = u[s + 1]; v[s + 1] = u[s + 2]; v[s + 2] = u[s + 3]; v[s + 3] = u[s]; }
            else { v[s] = u[s + 3]; v[s + 1] = u[s]; v[s + 2] = u[s + 1]; v[s + 3] = u[s + 2]; }
            if (!dist6.count(v)) {
                dist6[v] = d + 1;
                q6.push(v);
            }
        }
    }
    assert(dist6.size() == 720);
    std::array<int, 7> h6{};
    for (const auto& [_, d] : dist6) { (void)_; ++h6[d]; }
    assert((h6 == std::array<int, 7>{1, 6, 27, 111, 281, 243, 51}));

    // 486-case scattered gather + disperse residue histogram on width 7:
    using Arr7 = std::array<int, 7>;
    using Perm3 = std::array<int, 3>;
    std::map<std::tuple<int, int, Perm3>, int> res_tab;
    for (int r1 = 0; r1 < 3; ++r1) {
        for (int r2 = 0; r2 < 3; ++r2) {
            int span = 3 + r1 + r2;
            int pad = (7 - span) / 2;
            Arr7 init{-1, -1, -1, -1, -1, -1, -1};
            init[pad] = 0;
            init[pad + 1 + r1] = 1;
            init[pad + 2 + r1 + r2] = 2;
            Arr7 root{0, 1, 2, 3, 4, 5, 6};
            std::map<Arr7, int> dist;
            std::queue<Arr7> q;
            dist[root] = 0;
            q.push(root);
            int found = 0;
            while (!q.empty() && found < 6) {
                Arr7 u = q.front();
                q.pop();
                int d = dist[u];
                std::vector<int> mp;
                for (int i = 0; i < 7; ++i) if (init[u[i]] >= 0) mp.push_back(i);
                if (mp[2] - mp[0] == 2) {
                    Perm3 pi{init[u[mp[0]]], init[u[mp[1]]], init[u[mp[2]]]};
                    if (!res_tab.count({r1, r2, pi})) {
                        res_tab[{r1, r2, pi}] = d;
                        ++found;
                    }
                }
                for (int s = 0; s < 4; ++s) {
                    for (int sgn : {1, -1}) {
                        Arr7 v = u;
                        if (sgn > 0) { v[s] = u[s + 1]; v[s + 1] = u[s + 2]; v[s + 2] = u[s + 3]; v[s + 3] = u[s]; }
                        else { v[s] = u[s + 3]; v[s + 1] = u[s]; v[s + 2] = u[s + 1]; v[s + 3] = u[s + 2]; }
                        if (!dist.count(v)) {
                            dist[v] = d + 1;
                            q.push(v);
                        }
                    }
                }
            }
            assert(found == 6);
        }
    }
    std::vector<Perm3> perms3{{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    std::array<int, 6> hist486{};
    for (int r1 = 0; r1 < 3; ++r1)
        for (int r2 = 0; r2 < 3; ++r2)
            for (int s1 = 0; s1 < 3; ++s1)
                for (int s2 = 0; s2 < 3; ++s2)
                    for (const auto& sig : perms3) {
                        int best = 99;
                        for (const auto& pis : perms3) {
                            Perm3 pit{sig[pis[0]], sig[pis[1]], sig[pis[2]]};
                            best = std::min(best, res_tab[{r1, r2, pis}] + res_tab[{s1, s2, pit}]);
                        }
                        assert(best <= (r1 + r2 + s1 + s2) / 3 + 4);
                        ++hist486[best];
                    }
    assert((hist486 == std::array<int, 6>{1, 12, 76, 220, 168, 9}));
    std::cout << "[PASS] Check 3 (S_6 Table & 486-Case Scattered Gather Table): L_6=6, max_joint=5 (9/486)\n";
}

void verify_check4_minimax() {
    long long pairs = 0;
    for (int n = 10; n <= 26; ++n) {
        int m = n - 6;
        int worst = 0;
        for (int a1 = 0; a1 < m; ++a1) {
            int max_ts = (a1 == 0 ? 1 : 0);
            for (int ts = 0; ts <= max_ts; ++ts) {
                auto [ps0, ps1] = packet_starts_2(m, 0, a1, ts);
                int p0_s = pos_mod(ps0, n), p1_s = pos_mod(ps1, n);
                int ch_s = chi_chamber(m, 0, a1, ts);
                for (int t0 = 0; t0 < n; ++t0) {
                    for (int t1 = 0; t1 < n; ++t1) {
                        int diff = pos_mod(t0 - t1, n);
                        if (diff < 3 || diff > n - 3) continue;
                        int t1_lift = (t1 < t0 ? t1 : t1 - n);
                        int c0 = t0 - 3, c1 = t1_lift;
                        int te = (c0 == c1 ? 1 : 0);
                        int best = 1000000000;
                        for (int q0 = -2; q0 <= 2; ++q0) {
                            for (int q1 = -2; q1 <= 2; ++q1) {
                                int w = q0 + q1;
                                int e0 = c0 + m * q0 + 3 * w;
                                int e1 = c1 + m * q1 + 3 * w;
                                int cost = std::abs(e0) + std::abs(e1 - a1)
                                         + 3 * std::abs(chi_chamber(m, e0, e1, te) - ch_s);
                                best = std::min(best, cost);
                            }
                        }
                        assert(best <= m + 3);
                        int d0 = pos_mod(t0 - p0_s, n);
                        int d1 = pos_mod(t1 - p1_s, n);
                        double del0 = n / 2.0 - std::min(d0, n - d0);
                        double del1 = n / 2.0 - std::min(d1, n - d1);
                        double sb = n - std::max({del0 + del1 - 3.0, std::abs(del0 - del1), 3.0});
                        assert(best <= sb + 1e-9);
                        worst = std::max(worst, best);
                        ++pairs;
                    }
                }
            }
        }
        assert(worst == m + 3);
    }
    std::cout << "[PASS] Check 4 (Universal Pure-Transport Minimax <= m+3): exact max = m+3 on 10<=N<=26 ("
              << pairs << " pairs)\n";
}

void verify_check5_common_diagonal_and_obstructions() {
    // 5A. Exhaustive 6-gap cyclic re-partitioning minimax <= floor(m/2) up to m = 28:
    long long comps = 0;
    for (int m = 4; m <= 28; ++m) {
        int worst = 0;
        for (int g0 = 0; g0 <= m; ++g0)
            for (int g1 = 0; g1 <= m - g0; ++g1)
                for (int g2 = 0; g2 <= m - g0 - g1; ++g2)
                    for (int g3 = 0; g3 <= m - g0 - g1 - g2; ++g3)
                        for (int g4 = 0; g4 <= m - g0 - g1 - g2 - g3; ++g4) {
                            int g5 = m - g0 - g1 - g2 - g3 - g4;
                            int g[6] = {g0, g1, g2, g3, g4, g5};
                            int v = 1000000;
                            for (int i = 0; i < 3; ++i) {
                                int p0 = g[i] + g[(i + 1) % 6];
                                int p1 = g[(i + 3) % 6] + g[(i + 4) % 6];
                                v = std::min(v, std::max(p0, p1));
                            }
                            worst = std::max(worst, v);
                            ++comps;
                        }
        assert(worst == m / 2);
    }

    // 5B. Variable-offset leading-edge gather + trailing-edge disperse residue table on width 8:
    using Arr8 = std::array<int, 8>;
    using Perm3 = std::array<int, 3>;
    auto bfs_off = [&](int p0_idx, int r1, int r2) {
        Arr8 init{-1, -1, -1, -1, -1, -1, -1, -1};
        init[p0_idx] = 0;
        init[p0_idx + 1 + r1] = 1;
        init[p0_idx + 2 + r1 + r2] = 2;
        Arr8 root{0, 1, 2, 3, 4, 5, 6, 7};
        std::map<Arr8, int> dist;
        std::queue<Arr8> q;
        dist[root] = 0;
        q.push(root);
        std::map<std::pair<int, Perm3>, int> res;
        while (!q.empty()) {
            Arr8 u = q.front();
            q.pop();
            int d = dist[u];
            std::vector<int> mp;
            for (int i = 0; i < 8; ++i) if (init[u[i]] >= 0) mp.push_back(i);
            if (mp[2] - mp[0] == 2) {
                Perm3 pi{init[u[mp[0]]], init[u[mp[1]]], init[u[mp[2]]]};
                if (!res.count({mp[0], pi})) res[{mp[0], pi}] = d;
            }
            if (d >= 4) continue;
            for (int s = 0; s < 5; ++s) {
                for (int sgn : {1, -1}) {
                    Arr8 v = u;
                    if (sgn > 0) { v[s] = u[s + 1]; v[s + 1] = u[s + 2]; v[s + 2] = u[s + 3]; v[s + 3] = u[s]; }
                    else { v[s] = u[s + 3]; v[s + 1] = u[s]; v[s + 2] = u[s + 1]; v[s + 3] = u[s + 2]; }
                    if (!dist.count(v)) {
                        dist[v] = d + 1;
                        q.push(v);
                    }
                }
            }
        }
        return res;
    };
    const int exp_eps[3][3] = {{0, 1, 1}, {1, 2, 1}, {1, 1, 2}};
    for (int r1 = 0; r1 < 3; ++r1) {
        for (int r2 = 0; r2 < 3; ++r2) {
            auto st = bfs_off(1, r1, r2);
            auto dt = bfs_off(4 - r1 - r2, r1, r2);
            int best_net = 99;
            for (const auto& [ks, cs] : st) {
                auto it = dt.find({ks.first, ks.second});
                (void)it;
                for (const auto& [kd, cd] : dt) {
                    if (kd.second != ks.second) continue;
                    int net = cs + cd + (ks.first - 1) + (4 - kd.first) - (r1 + r2);
                    best_net = std::min(best_net, net);
                }
            }
            assert(best_net == exp_eps[r1][r2]);
        }
    }

    // 5C. Obstruction witnesses (Geodesic sensitivity, w!=0 on R_5 & R_7, Claude 12-site = 11):
    auto min_w0 = [&](int m_sz, const std::vector<int>& w_ch) {
        int ch = m_sz / 2;
        int best = 1000000;
        for (int q = -2; q <= 2; ++q) {
            int e0 = ch + m_sz * q, e1 = ch - m_sz * q;
            for (int te : {0, 1}) {
                int tot = static_cast<int>(w_ch.size()) + single_packet_dp(m_sz, w_ch, 0, e0)
                        + single_packet_dp(m_sz, w_ch, 0, e1)
                        + 3 * std::abs(chi_chamber(m_sz, e0, e1, te) - chi_chamber(m_sz, 0, 0, 0));
                best = std::min(best, tot);
            }
        }
        return best;
    };
    assert(min_w0(6, {-6, -6, -3, -3}) == 10 && min_w0(6, {6, 6, 3, 3}) == 14 && b_cap(12) == 13);
    assert(min_w0(8, {-8, -8, -2, 6, -4, -4}) == 14 && min_w0(8, {8, 8, 6, -2, 4, 4}) == 18 && b_cap(14) == 17);

    std::vector<int> claude12{6, 7, 11, 10, 9, 8, 0, 1, 2, 3, 4, 5};
    auto g678 = apply_turn(claude12, -3);
    assert(g678[0] == 6 && g678[1] == 7 && g678[2] == 8);
    std::vector<int> w_cl{2, 1, -8, 11, -12, 10, 9, -11, 6, 5, 4, -1};
    assert(w_cl.size() == 12 && static_cast<int>(w_cl.size()) <= b_cap(12));
    std::vector<int> id12(12);
    std::iota(id12.begin(), id12.end(), 0);
    assert(apply_word(claude12, w_cl) == id12);

    std::cout << "[PASS] Check 5 (Common-Diagonal <=m/2, Residue Excess {0,1,2}, & Obstructions): "
              << comps << " 6-gap compositions checked\n";
}

}  // namespace

int main() {
    verify_check1_winding();
    verify_check2_dynamic_transport();
    verify_check3_tables_and_scattered();
    verify_check4_minimax();
    verify_check5_common_diagonal_and_obstructions();
    std::cout << "ALL C++17 SIX-SITE SCATTERED TRANSPORT VERIFICATIONS PASSED.\n";
    return 0;
}
