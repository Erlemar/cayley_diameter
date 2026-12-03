// Standalone C++17 verifier for AGY-17:
// Divisible-Gap Common-Diagonal Selection, All-Winding Affine Lower Bounds,
// Parameterized Obstruction Families (B_q, H_q, P_1) with Explicit Remedies,
// and General-Residue Local Offset & Guard-Site Accounting.
//
// Compile & run:
//   clang++ -O3 -std=c++17 -Wall -Wextra -Werror verify_six_site_divisible_gap_selection.cpp -o /tmp/verify_six_site_divisible_gap_selection && /tmp/verify_six_site_divisible_gap_selection

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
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
    int q = a / b;
    int r = a % b;
    if (r != 0 && ((r > 0) != (b > 0))) --q;
    return q;
}

int pos_mod(int a, int b) {
    int r = a % b;
    return r < 0 ? r + b : r;
}

int b_cap(int n) {
    return (n * n + 4 + 11) / 12;
}

std::vector<int> apply_turn(const std::vector<int>& board, int move) {
    int n = static_cast<int>(board.size());
    int s = pos_mod(std::abs(move) - 1, n);
    std::vector<int> out = board;
    int i0 = s, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
    if (move > 0) {
        out[i0] = board[i1]; out[i1] = board[i2]; out[i2] = board[i3]; out[i3] = board[i0];
    } else {
        out[i0] = board[i3]; out[i1] = board[i0]; out[i2] = board[i1]; out[i3] = board[i2];
    }
    return out;
}

std::vector<int> apply_word(const std::vector<int>& board, const std::vector<int>& word) {
    std::vector<int> cur = board;
    for (int mv : word) cur = apply_turn(cur, mv);
    return cur;
}

std::vector<int> invert_word(const std::vector<int>& word) {
    std::vector<int> out(word.rbegin(), word.rend());
    for (int& mv : out) mv = -mv;
    return out;
}

std::vector<int> shift_word(const std::vector<int>& word, int shift, int n) {
    std::vector<int> out;
    out.reserve(word.size());
    for (int mv : word) {
        int st = pos_mod(std::abs(mv) - 1 + shift, n) + 1;
        out.push_back(mv > 0 ? st : -st);
    }
    return out;
}

std::vector<int> minimum_lift(const std::vector<int>& perm) {
    int n = static_cast<int>(perm.size());
    std::vector<int> disp(n);
    int sum_d = 0;
    for (int i = 0; i < n; ++i) {
        disp[i] = pos_mod(perm[i] - i, n);
        sum_d += disp[i];
    }
    int k_low = sum_d / n;
    std::vector<int> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
        return disp[a] > disp[b];
    });
    for (int j = 0; j < k_low; ++j) disp[idx[j]] -= n;
    std::vector<int> lift(n);
    for (int i = 0; i < n; ++i) lift[i] = i + disp[i];
    return lift;
}

std::vector<int> outgoing_counts(const std::vector<int>& lift) {
    int n = static_cast<int>(lift.size());
    std::vector<int> counts(n, 0);
    for (int i = 0; i < n; ++i) {
        int wi = lift[i];
        int cnt = 0;
        for (int r = 0; r < n; ++r) {
            int q0 = (r <= i) ? 1 : 0;
            int first_val = lift[r] + q0 * n;
            if (first_val < wi) cnt += (wi - 1 - first_val) / n + 1;
        }
        counts[i] = cnt;
    }
    return counts;
}

int affine_length(const std::vector<int>& lift) {
    auto oc = outgoing_counts(lift);
    return std::accumulate(oc.begin(), oc.end(), 0);
}

std::vector<int> perfect_finish(std::vector<int> c) {
    int n = static_cast<int>(c.size());
    int sum_c = 0;
    for (int x : c) {
        assert(x >= 0 && x % 3 == 0);
        sum_c += x;
    }
    int packet = -1;
    for (int i = 0; i < n; ++i) {
        if (c[i] == 0 && c[(i + 1) % n] == 0 && c[(i + 2) % n] == 0) {
            packet = i;
            break;
        }
    }
    assert(packet != -1);
    int left = sum_c / 3;
    std::vector<int> word;
    word.reserve(left);
    while (static_cast<int>(word.size()) < left) {
        int i = pos_mod(packet - 1, n);
        if (c[i] > 0) {
            word.push_back(i + 1);
            c[(i + 3) % n] = c[i] - 3;
            c[i] = 0;
        }
        packet = i;
    }
    return word;
}

std::vector<int> step_code_linear(std::vector<int> out, int mv) {
    int base = std::abs(mv) - 1;
    int steps[3];
    if (mv > 0) { steps[0] = base; steps[1] = base + 1; steps[2] = base + 2; }
    else { steps[0] = base + 2; steps[1] = base + 1; steps[2] = base; }
    for (int k = 0; k < 3; ++k) {
        int i = steps[k];
        int a = out[i], b = out[i + 1];
        if (a > b) { out[i] = b; out[i + 1] = a - 1; }
        else { out[i] = b + 1; out[i + 1] = a; }
    }
    return out;
}

int f_embed(int m, std::pair<int, int> cuts, int i) {
    return i + 3 * (1 + floor_div(i - cuts.first, m)) + 3 * (1 + floor_div(i - cuts.second, m));
}

int chi_chamber(int m, std::pair<int, int> cuts, int tie = 0) {
    int d = cuts.first - cuts.second;
    if (pos_mod(d, m) != 0) return floor_div(d, m);
    int q = floor_div(d, m);
    return tie == 0 ? q - 1 : q;
}

std::pair<int, int> packet_starts_2(int m, std::pair<int, int> cuts, int tie = 0) {
    int ch = chi_chamber(m, cuts, tie);
    return {cuts.first + 3 + 3 * ch, cuts.second - 3 * ch};
}

std::pair<std::vector<int>, std::vector<int>> comparison_network(int m, const std::vector<int>& word) {
    std::vector<int> literal(m), network(m);
    std::iota(literal.begin(), literal.end(), 0);
    std::iota(network.begin(), network.end(), 0);
    for (int mv : word) {
        int base = std::abs(mv) - 1;
        int steps[3];
        if (mv > 0) { steps[0] = base; steps[1] = base + 1; steps[2] = base + 2; }
        else { steps[0] = base + 2; steps[1] = base + 1; steps[2] = base; }
        for (int k = 0; k < 3; ++k) {
            int left = pos_mod(steps[k], m);
            int right = (left + 1) % m;
            int wrap = (right == 0) ? m : 0;
            int x = literal[left], y = literal[right] + wrap;
            literal[left] = y; literal[right] = x - wrap;
            int xh = network[left], yh = network[right] + wrap;
            if (xh < yh) {
                network[left] = yh; network[right] = xh - wrap;
            }
        }
    }
    return {literal, network};
}

int rank_left(const std::vector<int>& arr, int a, int e) {
    int m = static_cast<int>(arr.size());
    int r = 0;
    for (int i = 0; i < m; ++i) {
        r += std::max(0, floor_div(e - 1 - i, m) - floor_div(a - 1 - arr[i], m));
    }
    return r;
}

int rank_right(const std::vector<int>& arr, int a, int e) {
    int m = static_cast<int>(arr.size());
    int r = 0;
    for (int i = 0; i < m; ++i) {
        r += std::max(0, floor_div(a - 1 - arr[i], m) - floor_div(e - 1 - i, m));
    }
    return r;
}

int packet_cost(const std::vector<int>& arr, int a, int e) {
    return a - e + 2 * rank_left(arr, a, e);
}

std::vector<int> invert_periodic_lift(const std::vector<int>& u) {
    int m = static_cast<int>(u.size());
    std::vector<int> inv(m, 0);
    for (int x = 0; x < m; ++x) {
        int q = floor_div(u[x], m);
        int r = pos_mod(u[x], m);
        inv[r] = x - q * m;
    }
    return inv;
}

std::vector<int> compile_pass_or_free_step(
    int m, std::pair<int, int> b_cuts, int b_tie,
    std::pair<int, int> a_cuts, int a_tie, int child_move = 0) {
    int n = m + 6;
    std::vector<int> w(n, 0), lengths(n, 0);
    auto p_src = packet_starts_2(m, b_cuts, b_tie);
    auto p_dst = packet_starts_2(m, a_cuts, a_tie);

    auto assign = [&](int src, int dst, int width) {
        lengths[pos_mod(dst, n)] = width;
        for (int j = 0; j < width; ++j) {
            int sj = src + j;
            w[pos_mod(sj, n)] = dst + j - floor_div(sj, n) * n;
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
        int dst_val = f_embed(m, a_cuts, pos_mod(target, m)) + floor_div(target, m) * n;
        assign(f_embed(m, b_cuts, i), dst_val, 1);
    }
    assign(p_src.first, p_dst.first, 3);
    assign(p_src.second, p_dst.second, 3);

    std::vector<int> res;
    auto emit = [&](int at, int sgn) {
        int mv = sgn * (pos_mod(at, n) + 1);
        int idx = std::abs(mv) - 1;
        int blk[4], out[4];
        for (int j = 0; j < 4; ++j) {
            int ij = idx + j;
            blk[j] = w[pos_mod(ij, n)] + floor_div(ij, n) * n;
        }
        if (mv > 0) { out[0] = blk[1]; out[1] = blk[2]; out[2] = blk[3]; out[3] = blk[0]; }
        else { out[0] = blk[3]; out[1] = blk[0]; out[2] = blk[1]; out[3] = blk[2]; }
        for (int j = 0; j < 4; ++j) {
            int ij = idx + j;
            w[pos_mod(ij, n)] = out[j] - floor_div(ij, n) * n;
        }
        res.push_back(mv);
    };

    if (child_move != 0) {
        int span = f_embed(m, b_cuts, s + 3) - f_embed(m, b_cuts, s);
        assert(span % 3 == 0);
        for (int off = 0; off < span; off += 3) {
            if (child_move > 0) emit(f_embed(m, b_cuts, s) + off, 1);
            else emit(f_embed(m, b_cuts, s + 3) - 3 - off, -1);
        }
    }

    while (true) {
        bool changed = false;
        for (int i = 0; i < n; ++i) {
            int a = w[i];
            int left = lengths[pos_mod(a, n)];
            if (!left) continue;
            int j = i + left;
            int b = w[pos_mod(j, n)] + floor_div(j, n) * n;
            if (a < b) continue;
            int right = lengths[pos_mod(b, n)];
            if (left == 1 && right == 3) emit(i, 1);
            else if (left == 3 && right == 1) emit(i, -1);
            else {
                assert(left == 3 && right == 3);
                for (int k = 0; k < 3; ++k) emit(i + k, -1);
            }
            changed = true;
            break;
        }
        if (!changed) break;
    }
    for (int i = 0; i < n; ++i) assert(w[i] == i);
    return res;
}

std::vector<int> compile_two_phase_step(
    int m, std::pair<int, int> b_cuts, int b_tie,
    std::pair<int, int> a_cuts, int a_tie, int child_move) {
    if (child_move == 0) return compile_pass_or_free_step(m, b_cuts, b_tie, a_cuts, a_tie, 0);
    int s = std::abs(child_move) - 1;
    std::pair<int, int> mid = b_cuts;
    int bc[2] = {b_cuts.first, b_cuts.second};
    int ac[2] = {a_cuts.first, a_cuts.second};
    int mc[2] = {b_cuts.first, b_cuts.second};
    for (int r = 0; r < 2; ++r) {
        int j = pos_mod(bc[r] - s, m);
        if (j >= 1 && j <= 3) {
            if (child_move > 0 && ac[r] == bc[r] + (4 - j)) mc[r] = ac[r];
            else if (child_move < 0 && ac[r] == bc[r] - j) mc[r] = ac[r];
        }
    }
    mid = {mc[0], mc[1]};
    int mid_tie = 0;
    if (pos_mod(mid.first - mid.second, m) != 0) mid_tie = 0;
    else if (mid == a_cuts) mid_tie = a_tie;
    else if (mid == b_cuts) mid_tie = b_tie;
    else {
        int ch_b = chi_chamber(m, b_cuts, b_tie);
        int ch_a = chi_chamber(m, a_cuts, a_tie);
        for (int cand : {0, 1}) {
            int ch_m = chi_chamber(m, mid, cand);
            if (std::min(ch_b, ch_a) <= ch_m && ch_m <= std::max(ch_b, ch_a)) {
                mid_tie = cand;
                break;
            }
        }
    }
    std::vector<int> w1;
    if (!(mid == b_cuts && mid_tie == b_tie)) w1 = compile_pass_or_free_step(m, b_cuts, b_tie, mid, mid_tie, 0);
    std::vector<int> w2 = compile_pass_or_free_step(m, mid, mid_tie, a_cuts, a_tie, child_move);
    w1.insert(w1.end(), w2.begin(), w2.end());
    return w1;
}

std::pair<int, std::vector<int>> single_packet_dp(int m, const std::vector<int>& word, int a, int e) {
    int span = std::abs(e - a) + 4 * static_cast<int>(word.size()) + m + 8;
    int lo = std::min(a, e) - span, hi = std::max(a, e) + span;
    int width = hi - lo + 1;
    const int INF = 1e9;
    std::vector<int> dp(width, INF);
    dp[a - lo] = 0;
    std::vector<std::vector<int>> parents(word.size(), std::vector<int>(width, -1));
    for (size_t t = 0; t < word.size(); ++t) {
        int mv = word[t];
        int s = std::abs(mv) - 1;
        std::vector<int> nxt(width, INF);
        for (int idx = 0; idx < width; ++idx) {
            if (dp[idx] >= INF) continue;
            int c = lo + idx;
            int j = pos_mod(c - s, m);
            std::pair<int, int> opts[2];
            int n_opts = 0;
            if (j < 1 || j > 3) { opts[n_opts++] = {c, 0}; }
            else if (mv > 0) { opts[n_opts++] = {c - 1, 1}; opts[n_opts++] = {c + (4 - j), 4 - j}; }
            else { opts[n_opts++] = {c + 1, 1}; opts[n_opts++] = {c - j, j}; }
            for (int k = 0; k < n_opts; ++k) {
                int nc = opts[k].first, nv = dp[idx] + opts[k].second;
                if (nc >= lo && nc <= hi && nv < nxt[nc - lo]) {
                    nxt[nc - lo] = nv;
                    parents[t][nc - lo] = idx;
                }
            }
        }
        dp.swap(nxt);
    }
    int best_idx = 0, best_tot = INF;
    for (int idx = 0; idx < width; ++idx) {
        if (dp[idx] < INF && dp[idx] + std::abs(e - (lo + idx)) < best_tot) {
            best_tot = dp[idx] + std::abs(e - (lo + idx));
            best_idx = idx;
        }
    }
    std::vector<int> path(word.size() + 1);
    int cur = best_idx;
    for (int t = static_cast<int>(word.size()); t >= 1; --t) {
        path[t] = lo + cur;
        cur = parents[t - 1][cur];
    }
    path[0] = lo + cur;
    return {best_tot, path};
}

std::vector<int> folded_transport(
    int m, const std::vector<int>& child,
    std::pair<int, int> start, int start_tie,
    std::pair<int, int> end, int end_tie) {
    auto sol0 = single_packet_dp(m, child, start.first, end.first);
    auto sol1 = single_packet_dp(m, child, start.second, end.second);
    int strip = chi_chamber(m, start, start_tie);
    int last_strip = chi_chamber(m, end, end_tie);
    int initial_strip = strip;
    int direction = (last_strip > strip) ? 1 : -1;
    std::pair<int, int> original = start;
    std::vector<int> physical;

    auto fold = [&](std::pair<int, int> cuts) -> std::pair<std::pair<int, int>, int> {
        int x = cuts.first, y = cuts.second;
        int residue = pos_mod(x - y - strip * m, 2 * m);
        int diff = strip * m + std::min(residue, 2 * m - residue);
        std::pair<int, int> pr = {(x + y + diff) / 2, (x + y - diff) / 2};
        int tie = (pos_mod(diff, m) == 0 && floor_div(diff, m) == strip) ? 1 : 0;
        return {pr, tie};
    };

    auto enter_next_strip = [&]() {
        if (strip == last_strip) return;
        int wall = m * (direction > 0 ? strip + 1 : strip);
        if (original.first - original.second == wall) {
            auto [pr, before] = fold(original);
            strip += direction;
            auto step_w = compile_two_phase_step(m, pr, before, pr, 1 - before, 0);
            physical.insert(physical.end(), step_w.begin(), step_w.end());
        }
    };

    auto emit = [&](std::pair<int, int> next_cuts, int move) {
        auto [old_c, old_t] = fold(original);
        auto [new_c, new_t] = fold(next_cuts);
        auto step_w = compile_two_phase_step(m, old_c, old_t, new_c, new_t, move);
        physical.insert(physical.end(), step_w.begin(), step_w.end());
        original = next_cuts;
        enter_next_strip();
    };

    auto free_to = [&](std::pair<int, int> goal) {
        while (original.first != goal.first) {
            std::pair<int, int> nxt = {original.first + (goal.first > original.first ? 1 : -1), original.second};
            emit(nxt, 0);
        }
        while (original.second != goal.second) {
            std::pair<int, int> nxt = {original.first, original.second + (goal.second > original.second ? 1 : -1)};
            emit(nxt, 0);
        }
    };

    enter_next_strip();
    for (size_t t = 0; t < child.size(); ++t) {
        int mv = child[t];
        std::pair<int, int> after = {sol0.second[t + 1], sol1.second[t + 1]};
        int mc[2] = {original.first, original.second};
        int oc[2] = {original.first, original.second};
        int ac[2] = {after.first, after.second};
        for (int r = 0; r < 2; ++r) {
            int j = pos_mod(oc[r] - std::abs(mv) + 1, m);
            if (j >= 1 && j <= 3) {
                int exit_cut = (mv > 0) ? oc[r] + 4 - j : oc[r] - j;
                if (ac[r] == exit_cut) mc[r] = exit_cut;
            }
        }
        free_to({mc[0], mc[1]});
        emit(after, mv);
    }
    free_to(end);
    assert(strip == last_strip && fold(original).first == end);
    assert(static_cast<int>(physical.size()) ==
           static_cast<int>(child.size()) + sol0.first + sol1.first + 3 * std::abs(strip - initial_strip));
    return physical;
}

std::vector<int> monotone_middle(int m, const std::vector<int>& child, int start, std::pair<int, int> end, bool exchange) {
    auto [lit, h_net] = comparison_network(m, child);
    assert(end.first <= start && start <= end.second && end.second - end.first == m);
    assert(packet_cost(h_net, start, end.first) == start - end.first);
    assert(packet_cost(h_net, start, end.second) == end.second - start);
    std::pair<int, int> cuts = {start, start};
    std::vector<int> middle;
    for (int mv : child) {
        int s0 = std::abs(mv) - 1;
        int left = cuts.first, right = cuts.second;
        int jl = pos_mod(left - s0, m);
        if (jl >= 1 && jl <= 3) left -= (mv > 0 ? 1 : jl);
        int jr = pos_mod(right - s0, m);
        if (jr >= 1 && jr <= 3) right += (mv > 0 ? 4 - jr : 1);
        std::pair<int, int> nw = {left, right};
        auto sw = compile_two_phase_step(m, cuts, cuts == end ? 1 : 0, nw, nw == end ? 1 : 0, mv);
        middle.insert(middle.end(), sw.begin(), sw.end());
        cuts = nw;
    }
    auto fin = compile_two_phase_step(m, cuts, cuts == end ? 1 : 0, end, 1, 0);
    middle.insert(middle.end(), fin.begin(), fin.end());
    if (exchange) {
        auto ex = compile_two_phase_step(m, end, 1, end, 0, 0);
        middle.insert(middle.end(), ex.begin(), ex.end());
    }
    assert(static_cast<int>(middle.size()) == static_cast<int>(child.size()) + m + (exchange ? 3 : 0));
    return middle;
}

void divisible_gap_gathers(
    int n, int a, int b, const std::array<int, 6>& zk,
    std::vector<int>& u_word, std::vector<int>& v_word, std::array<int, 6>& gaps) {
    assert(zk[0] == 0);
    for (int j = 0; j < 6; ++j) {
        gaps[j] = pos_mod(zk[(j + 1) % 6] - zk[j] - 1, n);
        assert(gaps[j] % 3 == 0);
    }
    u_word.clear();
    for (int idx : {1, 2}) {
        int pos = zk[idx];
        while (pos > idx) {
            u_word.push_back(-(pos_mod(pos - 3, n) + 1));
            pos -= 3;
        }
    }
    for (int idx : {4, 3}) {
        int pos = zk[idx];
        while (pos < zk[5] - (5 - idx)) {
            u_word.push_back(pos_mod(pos, n) + 1);
            pos += 3;
        }
    }
    std::array<int, 3> l_dst = {pos_mod(zk[0] - a, n), pos_mod(zk[1] - a, n), pos_mod(zk[2] - a, n)};
    std::array<int, 3> r_dst = {pos_mod(zk[3] + b, n), pos_mod(zk[4] + b, n), pos_mod(zk[5] + b, n)};
    v_word.clear();
    for (int idx : {1, 0}) {
        int pos = l_dst[idx];
        int rem = pos_mod(l_dst[2] - pos - (2 - idx), n);
        while (rem > 0) {
            v_word.push_back(pos_mod(pos, n) + 1);
            pos = pos_mod(pos + 3, n);
            rem -= 3;
        }
    }
    for (int idx : {1, 2}) {
        int pos = r_dst[idx];
        int rem = pos_mod(pos - r_dst[0] - idx, n);
        while (rem > 0) {
            v_word.push_back(-(pos_mod(pos - 3, n) + 1));
            pos = pos_mod(pos - 3, n);
            rem -= 3;
        }
    }
}

void verify_suite_1_parent_wire_ranks() {
    std::mt19937 rng(2026112901u);
    int splits_checked = 0, word_checks = 0;
    for (int trial = 0; trial < 150; ++trial) {
        int k_blocks = 3 + static_cast<int>(rng() % 6);
        int m = 3 * k_blocks;
        int n = m + 6;
        int a = 3 + static_cast<int>(rng() % (n - 5));
        int b = n - a;
        std::vector<int> cuts(5);
        for (int& c : cuts) c = static_cast<int>(rng() % (k_blocks + 1));
        std::sort(cuts.begin(), cuts.end());
        std::array<int, 7> bounds = {0, cuts[0], cuts[1], cuts[2], cuts[3], cuts[4], k_blocks};
        std::array<int, 6> z6{};
        z6[0] = 0;
        for (int i = 0; i < 5; ++i) z6[i + 1] = z6[i] + 1 + 3 * (bounds[i + 1] - bounds[i]);
        std::set<int> zset(z6.begin(), z6.end());
        std::vector<int> rem;
        for (int i = 0; i < n; ++i) if (!zset.count(i)) rem.push_back(i);
        std::shuffle(rem.begin(), rem.end(), rng);
        std::set<int> low_all = {z6[0], z6[1], z6[2]};
        for (int i = 0; i < b - 3; ++i) low_all.insert(rem[i]);
        std::vector<int> w(n);
        for (int i = 0; i < n; ++i) w[i] = low_all.count(i) ? i - a : i + b;
        for (int sw = 0; sw < n * 3; ++sw) {
            int u = rem[rng() % rem.size()], v = rem[rng() % rem.size()];
            if (u != v && -a <= w[v] - u && w[v] - u <= b && -a <= w[u] - v && w[u] - v <= b) {
                std::swap(w[u], w[v]);
            }
        }
        std::vector<int> p_board(n);
        for (int i = 0; i < n; ++i) p_board[i] = pos_mod(w[i], n);
        int ell_w = affine_length(w);
        assert(ell_w == affine_length(minimum_lift(p_board)));

        auto w_ext = [&](int u) { return w[pos_mod(u, n)] + floor_div(u, n) * n; };
        int cyc_sum = 0;
        for (int k_or = 0; k_or < 6; ++k_or) {
            int rot = z6[k_or];
            std::array<int, 6> zk_unw{}, zk{};
            for (int j = 0; j < 6; ++j) {
                zk_unw[j] = rot + pos_mod(z6[(k_or + j) % 6] - rot, n);
                zk[j] = zk_unw[j] - rot;
            }
            int rho_L = 0, rho_R = 0;
            for (int u = zk_unw[0] + 1; u < zk_unw[2]; ++u)
                if (u != zk_unw[1] && w_ext(u) < zk_unw[2] - a) ++rho_L;
            for (int u = zk_unw[3] + 1; u < zk_unw[5]; ++u)
                if (u != zk_unw[4] && w_ext(u) > zk_unw[3] + b) ++rho_R;
            cyc_sum += rho_L + rho_R;

            std::vector<int> u_word, v_word;
            std::array<int, 6> gk{};
            divisible_gap_gathers(n, a, b, zk, u_word, v_word, gk);
            int dL = a - (gk[0] + gk[1]), dR = b - (gk[3] + gk[4]);
            int c0 = 0, c1 = m - gk[5];
            int e0 = 3 - dL, e1 = c1 + (dR - 3);

            std::vector<int> live_u;
            for (int u = rot + 1; u < rot + n; ++u) if (!zset.count(pos_mod(u, n))) live_u.push_back(u);
            int base_y = zk_unw[2] - a;
            std::map<int, std::pair<int, int>> y_mod;
            int j_cnt = 0;
            for (int y = base_y + 1; y < base_y + n; ++y) {
                if (!zset.count(pos_mod(y - b, n))) {
                    y_mod[pos_mod(y, n)] = {e0 + j_cnt, y};
                    ++j_cnt;
                }
            }
            std::vector<int> v_inh(m);
            for (int x = 0; x < m; ++x) {
                int wy = w_ext(live_u[x]);
                auto [jb, yref] = y_mod[pos_mod(wy, n)];
                v_inh[x] = jb + floor_div(wy - yref, n) * m;
            }
            assert(affine_length(v_inh) == ell_w - 3 * (n - 3));
            auto inv_inh = invert_periodic_lift(v_inh);
            assert(rank_left(inv_inh, c0, e0) == rho_L);
            assert(rank_right(inv_inh, c1, e1) == rho_R);

            if (splits_checked < 60) {
                std::vector<int> rw(6);
                for (int& mv : rw) mv = (rng() % 2 ? 1 : -1) * (1 + static_cast<int>(rng() % m));
                auto [lit, h_net] = comparison_network(m, rw);
                int r0_w = (packet_cost(h_net, c0, e0) - std::abs(e0 - c0)) / 2;
                int r1_w = (packet_cost(h_net, c1, e1) - std::abs(e1 - c1)) / 2;
                assert(std::max(0, 3 - dL) + r0_w == rank_left(h_net, c0, e0));
                assert(std::max(0, 3 - dR) + r1_w == rank_right(h_net, c1, e1));
                ++word_checks;
            }
            ++splits_checked;
        }
        assert(cyc_sum <= 2 * m);
    }
    std::cout << "[PASS] Suite 1 (Parent-Wire Cut-Rank Formulas & Cyclic Sum <= 2m): "
              << splits_checked << " splits, " << word_checks << " H_W checks\n";
}

void verify_suite_2_grand_affine_identity() {
    std::mt19937 rng(2026112902u);
    int checked = 0;
    for (int trial = 0; trial < 800; ++trial) {
        int m = 4 + static_cast<int>(rng() % 13);
        int n = m + 6;
        int c0 = static_cast<int>(rng() % (2 * m + 1)) - m;
        int c1 = static_cast<int>(rng() % (2 * m + 1)) - m;
        int ts = (pos_mod(c0 - c1, m) == 0) ? static_cast<int>(rng() % 2) : 0;
        int e0 = static_cast<int>(rng() % (4 * m + 1)) - 2 * m;
        int e1 = static_cast<int>(rng() % (4 * m + 1)) - 2 * m;
        int te = (pos_mod(e0 - e1, m) == 0) ? static_cast<int>(rng() % 2) : 0;

        std::vector<int> perm(m);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<int> u = minimum_lift(perm);
        int shifts = static_cast<int>(rng() % 6);
        for (int s = 0; s < shifts; ++s) {
            int x = static_cast<int>(rng() % m), y = static_cast<int>(rng() % m);
            if (x != y) { u[x] += m; u[y] -= m; }
        }
        auto inv_u = invert_periodic_lift(u);
        int lhs = affine_length(u)
                + 3 * packet_cost(inv_u, c0, e0)
                + 3 * packet_cost(inv_u, c1, e1)
                + 9 * std::abs(chi_chamber(m, {e0, e1}, te) - chi_chamber(m, {c0, c1}, ts));

        auto ps_c = packet_starts_2(m, {c0, c1}, ts);
        auto ps_e = packet_starts_2(m, {e0, e1}, te);
        std::vector<int> w_tilde(n, 0);
        int psc[2] = {ps_c.first, ps_c.second}, pse[2] = {ps_e.first, ps_e.second};
        for (int r = 0; r < 2; ++r) {
            for (int j = 0; j < 3; ++j) {
                int sz = psc[r] + j, dz = pse[r] + j;
                w_tilde[pos_mod(sz, n)] = dz - floor_div(sz, n) * n;
            }
        }
        for (int x = 0; x < m; ++x) {
            int sz = f_embed(m, {c0, c1}, x);
            int dz = f_embed(m, {e0, e1}, u[x]);
            w_tilde[pos_mod(sz, n)] = dz - floor_div(sz, n) * n;
        }
        int ell_wt = affine_length(w_tilde);
        assert(lhs == ell_wt);
        std::vector<int> rel_perm(n);
        for (int i = 0; i < n; ++i) rel_perm[i] = pos_mod(w_tilde[i], n);
        assert(ell_wt >= affine_length(minimum_lift(rel_perm)));
        ++checked;
    }
    std::cout << "[PASS] Suite 2 (Grand All-Winding Affine Identity): "
              << checked << " random (including non-minimum) lifts\n";
}

void verify_suite_3_positive_scattered_theorem() {
    std::mt19937 rng(2026112903u);
    int replayed = 0, total_turns = 0;
    for (int k_blocks : {4, 6, 8, 10}) {
        int m = 3 * k_blocks, n = m + 6;
        for (int tr = 0; tr < 8; ++tr) {
            std::vector<int> cuts(5);
            for (int& c : cuts) c = static_cast<int>(rng() % (k_blocks + 1));
            std::sort(cuts.begin(), cuts.end());
            std::array<int, 7> bounds = {0, cuts[0], cuts[1], cuts[2], cuts[3], cuts[4], k_blocks};
            std::array<int, 6> gaps{};
            for (int i = 0; i < 6; ++i) gaps[i] = 3 * (bounds[i + 1] - bounds[i]);
            int a = m / 2 + 3, b = n - a;
            int k_or = -1;
            for (int i = 0; i < 6; ++i) {
                if (gaps[i] + gaps[(i + 1) % 6] <= a - 3 && gaps[(i + 3) % 6] + gaps[(i + 4) % 6] <= b - 3) {
                    k_or = i;
                    break;
                }
            }
            assert(k_or != -1);
            std::array<int, 6> gk{}, zk{};
            for (int j = 0; j < 6; ++j) gk[j] = gaps[(k_or + j) % 6];
            zk[0] = 0;
            for (int j = 0; j < 5; ++j) zk[j + 1] = zk[j] + 1 + gk[j];
            int dL = a - (gk[0] + gk[1]), dR = b - (gk[3] + gk[4]);
            int c0 = 0, c1 = m - gk[5];
            int e0 = 3 - dL, e1 = c1 + (dR - 3);
            int max_blk_disp = std::min(dL - 3, dR - 3) / 3;
            std::vector<int> v(m);
            std::iota(v.begin(), v.end(), 0);
            if (max_blk_disp >= 1 && k_blocks >= 3) {
                for (int ib = 1; ib + 1 < k_blocks; ) {
                    if ((rng() % 10) < 7) {
                        for (int d = 0; d < 3; ++d) {
                            v[3 * ib + d] = 3 * (ib + 1) + d;
                            v[3 * (ib + 1) + d] = 3 * ib + d;
                        }
                        ib += 2;
                    } else ++ib;
                }
            }
            std::vector<int> u_word, v_word;
            std::array<int, 6> gk_chk{};
            divisible_gap_gathers(n, a, b, zk, u_word, v_word, gk_chk);
            int ts = (c1 == m) ? 1 : 0;
            int te = (e0 - e1 == -2 * m) ? 1 : 0;
            std::set<int> zset(zk.begin(), zk.end());
            std::vector<int> live_u, unmarked_y;
            for (int u = 1; u < n; ++u) if (!zset.count(u)) live_u.push_back(u);
            int base_y = zk[2] - a;
            for (int y = base_y + 1; y < base_y + n; ++y)
                if (!zset.count(pos_mod(y - b, n))) unmarked_y.push_back(y);
            std::vector<int> w_parent(n);
            for (int j = 0; j < 3; ++j) w_parent[zk[j]] = zk[j] - a;
            for (int j = 3; j < 6; ++j) w_parent[zk[j]] = zk[j] + b;
            for (int x = 0; x < m; ++x) {
                int qp = floor_div(v[x] - e0, m), rm = pos_mod(v[x] - e0, m);
                w_parent[live_u[x]] = unmarked_y[rm] + qp * n;
            }
            for (int i = 0; i < n; ++i) assert(-a <= w_parent[i] - i && w_parent[i] - i <= b);
            std::vector<int> p_board(n);
            for (int i = 0; i < n; ++i) p_board[i] = pos_mod(w_parent[i], n);

            auto ch_word = perfect_finish(outgoing_counts(v));
            auto mid_word = folded_transport(m, ch_word, {c0, c1}, ts, {e0, e1}, te);
            std::vector<int> parent_word = u_word;
            parent_word.insert(parent_word.end(), mid_word.begin(), mid_word.end());
            auto v_inv = invert_word(v_word);
            parent_word.insert(parent_word.end(), v_inv.begin(), v_inv.end());
            assert(static_cast<int>(parent_word.size()) == static_cast<int>(ch_word.size()) + n - 3);
            auto sorted_b = apply_word(p_board, parent_word);
            for (int i = 0; i < n; ++i) assert(sorted_b[i] == i);
            ++replayed;
            total_turns += static_cast<int>(parent_word.size());
        }
    }
    std::cout << "[PASS] Suite 3 (Positive Scattered Divisible-Gap Theorem): "
              << replayed << " scattered parents sorted at exact |W|+N-3 (" << total_turns << " turns)\n";
}

void verify_suite_4_Bq_and_dual_remedies() {
    for (int q : {1, 2, 3, 4}) {
        int gap = 6 * q, s = gap + 1, n = 6 * s, t = 3 * s, m = 6 * gap;
        std::array<int, 6> z6 = {0, s, 2 * s, 3 * s, 4 * s, 5 * s};
        std::vector<int> w(n, 0);
        for (int r = 0; r < 3; ++r) w[z6[r]] = z6[r] - t;
        for (int r = 3; r < 6; ++r) w[z6[r]] = z6[r] + t;
        for (int r = 0; r < 6; ++r) {
            int base = r * s + 1;
            for (int j = 0; j < gap; j += 6) {
                for (int d = 0; d < 3; ++d) {
                    w[base + j + d] = (base + j + 3 + d) - t;
                    w[base + j + 3 + d] = (base + j + d) + t;
                }
            }
        }
        std::vector<int> p_board(n);
        for (int i = 0; i < n; ++i) p_board[i] = pos_mod(w[i], n);
        assert(minimum_lift(p_board) == w);
        int d2_p = affine_length(w);
        int bn = b_cap(n), bm = b_cap(m);
        assert(d2_p == 324 * q * q + 54 * q + 9);

        for (int k_or = 0; k_or < 6; ++k_or) {
            int rot = z6[k_or];
            std::vector<int> pc(n);
            for (int i = 0; i < n; ++i) pc[i] = pos_mod(p_board[(i + rot) % n] - rot, n);
            std::array<int, 6> zk{};
            for (int j = 0; j < 6; ++j) zk[j] = pos_mod(z6[(k_or + j) % 6] - rot, n);
            std::vector<int> u_w, v_w;
            std::array<int, 6> gk{};
            divisible_gap_gathers(n, t, t, zk, u_w, v_w, gk);
            std::vector<int> id_n(n);
            std::iota(id_n.begin(), id_n.end(), 0);
            auto b_src = apply_word(pc, u_w);
            auto b_dst = apply_word(id_n, v_w);
            std::vector<int> pos_d(n);
            for (int i = 0; i < n; ++i) pos_d[b_dst[i]] = i;
            std::vector<int> rel(n);
            for (int i = 0; i < n; ++i) rel[i] = pos_d[b_src[i]];
            int d2_mid = affine_length(minimum_lift(rel));
            assert(d2_mid == d2_p);
            int lb = static_cast<int>(u_w.size() + v_w.size()) + d2_mid / 3;
            assert(lb == 108 * q * q + 42 * q + 3 && lb == bn + (6 * q - 1) && lb > bn);
        }

        // Remedy A: Same Z_6, middle-mark gather + clean non-inherited child winding:
        std::vector<int> u_mid;
        for (int base_s : {0, 3 * s})
            for (int pos = base_s; pos < base_s + s - 1; pos += 3) u_mid.push_back(pos + 1);
        for (int end_s : {2 * s, 5 * s})
            for (int pos = end_s; pos > end_s - s + 1; pos -= 3) u_mid.push_back(-(pos - 2));
        std::vector<int> id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        auto b_src_m = apply_word(p_board, u_mid);
        auto b_dst_m = apply_word(id_n, u_mid);
        int c0_m = 6 * q, c1_m = 24 * q, e0_m = -12 * q, e1_m = 42 * q;
        std::vector<int> pos_dm(n);
        for (int i = 0; i < n; ++i) pos_dm[b_dst_m[i]] = i;
        std::vector<int> dst_slot(n, -1);
        for (int i = 0; i < m; ++i) dst_slot[b_dst_m[pos_mod(f_embed(m, {e0_m, e1_m}, i), n)]] = i;
        std::vector<int> qp_m(m);
        for (int i = 0; i < m; ++i) qp_m[i] = dst_slot[b_src_m[pos_mod(f_embed(m, {c0_m, c1_m}, i), n)]];
        auto u_clean = minimum_lift(qp_m);
        for (int x = 0; x < m; ++x) {
            while (floor_div(e0_m - 1 - u_clean[x], m) > floor_div(c0_m - 1 - x, m)) u_clean[x] += m;
            while (floor_div(c1_m - 1 - x, m) > floor_div(e1_m - 1 - u_clean[x], m)) u_clean[x] -= m;
        }
        auto ch_w_a = perfect_finish(outgoing_counts(u_clean));
        auto mid_a = folded_transport(m, ch_w_a, {c0_m, c1_m}, 0, {e0_m, e1_m}, 0);
        std::vector<int> word_a = u_mid;
        word_a.insert(word_a.end(), mid_a.begin(), mid_a.end());
        auto um_inv = invert_word(u_mid);
        word_a.insert(word_a.end(), um_inv.begin(), um_inv.end());
        assert(static_cast<int>(word_a.size()) == 108 * q * q + 34 * q + 3 && static_cast<int>(word_a.size()) <= bn);
        assert(apply_word(p_board, word_a) == id_n);

        // Remedy B: Alternate contiguous off-diagonal 6-block {1..6} (exact geodesic d_2/3):
        int rot_b = 1, p_half = m / 2;
        std::vector<int> pc_b(n);
        for (int i = 0; i < n; ++i) pc_b[i] = pos_mod(p_board[(i + rot_b) % n] - rot_b, n);
        std::vector<int> dst_lb(n, -1);
        for (int i = 0; i < m; ++i) dst_lb[pos_mod(f_embed(m, {-p_half, p_half}, i), n)] = i;
        std::vector<int> qp_b(m);
        for (int i = 0; i < m; ++i) qp_b[i] = dst_lb[pc_b[pos_mod(f_embed(m, {0, 0}, i), n)]];
        auto ch_w_b = perfect_finish(outgoing_counts(minimum_lift(qp_b)));
        assert(static_cast<int>(ch_w_b.size()) <= bm);
        auto mid_b = monotone_middle(m, ch_w_b, 0, {-p_half, p_half}, false);
        auto word_b = shift_word(mid_b, rot_b, n);
        assert(static_cast<int>(word_b.size()) == d2_p / 3 && static_cast<int>(word_b.size()) <= bn);
        assert(apply_word(p_board, word_b) == id_n);
    }
    std::cout << "[PASS] Suite 4 (B_q Obstruction q=1..4 & Dual Remedies A/B): "
              << "(1066) >= B_N+6q-1, mid-gather = B_N-(2q+1), geodesic = B_N-(18q+1)\n";
}

void verify_suite_5_Hq_and_P1() {
    // 5A. Smallest witness P_1 (N = 24, m = 18, gaps = (3,3,3,3,3,3), a = b = 12 >= 9):
    int n1 = 24, t1 = 12, s1 = 4;
    std::array<int, 6> z6_1 = {0, 4, 8, 12, 16, 20};
    std::vector<int> w1(n1, 0);
    for (int r = 0; r < 3; ++r) w1[z6_1[r]] = z6_1[r] - t1;
    for (int r = 3; r < 6; ++r) w1[z6_1[r]] = z6_1[r] + t1;
    for (int r = 0; r < 6; ++r) {
        int b3 = r * s1 + 1;
        if (r % 2 == 0) { w1[b3] = b3 - 11; w1[b3 + 1] = b3 - 10; w1[b3 + 2] = b3 + 12; }
        else { w1[b3] = b3 - 10; w1[b3 + 1] = b3 + 12; w1[b3 + 2] = b3 + 13; }
    }
    std::vector<int> p1(n1), id24(n1);
    std::iota(id24.begin(), id24.end(), 0);
    for (int i = 0; i < n1; ++i) p1[i] = pos_mod(w1[i], n1);
    assert(minimum_lift(p1) == w1);
    for (int k_or = 0; k_or < 6; ++k_or) {
        int rot = z6_1[k_or];
        std::vector<int> pc(n1);
        for (int i = 0; i < n1; ++i) pc[i] = pos_mod(p1[(i + rot) % n1] - rot, n1);
        std::array<int, 6> zk{};
        for (int j = 0; j < 6; ++j) zk[j] = pos_mod(z6_1[(k_or + j) % 6] - rot, n1);
        std::vector<int> uw, vw;
        std::array<int, 6> gk{};
        divisible_gap_gathers(n1, t1, t1, zk, uw, vw, gk);
        auto bs = apply_word(pc, uw), bd = apply_word(id24, vw);
        std::vector<int> pos_d(n1), rel(n1);
        for (int i = 0; i < n1; ++i) pos_d[bd[i]] = i;
        for (int i = 0; i < n1; ++i) rel[i] = pos_d[bs[i]];
        int d2_m = affine_length(minimum_lift(rel));
        assert(static_cast<int>(uw.size() + vw.size()) + (d2_m + 2) / 3 == 50 && 50 > b_cap(24));
    }
    std::vector<int> p1_word = {
        4, 7, -13, -12, -19, 17, -14, -16, -22, -23, 2, 1, 24, 21, 20, 18,
        17, 15, 13, 10, 7, 6, 5, 4, 3, 24, 23, 21, 20, 18, 16, 13, 10, 9,
        8, 7, 6, 3, 2, 24, 23, 21, 19, 13, 12, 24, 16, 15
    };
    assert(static_cast<int>(p1_word.size()) == 48 && 48 <= b_cap(24));
    assert(apply_word(p1, p1_word) == id24);

    // 5B. Hybrid family H_q (N = 72q + 6, q = 1, 2, 3):
    const std::vector<int> tile_zero_bridge = {2, -8, 6, 10};
    const std::vector<int> tile_high_bridge = {6, 6, -7, 2, 10};
    const std::vector<int> tile_6pair = {2, 8, -9, 6};

    for (int q : {1, 2, 3}) {
        int gap = 12 * q, s = gap + 1, n = 6 * s, t = 3 * s, m = 6 * gap;
        std::array<int, 6> z6 = {0, s, 2 * s, 3 * s, 4 * s, 5 * s};
        std::vector<int> w(n, 0);
        for (int r = 0; r < 3; ++r) w[z6[r]] = z6[r] - t;
        for (int r = 3; r < 6; ++r) w[z6[r]] = z6[r] + t;
        for (int r = 0; r < 6; ++r) {
            int base = r * s + 1;
            for (int bi = 0; bi < 2 * q; ++bi) {
                bool is_g = (r % 2 == 0) ? (bi < q) : (bi >= q);
                int u0 = base + 6 * bi;
                if (is_g) {
                    for (int d = 0; d < 3; ++d) {
                        w[u0 + d] = (u0 + 3 + d) - t;
                        w[u0 + 3 + d] = (u0 + d) + t;
                    }
                } else {
                    for (int d = 0; d < 6; d += 2) {
                        w[u0 + d] = (u0 + d + 1) - t;
                        w[u0 + d + 1] = (u0 + d) + t;
                    }
                }
            }
        }
        std::vector<int> p_board(n), id_n(n);
        std::iota(id_n.begin(), id_n.end(), 0);
        for (int i = 0; i < n; ++i) p_board[i] = pos_mod(w[i], n);
        assert(minimum_lift(p_board) == w);
        int bn = b_cap(n), bm = b_cap(m);
        int d2_orig = affine_length(w);
        assert(d2_orig == 1296 * q * q + 144 * q + 9);

        // Verify all 20 splits of Z_6 under middle-mark gathers exceed B_N by >= 8q - 1:
        for (int mask = 0; mask < 64; ++mask) {
            if (__builtin_popcount(mask) != 3) continue;
            std::vector<int> s0, s1;
            for (int i = 0; i < 6; ++i) ((mask >> i) & 1 ? s0 : s1).push_back(z6[i]);

            auto gather_mid_3 = [&](const std::vector<int>& pts, int avoid_start, std::vector<int>& out_w) {
                // Find arc not containing avoid_start..avoid_start+2:
                int best_st = -1;
                int x0 = 0, x1 = 0, x2 = 0;
                for (int st = 0; st < 3; ++st) {
                    int a0 = pts[st], b0 = pts[(st + 1) % 3], c0 = pts[(st + 2) % 3];
                    int bu = (b0 > a0) ? b0 : b0 + n;
                    int cu = (c0 > bu) ? c0 : ((c0 + n > bu) ? c0 + n : c0 + 2 * n);
                    bool ok = true;
                    if (avoid_start >= 0) {
                        for (int z = a0; z <= cu; ++z)
                            if (pos_mod(z - avoid_start, n) < 3) { ok = false; break; }
                    }
                    if (ok && (best_st == -1 || cu - a0 < x2 - x0)) {
                        best_st = st; x0 = a0; x1 = bu; x2 = cu;
                    }
                }
                assert(best_st != -1);
                while (x1 - x0 - 1 >= 3) { out_w.push_back(pos_mod(x0, n) + 1); x0 += 3; }
                while (x2 - x1 - 1 >= 3) { out_w.push_back(-(pos_mod(x2 - 3, n) + 1)); x2 -= 3; }
                return pos_mod(x0, n);
            };

            std::vector<int> uw;
            int p0_s = gather_mid_3(s0, -1, uw);
            auto b_mid = apply_word(p_board, uw);
            std::vector<int> s1_after;
            for (int z_orig : s1) {
                int lab = p_board[z_orig];
                int idx = static_cast<int>(std::find(b_mid.begin(), b_mid.end(), lab) - b_mid.begin());
                s1_after.push_back(idx);
            }
            std::sort(s1_after.begin(), s1_after.end());
            gather_mid_3(s1_after, p0_s, uw);

            std::vector<int> s0_t, s1_t;
            for (int z : s0) s0_t.push_back(p_board[z]);
            for (int z : s1) s1_t.push_back(p_board[z]);
            std::sort(s0_t.begin(), s0_t.end());
            std::sort(s1_t.begin(), s1_t.end());
            std::vector<int> vw;
            int p0_d = gather_mid_3(s0_t, -1, vw);
            auto d_mid = apply_word(id_n, vw);
            std::vector<int> s1_t_after;
            for (int lab : s1_t) {
                int idx = static_cast<int>(std::find(d_mid.begin(), d_mid.end(), lab) - d_mid.begin());
                s1_t_after.push_back(idx);
            }
            std::sort(s1_t_after.begin(), s1_t_after.end());
            gather_mid_3(s1_t_after, p0_d, vw);

            auto bs = apply_word(p_board, uw), bd = apply_word(id_n, vw);
            std::vector<int> pos_d(n), rel(n);
            for (int i = 0; i < n; ++i) pos_d[bd[i]] = i;
            for (int i = 0; i < n; ++i) rel[i] = pos_d[bs[i]];
            int d2_m = affine_length(minimum_lift(rel));
            int lb = static_cast<int>(uw.size() + vw.size()) + (d2_m + 2) / 3;
            assert(lb >= 432 * q * q + 80 * q + 3 && lb > bn);
        }

        // Paid by alternate contiguous 6-block {1..6}:
        int rot = 1, p_half = m / 2;
        std::vector<int> pc(n);
        for (int i = 0; i < n; ++i) pc[i] = pos_mod(p_board[(i + rot) % n] - rot, n);
        std::vector<int> dst_slot(n, -1);
        for (int i = 0; i < m; ++i) dst_slot[pos_mod(f_embed(m, {-p_half, p_half}, i), n)] = i;
        std::vector<int> q_alt(m);
        for (int i = 0; i < m; ++i) q_alt[i] = dst_slot[pc[pos_mod(f_embed(m, {0, 0}, i), n)]];
        auto oc_alt = outgoing_counts(minimum_lift(q_alt));
        std::map<int, int> pos_of_orig;
        for (int i = 0; i < m; ++i) pos_of_orig[(rot + 6 + i) % n] = i;

        auto emit_loc = [](int off, const std::vector<int>& lw, std::vector<int>& dst) {
            for (int mv : lw) {
                int st = off + std::abs(mv);
                dst.push_back(mv > 0 ? st : -st);
            }
        };

        std::vector<int> ch_pref;
        for (int odd_r : {1, 3, 5}) {
            int mp = pos_of_orig[z6[odd_r]];
            int rem = q, left_start = mp - 6 * q, right_start = mp + 1;
            while (rem >= 2) {
                emit_loc(left_start, tile_6pair, ch_pref);
                left_start += 12;
                emit_loc(right_start + 6 * (rem - 2), tile_6pair, ch_pref);
                rem -= 2;
            }
            if (rem == 1) {
                emit_loc(mp - 6, oc_alt[mp] == 0 ? tile_zero_bridge : tile_high_bridge, ch_pref);
            }
        }
        auto oc_cur = oc_alt;
        for (int mv : ch_pref) {
            assert(1 <= std::abs(mv) && std::abs(mv) <= m - 3);
            oc_cur = step_code_linear(oc_cur, mv);
        }
        auto fin = perfect_finish(oc_cur);
        std::vector<int> ch_word = ch_pref;
        ch_word.insert(ch_word.end(), fin.begin(), fin.end());
        assert(static_cast<int>(ch_word.size()) <= bm - 1);
        auto mid_w = monotone_middle(m, ch_word, 0, {-p_half, p_half}, false);
        auto parent_w = shift_word(mid_w, rot, n);
        assert(static_cast<int>(parent_w.size()) == 432 * q * q + 60 * q + 3 && static_cast<int>(parent_w.size()) <= bn);
        assert(apply_word(p_board, parent_w) == id_n);
    }
    std::cout << "[PASS] Suite 5 (Smallest Witness P_1 N=24 & Hybrid Family H_q q=1..3): "
              << "P_1=48<=49, H_q all-20-splits >= B_N+8q-1, alt-mark = B_N-(12q+1)\n";
}

void verify_suite_6_general_residue_guards_and_offsets() {
    auto compute_table = [](int g_lead, int g_trail, int d_val) {
        std::array<std::array<int, 3>, 3> out{};
        for (int r1 = 0; r1 < 3; ++r1) {
            for (int r2 = 0; r2 < 3; ++r2) {
                if (r1 == 0 && r2 == 0) {
                    out[0][0] = 2 * std::max(0, 3 - d_val);
                    continue;
                }
                int w_tot = g_lead + (3 + r1 + r2) + g_trail;
                std::vector<int> moves;
                for (int i = 1; i <= w_tot - 3; ++i) { moves.push_back(i); moves.push_back(-i); }

                auto bfs_w = [&](int p0) {
                    std::vector<int> init(w_tot, -1);
                    init[p0] = 0; init[p0 + 1 + r1] = 1; init[p0 + 2 + r1 + r2] = 2;
                    std::vector<int> root(w_tot);
                    std::iota(root.begin(), root.end(), 0);
                    std::map<std::vector<int>, int> dist;
                    dist[root] = 0;
                    std::queue<std::vector<int>> q;
                    q.push(root);
                    std::map<std::pair<int, std::array<int, 3>>, int> res;
                    while (!q.empty()) {
                        auto u = q.front(); q.pop();
                        int d = dist[u];
                        std::vector<int> mp;
                        for (int i = 0; i < w_tot; ++i) if (init[u[i]] != -1) mp.push_back(i);
                        if (mp[2] - mp[0] == 2) {
                            std::pair<int, std::array<int, 3>> key = {
                                mp[0], {init[u[mp[0]]], init[u[mp[1]]], init[u[mp[2]]]}
                            };
                            if (!res.count(key)) res[key] = d;
                        }
                        if (d >= 5) continue;
                        for (int mv : moves) {
                            int s0 = std::abs(mv) - 1;
                            auto v = u;
                            if (mv > 0) { v[s0] = u[s0 + 1]; v[s0 + 1] = u[s0 + 2]; v[s0 + 2] = u[s0 + 3]; v[s0 + 3] = u[s0]; }
                            else { v[s0] = u[s0 + 3]; v[s0 + 1] = u[s0]; v[s0 + 2] = u[s0 + 1]; v[s0 + 3] = u[s0 + 2]; }
                            if (!dist.count(v)) { dist[v] = d + 1; q.push(v); }
                        }
                    }
                    return res;
                };

                auto src_t = bfs_w(g_lead);
                auto dst_t = bfs_w(g_trail);
                int best = 1e9;
                for (const auto& [ks, ls] : src_t) {
                    for (const auto& [kt, lt] : dst_t) {
                        if (ks.second != kt.second) continue;
                        int doff = (ks.first - g_lead) + (g_trail + r1 + r2 - kt.first);
                        int val = ls + lt + doff - (r1 + r2) + 2 * std::max(0, 3 - (d_val + doff));
                        best = std::min(best, val);
                    }
                }
                out[r1][r2] = best;
            }
        }
        return out;
    };

    const int exp0[3][3] = {{0, 2, 2}, {2, 3, 1}, {2, 1, 2}};
    const int exp_t1[3][3] = {{0, 2, 2}, {2, 2, 1}, {2, 1, 2}};
    const int exp_d5[3][3] = {{0, 1, 1}, {1, 2, 1}, {1, 1, 2}};

    auto t0 = compute_table(0, 0, 3);
    auto tt1 = compute_table(0, 1, 3);
    auto td3 = compute_table(1, 2, 3);
    auto td5 = compute_table(1, 2, 5);
    for (int r1 = 0; r1 < 3; ++r1) {
        for (int r2 = 0; r2 < 3; ++r2) {
            assert(t0[r1][r2] == exp0[r1][r2]);
            assert(tt1[r1][r2] == exp_t1[r1][r2]);
            assert(td5[r1][r2] == exp_d5[r1][r2]);
        }
    }
    assert(td3[0][2] == 2 && td3[2][0] == 2);
    std::cout << "[PASS] Suite 6 (General-Residue Local Offset & Guard-Site Accounting): "
              << "0-guard<=3, trail1<=2 at d>=3, guarded<=2 at d>=5\n";
}

}  // namespace

int main() {
    verify_suite_1_parent_wire_ranks();
    verify_suite_2_grand_affine_identity();
    verify_suite_3_positive_scattered_theorem();
    verify_suite_4_Bq_and_dual_remedies();
    verify_suite_5_Hq_and_P1();
    verify_suite_6_general_residue_guards_and_offsets();
    std::cout << "ALL C++17 AGY-17 DIVISIBLE-GAP SELECTION VERIFICATIONS PASSED.\n";
    return 0;
}
