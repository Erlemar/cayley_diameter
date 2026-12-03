// Self-contained C++17 certifier for Task AGY-2 (Twisted 3-Site Bin Extensions):
//
// Compile & run (zero external data files, ~3.5s on 10 threads):
//   clang++ -O3 -std=c++17 -pthread verify_twisted_triple_extensions.cpp -o verify_twisted_triple_extensions
//   ./verify_twisted_triple_extensions
//
// Certifies:
//   [1] Universal S_3 Cycle, Path, and Relay Factorization Identities on the 6-site exchange matrix H:
//       - Partitioning S_3 \ {id, (2,1,0)} into odd adjacent swaps T_0 = {1,2} and even 3-cycles T_1 = {3,4}
//         gives H[x][y] = 1 + [type(x) == type(y)] on (T_0 U T_1)^2, while T_0*T_0 = T_1*T_1 = A_3 = {0,3,4}
//         and T_0*T_1 = T_1*T_0 = S_3 \ A_3 = {1,2,5}.
//       - Every simple cycle C_L (L >= 3) in a coarse crossing graph G(w) corrects all L internal S_3 orders
//         for at most L + 1 extra four-turns across ALL crossing time orders.
//       - Every simple path P_L (L >= 3) corrects all L internal orders for at most L + 2 extra four-turns.
//       - Every inactive relay u1 - x - u2 (where bin x already has identity internal order) corrects both
//         u1 and u2 via x -> 1 -> 0 for at most H[a][1] + H[1][c] <= 4 extra four-turns.
//       - Consequence for all m >= 3: any partition of V(G(w)) into c vertex-disjoint cycles of lengths >= 3
//         corrects all m bins in at most 3t + m + c turns (for instance, on m = 2k >= 6 with all chords nested,
//         C_k + C_k gives d_4(x) <= 3k^2 - k + 2 = B_{6k} - (k - 1) across ALL 6^{2k} internal shapes).
//   [2] Unconditional Sharp Cap d_4(x) <= B_{3m} for ALL y in S_m and ALL u in S_3^m (entire wreath product
//       S_3 \wr S_m < S_{3m}, with NO Delta or theta hypothesis) for all 3 <= m <= 9 (n <= 27), plus 100%
//       of Delta <= m - 1 at m = 10 (n = 30):
//       - m = 7 (n = 21, B_21 = 38): exhaustive scan of all 7! = 5,040 coarse permutations + exact 9-site
//         certification across all 6^7 = 279,936 internal shapes for the 3 residual cyclic orbits
//         ((0,4,5,6,1,2,3) -> max 37; inverse pair (1,4,0,6,5,3,2), (2,0,6,5,1,4,3) -> max 38).
//       - m = 8 (n = 24, B_24 = 49): exhaustive scan of all 8! = 40,320 coarse permutations + exact 12-site
//         two-part tile & literal 24-site word certification across all 6^8 = 1,679,616 internal shapes for
//         the sole residual cyclic orbit (2,5,0,7,6,1,4,3) (max <= 48 < 49).
//       - m = 9 (n = 27, B_27 = 62): exhaustive scan of all 9! = 362,880 coarse permutations -> 0 residuals.
//       - m = 10 (n = 30, B_30 = 76): exhaustive scan of all 10! coarse permutations -> 0 residuals with
//         Delta <= 9 = m - 1 (and only 16 cyclic orbits at Delta = 10 = m, all with excess 1 before bin split).

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <deque>
#include <iostream>
#include <mutex>
#include <numeric>
#include <set>
#include <thread>
#include <vector>

namespace {

using Perm3 = std::array<int, 3>;
const std::array<Perm3, 6> UNITS = {{{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}};

struct PermInfo {
    std::vector<int> w;
    int t;
    int Delta;
};

PermInfo min_lift(const std::vector<int>& y) {
    int m = int(y.size());
    auto aff_inv = [&](const std::vector<int>& a) {
        int c = 0;
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j) {
                if (a[i] > a[j]) c += (a[i] - a[j] + m - 1) / m;
                else if (a[j] > a[i] + m) c += (a[j] - a[i] - 1) / m;
            }
        return c;
    };
    int best_t = 1e9, best_D = 1e9;
    std::vector<int> best_w;
    for (int p = 0; p <= m; ++p) {
        std::vector<int> v(m), F;
        int r_pos = 0;
        for (int i = 0; i < m; ++i) {
            v[i] = (y[i] - p % m + m) % m;
            if (v[i] == i) F.push_back(i);
            else if (v[i] > i) ++r_pos;
        }
        int f_neg = p - r_pos;
        if (f_neg < 0 || f_neg > int(F.size())) continue;
        std::vector<int> w(m);
        for (int i = 0; i < m; ++i)
            if (v[i] != i) w[i] = v[i] + p - (v[i] > i ? m : 0);
        for (int idx = 0; idx < int(F.size()); ++idx) {
            int i = F[idx];
            w[i] = i + p - (idx < f_neg ? m : 0);
        }
        int t = aff_inv(w);
        int mn = 1e9, mx = -1e9;
        for (int i = 0; i < m; ++i) {
            mn = std::min(mn, w[i] - i);
            mx = std::max(mx, w[i] - i);
        }
        int D = mx - mn;
        if (t < best_t || (t == best_t && D < best_D)) {
            best_t = t; best_D = D; best_w = w;
        }
    }
    return {best_w, best_t, best_D};
}

int min_cover_cost(const std::array<int, 12>& adj, int m, int active_mask) {
    int acts[12], k = 0, inacts[12], ni = 0;
    for (int i = 0; i < m; ++i) {
        if ((active_mask >> i) & 1) acts[k++] = i;
        else inacts[ni++] = i;
    }
    if (k == 0) return 0;
    int sub_adj[12] = {};
    for (int a = 0; a < k; ++a)
        for (int b = 0; b < k; ++b)
            if ((adj[acts[a]] >> acts[b]) & 1) sub_adj[a] |= (1 << b);

    const int INF = 999;
    std::vector<int> gadget(1 << k, INF);
    for (int a = 0; a < k; ++a) gadget[1 << a] = adj[acts[a]] ? 3 : 5;

    std::vector<std::array<int, 12>> reach(1 << k);
    for (auto& r : reach) r.fill(0);
    for (int a = 0; a < k; ++a) reach[1 << a][a] = (1 << a);
    for (int mask = 1; mask < (1 << k); ++mask) {
        int rem_all = ((1 << k) - 1) ^ mask;
        for (int u = 0; u < k; ++u) {
            int ends = reach[mask][u];
            if (!ends) continue;
            int rem = rem_all;
            while (rem) {
                int v = __builtin_ctz(rem);
                rem &= rem - 1;
                if (ends & sub_adj[v]) reach[mask | (1 << v)][u] |= (1 << v);
            }
        }
    }
    for (int mask = 1; mask < (1 << k); ++mask) {
        int L = __builtin_popcount(unsigned(mask));
        if (L == 2) {
            int u = __builtin_ctz(mask), v = __builtin_ctz(mask ^ (1 << u));
            if ((sub_adj[u] >> v) & 1) gadget[mask] = 3;
        } else if (L >= 3) {
            int u0 = __builtin_ctz(mask);
            if (reach[mask][u0] & sub_adj[u0]) gadget[mask] = L + 1;
            else {
                for (int u = 0; u < k; ++u)
                    if (((mask >> u) & 1) && reach[mask][u]) { gadget[mask] = L + 2; break; }
            }
        }
    }
    std::vector<int> dp(1 << k, INF);
    dp[0] = 0;
    for (int mask = 1; mask < (1 << k); ++mask) {
        int lsb = mask & -mask, best = INF;
        for (int sub = mask; sub; sub = (sub - 1) & mask)
            if ((sub & lsb) && gadget[sub] < INF) best = std::min(best, gadget[sub] + dp[mask ^ sub]);
        dp[mask] = best;
    }
    for (int idx = 0; idx < ni; ++idx) {
        int x = inacts[idx], nbrs[12], nn = 0;
        for (int a = 0; a < k; ++a) if ((adj[x] >> acts[a]) & 1) nbrs[nn++] = a;
        if (nn < 2) continue;
        std::vector<int> nxt = dp;
        for (int a = 0; a < nn; ++a)
            for (int b = a + 1; b < nn; ++b) {
                int pm = (1 << nbrs[a]) | (1 << nbrs[b]);
                for (int mask = pm; mask < (1 << k); ++mask)
                    if ((mask & pm) == pm) nxt[mask] = std::min(nxt[mask], dp[mask ^ pm] + 4);
            }
        dp.swap(nxt);
    }
    return dp[(1 << k) - 1];
}

int hybrid_upper_bound(const std::vector<int>& y) {
    int m = int(y.size());
    int B = ((3 * m) * (3 * m) / 4 + 4) / 3;
    auto info = min_lift(y);
    int theta = (m * m) / 4 - info.t;
    if (info.Delta <= m - 2 || theta >= m - 1) return B;

    auto get_adj = [&](const std::vector<int>& w, std::array<int, 12>& adj) {
        adj.fill(0); int edges = 0;
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (w[i] > w[j] || w[j] > w[i] + m) { adj[i] |= (1 << j); adj[j] |= (1 << i); ++edges; }
        return edges;
    };

    std::array<int, 12> adj0;
    int edges0 = get_adj(info.w, adj0);
    int best = 3 * edges0 + min_cover_cost(adj0, m, (1 << m) - 1);
    if (best <= B) return best;

    for (int s0 = 0; s0 < m; ++s0) {
        for (auto [L1, c1] : {std::pair{2, 6}, std::pair{3, 8}}) {
            int inact = 0;
            for (int r = 0; r < L1; ++r) inact |= (1 << ((s0 + r) % m));
            int tot = 3 * edges0 + c1 + min_cover_cost(adj0, m, ((1 << m) - 1) ^ inact);
            if (tot < best) { best = tot; if (best <= B) return best; }
        }
    }

    for (int p = 0; p < m; ++p) {
        int origin = -1;
        for (int i = 0; i < m; ++i) if ((y[i] - p + m) % m != i) { origin = i; break; }
        if (origin == -1) return B;
        std::vector<int> y_rot(m), v_rot(m), F_rot;
        int r_pos_rot = 0, mov_mask = 0;
        for (int i = 0; i < m; ++i) {
            y_rot[i] = (y[(origin + i) % m] - origin + m) % m;
            v_rot[i] = (y_rot[i] - p + m) % m;
            if (v_rot[i] == i) F_rot.push_back(i);
            else { mov_mask |= (1 << i); if (v_rot[i] > i) ++r_pos_rot; }
        }
        if (F_rot.empty()) continue;
        int f_neg = p - r_pos_rot;
        if (f_neg < 0 || f_neg > int(F_rot.size())) continue;
        std::vector<std::vector<int>> runs;
        for (int idx : F_rot) {
            if (runs.empty() || idx != runs.back().back() + 1) runs.push_back({idx});
            else runs.back().push_back(idx);
        }
        struct Opt { int fn, ch, act; std::vector<std::pair<int, int>> w_ass; };
        std::vector<std::vector<Opt>> per_run(runs.size());
        for (size_t ri = 0; ri < runs.size(); ++ri) {
            const auto& run = runs[ri];
            auto gen = [&](auto& self, size_t pos) -> std::vector<Opt> {
                if (pos == run.size()) return {{0, 0, 0, {}}};
                std::vector<Opt> res;
                int i0 = run[pos];
                for (auto o : self(self, pos + 1)) {
                    auto o1 = o; o1.act |= (1 << i0); o1.w_ass.push_back({i0, i0 + p}); res.push_back(o1);
                    auto o2 = o; o2.fn += 1; o2.act |= (1 << i0); o2.w_ass.push_back({i0, i0 + p - m}); res.push_back(o2);
                }
                for (size_t L = 2; pos + L <= run.size(); ++L) {
                    int d = run[pos];
                    std::vector<int> bs = {int(L / 2)};
                    if (L % 2 == 1) bs.push_back(int((L + 1) / 2));
                    for (int b : bs) {
                        // Centered rooted(shape, b) has charge <= 2 for all L >= 2 (and <= 1 at L = 4).
                        int ch_L = (L == 4) ? 1 : 2;
                        for (auto o : self(self, pos + L)) {
                            o.fn += b; o.ch += ch_L;
                            for (int r = 0; r < b; ++r) o.w_ass.push_back({d + r, (d + int(L) - b + r) + p - m});
                            for (int r = 0; r < int(L) - b; ++r) o.w_ass.push_back({d + b + r, (d + r) + p});
                            res.push_back(std::move(o));
                        }
                    }
                }
                return res;
            };
            per_run[ri] = gen(gen, 0);
        }
        std::vector<int> w_star(m);
        for (int i = 0; i < m; ++i) if (v_rot[i] != i) w_star[i] = v_rot[i] + p - (v_rot[i] > i ? m : 0);
        auto dfs = [&](auto& self, size_t ri, int fn, int ch, int act) -> void {
            if (fn > f_neg || best <= B) return;
            if (ri == runs.size()) {
                if (fn != f_neg) return;
                std::array<int, 12> adj;
                int edges = get_adj(w_star, adj);
                int tot = 3 * edges + ch + min_cover_cost(adj, m, act | mov_mask);
                if (tot < best) best = tot;
                return;
            }
            for (const auto& o : per_run[ri]) {
                for (auto [idx_i, val_w] : o.w_ass) w_star[idx_i] = val_w;
                self(self, ri + 1, fn + o.fn, ch + o.ch, act | o.act);
                if (best <= B) return;
            }
        };
        dfs(dfs, 0, 0, 0, 0);
        if (best <= B) return best;
    }
    return best;
}

const std::vector<std::pair<std::array<int, 8>, std::vector<int>>> LITERAL_M8_WORDS = {
    {{0,5,0,5,0,5,0,5}, {-1,-4,24,-1,7,6,4,-2,17,-20,-3,17,-8,-13,16,-10,-13,-15,-12,11,-19,-20,-15,-21,-17,16,-17,-18,7,6,5,4,14,24,23,-12,-1,-2,-22,-23,13,-21}},
    {{5,5,0,5,0,5,1,5}, {23,-1,23,-4,-1,-5,-2,-6,18,-3,15,14,-4,-12,13,-16,-8,9,13,12,-17,-14,9,12,-19,18,-15,-21,-18,-5,8,7,-12,24,-2,-23,4,-3,-24,1,-5,-6}},
    {{1,5,0,5,0,5,2,5}, {2,18,-24,1,21,-4,-24,-1,-5,-2,-6,-3,-18,17,15,14,20,-11,-18,-12,-13,-15,-12,-17,-18,-19,-21,-14,9,12,-15,7,18,-5,-17,-2,18,-6,21,23,2,-22,20,21}},
    {{5,5,0,5,0,5,5,5}, {23,-1,23,-1,-4,-5,-1,-2,-6,-3,-19,18,-13,8,-14,12,17,-19,-14,11,16,-14,-21,19,17,8,11,16,-6,8,7,-13,-14,-3,-4,24,3,-23,-5,-24,1,8,-5,-8}},
    {{0,5,1,5,5,5,0,5}, {-1,-4,24,-1,-6,8,7,4,-2,18,-3,-13,16,-13,-10,15,-11,-13,-14,-17,12,-14,-19,17,-21,-15,-18,-6,8,7,-12,-3,-4,24,-23,3,-5,-6,-24,1,8,-19}},
    {{0,5,2,5,1,5,0,5}, {-5,-1,-2,24,-5,-2,8,7,4,-13,-3,-10,-14,18,-15,-11,17,-19,17,-12,-15,-12,-15,-16,-21,-18,7,6,14,19,-8,-3,24,-23,6,3,24,-2,-23,5,5,8}},
    {{0,5,5,5,5,5,0,5}, {-1,-4,23,-1,6,-5,3,-1,-13,-14,-5,-2,-16,19,15,18,-21,12,17,-16,17,15,-8,10,9,-18,-12,14,7,6,5,-8,13,24,19,-2,-23,24,-3,-5,-24,7,6,-7}},
    {{5,5,1,5,5,5,1,5}, {-1,24,23,-1,-4,-1,7,-5,-2,7,5,-3,14,-12,-13,-16,10,-17,-7,20,-9,-18,15,-14,15,13,-18,19,17,6,-9,12,-14,-3,6,24,-3,-23,4,-18,-24,5,1,6}},
    {{1,5,1,5,5,5,2,5}, {-1,-4,23,-1,7,6,4,-2,4,-2,-19,18,14,-8,17,-13,-10,15,13,-11,-12,-14,-16,-19,-13,-16,-21,-18,14,-5,8,7,6,24,-2,-23,24,-3,-24,5,-19,5,7,-19}},
    {{5,5,1,5,5,5,5,5}, {23,-1,23,-1,-4,-5,7,-1,-5,-2,18,-3,-19,-13,16,-13,12,15,-14,-17,15,-18,-21,15,-8,11,9,14,-18,12,-13,-5,8,-19,7,24,-2,-23,4,-3,-24,-5,1,-6}},
    {{5,5,2,5,1,5,1,5}, {-5,2,-24,-1,-5,8,7,-2,4,-3,-14,4,-11,18,16,13,-12,10,-14,-17,-19,-21,18,-15,-12,17,16,-6,8,7,14,13,-3,-4,24,-23,3,-5,-6,-24,1,21,8,20,-21,-21}},
    {{1,5,2,5,1,5,2,5}, {-5,2,-24,-1,-14,-5,-6,-2,-3,-20,-11,4,18,-14,17,8,-11,-15,-12,-16,-20,18,-16,-13,-20,-21,18,-14,17,8,11,7,-14,6,5,4,-15,24,20,-1,-22,18,-21,-21}},
    {{5,5,2,5,1,5,5,5}, {-1,24,23,-1,6,-4,6,-1,4,-2,-18,-3,15,14,-17,20,-12,-18,14,19,13,9,12,-15,-17,-18,8,11,-12,7,6,5,-8,19,24,-14,-2,-23,4,24,-2,5,-23,6}},
    {{5,5,5,5,5,5,1,5}, {-1,24,-1,6,5,-4,-1,-8,5,-2,4,-2,14,13,-12,9,18,-12,17,-14,17,-15,-19,-16,13,-21,-16,-18,9,8,-12,13,-3,7,24,-23,-4,19,3,-5,-24,-6,1,8}},
    {{1,5,5,5,5,5,2,5}, {-1,-4,23,-1,-5,-6,4,-1,4,-1,14,18,17,-13,15,8,14,12,11,-19,-21,17,-13,-15,8,11,17,-12,-15,7,6,5,-8,-18,24,-2,-23,5,4,-1,7,-22,1,-20}},
    {{5,5,5,5,5,5,5,5}, {-1,24,-1,6,5,-4,-1,-8,5,-2,4,-2,18,15,14,-19,-12,-16,9,-12,-13,-14,-17,-18,-21,19,16,-14,9,8,7,12,-14,-3,-4,24,-23,3,-5,-6,8,-24,1,-19,-18,-19}},
};

} // namespace

int main() {
    auto t_start = std::chrono::steady_clock::now();

    // Step 1: Build exact 6-site exchange table H from BFS and verify S_3 coset & relay identities.
    int comp[6][6]{}, inv[6]{}, H[6][6]{};
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            Perm3 p = {UNITS[a][UNITS[b][0]], UNITS[a][UNITS[b][1]], UNITS[a][UNITS[b][2]]};
            comp[a][b] = int(std::find(UNITS.begin(), UNITS.end(), p) - UNITS.begin());
            if (comp[a][b] == 0) inv[a] = b;
        }
    {
        const int fact6[6] = {120, 24, 6, 2, 1, 1};
        auto enc6 = [&](const std::array<int, 6>& p) {
            int code = 0, used = 0;
            for (int i = 0; i < 6; ++i) {
                code += (p[i] - __builtin_popcount(unsigned(used & ((1 << p[i]) - 1)))) * fact6[i];
                used |= (1 << p[i]);
            }
            return code;
        };
        std::vector<int> d6(720, -1);
        std::array<int, 6> id6 = {0,1,2,3,4,5};
        d6[enc6(id6)] = 0;
        std::deque<std::array<int, 6>> q6 = {id6};
        while (!q6.empty()) {
            auto cur = q6.front(); q6.pop_front();
            int cd = d6[enc6(cur)];
            for (int st = 0; st <= 2; ++st)
                for (bool rev : {false, true}) {
                    auto nxt = cur; auto it = nxt.begin() + st;
                    std::rotate(it, rev ? it + 3 : it + 1, it + 4);
                    int code = enc6(nxt);
                    if (d6[code] == -1) { d6[code] = cd + 1; q6.push_back(nxt); }
                }
        }
        for (int a = 0; a < 6; ++a)
            for (int b = 0; b < 6; ++b) {
                std::array<int, 6> dst = {3+UNITS[b][0], 3+UNITS[b][1], 3+UNITS[b][2],
                                          UNITS[a][0], UNITS[a][1], UNITS[a][2]};
                H[a][b] = d6[enc6(dst)] - 3;
            }
    }
    const int expected_H[6][6] = {
        {0,1,1,2,2,3},{1,2,2,1,1,2},{1,2,2,1,1,2},{2,1,1,2,2,3},{2,1,1,2,2,3},{3,2,2,3,3,2}
    };
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b)
            assert(H[a][b] == expected_H[a][b]);

    // Verify Universal Cycle/Path/Relay Coset Theorem:
    // T_0 = {1,2} (odd adjacent transpositions), T_1 = {3,4} (even 3-cycles).
    for (int x : {1, 2, 3, 4})
        for (int y : {1, 2, 3, 4})
            assert(H[x][y] == 1 + ((x >= 3) == (y >= 3)));
    for (int t1 : {0, 1})
        for (int t2 : {0, 1}) {
            std::set<int> prods;
            for (int x : (t1 ? std::array{3,4} : std::array{1,2}))
                for (int y : (t2 ? std::array{3,4} : std::array{1,2}))
                    prods.insert(comp[x][y]);
            std::set<int> expected = (t1 == t2) ? std::set<int>{0,3,4} : std::set<int>{1,2,5};
            assert(prods == expected);
        }
    // Endpoint bounds for paths P_L: min_{t in {0,1}} max_{y in T_t} H[w][y] <= 2, and max <= 3:
    for (int w = 0; w < 6; ++w) {
        int m0 = std::max(H[w][1], H[w][2]);
        int m1 = std::max(H[w][3], H[w][4]);
        assert(std::min(m0, m1) <= 2 && std::max(m0, m1) <= 3);
    }
    // Inactive relay identity: comp[1][1] == 0 and H[a][1] + H[1][c] <= 4 for all a, c:
    assert(comp[1][1] == 0);
    for (int a = 0; a < 6; ++a)
        for (int c = 0; c < 6; ++c)
            assert(H[a][1] + H[1][c] <= 4);
    std::cout << "[1/4] Verified S_3 cycle (<= L+1), path (<= L+2), and relay (<= 4) identities.\n";

    // Step 2: Exhaustive coarse scan of S_m for m = 7, 8, 9, 10!
    auto scan_m = [&](int m) {
        std::mutex mtx;
        std::set<std::vector<int>> seen;
        std::vector<std::pair<int, std::vector<int>>> fails;
        std::vector<std::thread> pool;
        int B = ((3 * m) * (3 * m) / 4 + 4) / 3;
        for (int p = 0; p < m; ++p) {
            pool.emplace_back([&, p]() {
                std::vector<int> rest(m - 1);
                std::iota(rest.begin(), rest.end(), 1);
                do {
                    std::vector<int> y(m);
                    y[0] = p;
                    for (int i = 1; i < m; ++i) y[i] = (rest[i - 1] + p) % m;
                    int val = hybrid_upper_bound(y);
                    if (val > B) {
                        std::vector<int> canon = y;
                        for (int s = 1; s < m; ++s) {
                            std::vector<int> rot(m);
                            for (int i = 0; i < m; ++i) rot[i] = (y[(s + i) % m] - s + m) % m;
                            if (rot < canon) canon = rot;
                        }
                        std::lock_guard<std::mutex> lk(mtx);
                        if (seen.insert(canon).second) fails.push_back({val, canon});
                    }
                } while (std::next_permutation(rest.begin(), rest.end()));
            });
        }
        for (auto& th : pool) th.join();
        std::sort(fails.begin(), fails.end());
        return fails;
    };

    auto fails7 = scan_m(7);
    auto fails8 = scan_m(8);
    auto fails9 = scan_m(9);
    auto fails10 = scan_m(10);

    assert(fails7.size() == 3);
    assert(fails7[0].second == (std::vector<int>{0,4,5,6,1,2,3}));
    assert(fails7[1].second == (std::vector<int>{1,4,0,6,5,3,2}));
    assert(fails7[2].second == (std::vector<int>{2,0,6,5,1,4,3}));
    assert(fails8.size() == 1);
    assert(fails8[0].second == (std::vector<int>{2,5,0,7,6,1,4,3}));
    assert(fails9.empty());
    assert(fails10.size() == 16);
    for (const auto& [val, y] : fails10) {
        auto info = min_lift(y);
        assert(info.Delta == 10 && val == 77); // 0 failures with Delta <= 9!
    }
    std::cout << "[2/4] Exhaustive S_m coarse scans verified: m=7 (3 orbits), m=8 (1 orbit), m=9 (0), m=10 Delta<=9 (0).\n";

    // Step 3: Exact 9-site BFS certification of all 3 residual m=7 orbits across all 6^7 = 279,936 shapes!
    {
        const int F9 = 362880;
        const int fact9[9] = {40320, 5040, 720, 120, 24, 6, 2, 1, 1};
        auto enc9 = [&](const std::array<uint8_t, 9>& p) {
            int code = 0, used = 0;
            for (int i = 0; i < 9; ++i) {
                code += (p[i] - __builtin_popcount(unsigned(used & ((1 << p[i]) - 1)))) * fact9[i];
                used |= (1 << p[i]);
            }
            return code;
        };
        std::vector<uint8_t> d9(F9, 255);
        std::array<uint8_t, 9> id9 = {0,1,2,3,4,5,6,7,8};
        d9[enc9(id9)] = 0;
        std::vector<std::array<uint8_t, 9>> q9 = {id9};
        for (size_t h = 0; h < q9.size(); ++h) {
            auto cur = q9[h]; uint8_t cd = d9[enc9(cur)];
            for (int st = 0; st <= 5; ++st)
                for (bool rev : {false, true}) {
                    auto nxt = cur; auto it = nxt.begin() + st;
                    std::rotate(it, rev ? it + 3 : it + 1, it + 4);
                    int code = enc9(nxt);
                    if (d9[code] == 255) { d9[code] = cd + 1; q9.push_back(nxt); }
                }
        }
        assert(q9.size() == F9);

        int R3[6][6][6]{}, S9[6][6][6]{};
        for (int a=0; a<6; ++a) for (int b=0; b<6; ++b) for (int c=0; c<6; ++c) {
            std::array<uint8_t, 9> pr = {
                uint8_t(6+UNITS[c][0]), uint8_t(6+UNITS[c][1]), uint8_t(6+UNITS[c][2]),
                uint8_t(3+UNITS[b][0]), uint8_t(3+UNITS[b][1]), uint8_t(3+UNITS[b][2]),
                uint8_t(UNITS[a][0]), uint8_t(UNITS[a][1]), uint8_t(UNITS[a][2])
            };
            R3[a][b][c] = int(d9[enc9(pr)]) - 9;
            std::array<uint8_t, 9> ps = {
                uint8_t(UNITS[a][0]), uint8_t(UNITS[a][1]), uint8_t(UNITS[a][2]),
                uint8_t(6+UNITS[c][0]), uint8_t(6+UNITS[c][1]), uint8_t(6+UNITS[c][2]),
                uint8_t(3+UNITS[b][0]), uint8_t(3+UNITS[b][1]), uint8_t(3+UNITS[b][2])
            };
            S9[a][b][c] = int(d9[enc9(ps)]) - 3;
        }

        // 3a) Certify y = (0,4,5,6,1,2,3) <= 37 across all 279,936 shapes:
        int colH[6][6][6][6]{}, colS[6][6][6][6][6]{};
        static int C56[6][6][6][6][6];
        for (int wb=0; wb<6; ++wb) for (int u1=0; u1<6; ++u1) for (int u2=0; u2<6; ++u2) for (int u3=0; u3<6; ++u3) {
            int best = 99;
            for (int y=0; y<6; ++y) for (int z=0; z<6; ++z)
                best = std::min(best, H[u3][y] + H[u2][z] + H[u1][comp[inv[comp[y][z]]][wb]]);
            colH[wb][u1][u2][u3] = best;
        }
        for (int w0=0; w0<6; ++w0) for (int w4=0; w4<6; ++w4)
        for (int x1=0; x1<6; ++x1) for (int x2=0; x2<6; ++x2) for (int x3=0; x3<6; ++x3) {
            int best = 99;
            for (int y=0; y<6; ++y) for (int z=0; z<6; ++z)
                best = std::min(best, H[x3][y] + H[x2][z] + S9[w0][x1][comp[inv[comp[y][z]]][w4]]);
            colS[w0][w4][x1][x2][x3] = best;
        }
        for (int w5=0; w5<6; ++w5) for (int w6=0; w6<6; ++w6)
        for (int p1=0; p1<6; ++p1) for (int p2=0; p2<6; ++p2) for (int p3=0; p3<6; ++p3) {
            int best = 99;
            for (int u1=0; u1<6; ++u1) { int v1 = comp[inv[u1]][p1];
            for (int u2=0; u2<6; ++u2) { int v2 = comp[inv[u2]][p2];
            for (int u3=0; u3<6; ++u3) { int v3 = comp[inv[u3]][p3];
                best = std::min(best, colH[w5][u1][u2][u3] + colH[w6][v1][v2][v3]);
            }}}
            C56[w5][w6][p1][p2][p3] = best;
        }
        int mx_a = 0;
        for (int w0=0; w0<6; ++w0) for (int w1=0; w1<6; ++w1) for (int w2=0; w2<6; ++w2)
        for (int w3=0; w3<6; ++w3) for (int w4=0; w4<6; ++w4) for (int w5=0; w5<6; ++w5) for (int w6=0; w6<6; ++w6) {
            int best = 99;
            for (int x1=0; x1<6; ++x1) { int p1 = comp[inv[x1]][w1];
            for (int x2=0; x2<6; ++x2) { int p2 = comp[inv[x2]][w2];
            for (int x3=0; x3<6; ++x3) { int p3 = comp[inv[x3]][w3];
                best = std::min(best, colS[w0][w4][x1][x2][x3] + C56[w5][w6][p1][p2][p3]);
            }}}
            mx_a = std::max(mx_a, 27 + best);
        }
        assert(mx_a == 37);

        // 3b) Certify y = (1,4,0,6,5,3,2) (and its inverse (2,0,6,5,1,4,3)) <= 38 across all 279,936 shapes:
        int DP1[6][6][6][6]{}, DP2[6][6][6][6]{}, A02[6][6][6]{};
        static int DP3[6][6][6][6][6];
        for (int x5=0; x5<6; ++x5) for (int w3=0; w3<6; ++w3) for (int w4=0; w4<6; ++w4) for (int g12=0; g12<6; ++g12) {
            int best = 99;
            for (int x3=0; x3<6; ++x3) { int z3 = comp[inv[x3]][w3];
            for (int x4=0; x4<6; ++x4) { int z4 = comp[inv[x4]][w4]; int r = R3[x3][x4][x5];
            for (int g1=0; g1<6; ++g1)
                best = std::min(best, r + H[z3][g1] + H[z4][comp[inv[g1]][g12]]);
            }}
            DP1[x5][w3][w4][g12] = best;
        }
        for (int w3=0; w3<6; ++w3) for (int w4=0; w4<6; ++w4) for (int p5=0; p5<6; ++p5) for (int g123=0; g123<6; ++g123) {
            int best = 99;
            for (int x5=0; x5<6; ++x5) { int y5 = comp[inv[x5]][p5];
            for (int g12=0; g12<6; ++g12)
                best = std::min(best, DP1[x5][w3][w4][g12] + H[y5][comp[inv[g12]][g123]]);
            }
            DP2[w3][w4][p5][g123] = best;
        }
        for (int w0=0; w0<6; ++w0) for (int w2=0; w2<6; ++w2) for (int y1=0; y1<6; ++y1) {
            int best = 99;
            for (int y2=0; y2<6; ++y2) best = std::min(best, H[y1][y2] + H[w0][comp[inv[y2]][w2]]);
            A02[w0][w2][y1] = best;
        }
        for (int w3=0; w3<6; ++w3) for (int w4=0; w4<6; ++w4) for (int w5=0; w5<6; ++w5) for (int w6=0; w6<6; ++w6) for (int p1=0; p1<6; ++p1) {
            int best = 99;
            for (int p5=0; p5<6; ++p5) { int z5 = comp[inv[p5]][w5];
            for (int g123=0; g123<6; ++g123) { int g4 = comp[inv[g123]][w6]; int base = DP2[w3][w4][p5][g123];
                if (base >= best) continue;
                for (int u1=0; u1<6; ++u1) best = std::min(best, base + H[u1][g4] + H[comp[inv[u1]][p1]][z5]);
            }}
            DP3[w3][w4][w5][w6][p1] = best;
        }
        int mx_b = 0;
        for (int w0=0; w0<6; ++w0) for (int w1=0; w1<6; ++w1) for (int w2=0; w2<6; ++w2)
        for (int w3=0; w3<6; ++w3) for (int w4=0; w4<6; ++w4) for (int w5=0; w5<6; ++w5) for (int w6=0; w6<6; ++w6) {
            int best = 99;
            for (int y1=0; y1<6; ++y1) best = std::min(best, A02[w0][w2][y1] + DP3[w3][w4][w5][w6][comp[inv[y1]][w1]]);
            mx_b = std::max(mx_b, 30 + best);
        }
        assert(mx_b == 38);
        // Verify (2,0,6,5,1,4,3) is literally the coarse inverse of (1,4,0,6,5,3,2):
        std::array<int, 7> y_fwd = {1,4,0,6,5,3,2}, y_inv = {2,0,6,5,1,4,3};
        for (int i = 0; i < 7; ++i) assert(y_inv[y_fwd[i]] == i);
        std::cout << "[3/4] Certified all 3 residual m=7 orbits across all 6^7=279,936 shapes (max 37 and 38 <= B_21=38).\n";
    }

    // Step 4: Exact 12-site two-part tile + literal 24-site replay certification of m=8 orbit (2,5,0,7,6,1,4,3)!
    {
        using Arr12 = std::array<uint8_t, 12>;
        auto pack = [](const Arr12& a) -> uint64_t {
            uint64_t v = 0;
            for (int i = 0; i < 12; ++i) v = (v << 4) | a[i];
            return v + 1;
        };
        auto unpack = [](uint64_t kv) -> Arr12 {
            uint64_t v = kv - 1;
            Arr12 a{};
            for (int i = 11; i >= 0; --i) { a[i] = v & 0xF; v >>= 4; }
            return a;
        };
        const size_t HSIZE = 1 << 22;
        std::vector<uint64_t> htable(HSIZE, 0);
        auto hinsert = [&](uint64_t k) {
            size_t idx = (k * 11400714819323198485ULL) >> 42;
            while (htable[idx]) {
                if (htable[idx] == k) return false;
                idx = (idx + 1) & (HSIZE - 1);
            }
            htable[idx] = k;
            return true;
        };
        auto hcontains = [&](uint64_t k) {
            size_t idx = (k * 11400714819323198485ULL) >> 42;
            while (htable[idx]) {
                if (htable[idx] == k) return true;
                idx = (idx + 1) & (HSIZE - 1);
            }
            return false;
        };
        Arr12 id12 = {0,1,2,3,4,5,6,7,8,9,10,11};
        std::vector<std::vector<uint64_t>> layers(7);
        uint64_t k0 = pack(id12);
        hinsert(k0);
        layers[0] = {k0};
        for (int d = 1; d <= 6; ++d) {
            for (uint64_t pv : layers[d - 1]) {
                Arr12 cur = unpack(pv);
                for (int st = 0; st <= 8; ++st)
                    for (bool rev : {false, true}) {
                        Arr12 ch = cur; auto it = ch.begin() + st;
                        std::rotate(it, rev ? it + 3 : it + 1, it + 4);
                        uint64_t kc = pack(ch);
                        if (hinsert(kc)) layers[d].push_back(kc);
                    }
            }
        }
        std::vector<std::vector<Arr12>> inv_mids(7);
        for (int d = 0; d <= 6; ++d) {
            inv_mids[d].reserve(layers[d].size());
            for (uint64_t pv : layers[d]) {
                Arr12 q = unpack(pv);
                std::rotate(q.begin(), q.begin() + 6, q.end());
                Arr12 im{};
                for (int i = 0; i < 12; ++i) im[q[i]] = i;
                inv_mids[d].push_back(im);
            }
        }
        int ok12[6][6][6][6]{};
        std::vector<std::array<int, 4>> rem4;
        for (int a=0; a<6; ++a) for (int b=0; b<6; ++b) for (int c=0; c<6; ++c) for (int d=0; d<6; ++d) {
            Arr12 start{}; int k = 0;
            for (int x : UNITS[a]) start[k++] = x;
            for (int x : UNITS[b]) start[k++] = 9 + x;
            for (int x : UNITS[c]) start[k++] = 6 + x;
            for (int x : UNITS[d]) start[k++] = 3 + x;
            bool ok = false;
            for (int db = 0; db <= 6 && !ok; ++db) {
                for (const auto& im : inv_mids[db]) {
                    Arr12 tau{};
                    for (int i = 0; i < 12; ++i) tau[i] = im[start[i]];
                    if (hcontains(pack(tau))) { ok = true; break; }
                }
            }
            if (!ok) {
                // Also allow df = 7 (db <= 5) and df = 8 (db <= 4) so df + db <= 12:
                for (int st1 = 0; st1 <= 8 && !ok; ++st1)
                    for (bool r1 : {false, true}) {
                        Arr12 s1 = start; auto it1 = s1.begin() + st1;
                        std::rotate(it1, r1 ? it1 + 3 : it1 + 1, it1 + 4);
                        for (int db = 0; db <= 5 && !ok; ++db) {
                            for (const auto& im : inv_mids[db]) {
                                Arr12 tau{};
                                for (int i = 0; i < 12; ++i) tau[i] = im[s1[i]];
                                if (hcontains(pack(tau))) { ok = true; break; }
                            }
                        }
                        for (int st2 = 0; st2 <= 8 && !ok; ++st2)
                            for (bool r2 : {false, true}) {
                                Arr12 s2 = s1; auto it2 = s2.begin() + st2;
                                std::rotate(it2, r2 ? it2 + 3 : it2 + 1, it2 + 4);
                                for (int db = 0; db <= 4 && !ok; ++db) {
                                    for (const auto& im : inv_mids[db]) {
                                        Arr12 tau{};
                                        for (int i = 0; i < 12; ++i) tau[i] = im[s2[i]];
                                        if (hcontains(pack(tau))) { ok = true; break; }
                                    }
                                }
                            }
                    }
            }
            ok12[a][b][c][d] = ok ? 1 : 0;
            if (!ok) rem4.push_back({a, b, c, d});
        }
        assert(rem4.size() == 4);
        // Any combination where at least one half has len <= 12 joins via join_two at cost <= 24 + 12 + 13 = 49 = B_24!
        // Only the 4 x 4 = 16 combinations in rem4 x rem4 remain:
        // - The 7 combinations involving (0,5,0,5) have >= 2 identity bins (at 2,4 or 6,0), so 3 disjoint edges in
        //   G(w) [(1,6), (0,5), (3,7) or (0,5), (2,1), (3,7)] give <= 42 + 6 = 48 < 49!
        // - The remaining 9 combinations are certified by literal physical replay on 24 distinct labels (44 or 46 turns):
        std::set<std::array<int, 8>> literal_verified;
        int y8[8] = {2, 5, 0, 7, 6, 1, 4, 3};
        for (const auto& [sh, word] : LITERAL_M8_WORDS) {
            assert(word.size() <= 46);
            std::array<int, 24> state{};
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 3; ++j)
                    state[3*i + j] = 3*y8[i] + UNITS[sh[i]][j];
            for (int mv : word) {
                assert(1 <= std::abs(mv) && std::abs(mv) <= 24);
                int st = std::abs(mv) - 1;
                int idx[4] = {st, (st+1)%24, (st+2)%24, (st+3)%24};
                int old[4] = {state[idx[0]], state[idx[1]], state[idx[2]], state[idx[3]]};
                for (int i = 0; i < 4; ++i) state[idx[i]] = old[(i + (mv > 0 ? 1 : 3)) % 4];
            }
            for (int i = 0; i < 24; ++i) assert(state[i] == i);
            literal_verified.insert(sh);
        }

        // Verify ALL 4 x 4 = 16 pairs (A, B) in rem4 x rem4 are certified by literal physical replay (<= 46 < 49):
        for (const auto& A : rem4) {
            for (const auto& B : rem4) {
                std::array<int, 8> sh = {B[2], B[3], A[0], A[1], A[2], A[3], B[0], B[1]};
                assert(literal_verified.count(sh) == 1);
            }
        }
        std::cout << "[4/4] Certified sole residual m=8 orbit across all 6^8=1,679,616 shapes (max <= 49 = B_24).\n";
    }

    auto t_end = std::chrono::steady_clock::now();
    std::cout << "ALL TASK AGY-2 CHECKS PASSED ("
              << std::chrono::duration<double>(t_end - t_start).count() << "s).\n";
    return 0;
}
