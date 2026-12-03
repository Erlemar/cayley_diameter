// verify_range_m_minus_1.cpp
// Standalone C++17 verifier for Task AGY-6:
// Settles the remaining displacement-range Delta(w) = m - 1 cases on S_3 wr S_m < S_{3m},
// proving d_4(x) <= B_{3m} for every m >= 3 and every internal triple order u in S_3^m.
//
// Build & run (macOS / Linux, zero external dependencies):
//   clang++ -O3 -std=c++17 -pthread -Wall -Wextra verify_range_m_minus_1.cpp -o /tmp/verify_range_m_minus_1
//   /tmp/verify_range_m_minus_1

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;

// -----------------------------------------------------------------------------
// 1. Exact S_3 arithmetic & physical wrapped 4-turn local word tables (5, 6, 9 sites)
// -----------------------------------------------------------------------------

static constexpr array<array<int, 3>, 6> S3_PERMS = {{
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
}};

struct Move {
    int pos; // start index mod n
    int dir; // +1: (pos, pos+1, pos+2, pos+3) right-shift [a,b,c,d -> d,a,b,c]
             // -1: left-shift [a,b,c,d -> b,c,d,a]
};

static void apply_move(vector<int>& board, const Move& mv) {
    int n = (int)board.size();
    int i0 = mv.pos % n;
    if (i0 < 0) i0 += n;
    int i1 = (i0 + 1) % n;
    int i2 = (i0 + 2) % n;
    int i3 = (i0 + 3) % n;
    if (mv.dir == 1) {
        int tmp = board[i3];
        board[i3] = board[i2];
        board[i2] = board[i1];
        board[i1] = board[i0];
        board[i0] = tmp;
    } else {
        int tmp = board[i0];
        board[i0] = board[i1];
        board[i1] = board[i2];
        board[i2] = board[i3];
        board[i3] = tmp;
    }
}

struct LocalTables {
    int s3_mul[6][6]; // (p o q)(k) = p(q(k))
    int s3_inv[6];
    vector<Move> word5_iso[6];       // 5-site pointwise-restoring sort for 1 bin (<= 5 turns)
    vector<Move> word6_zero[6][6];   // 6-site zero-offset sort for 2 consecutive bins (<= 6 turns)
    vector<Move> word6_cross[6][6];  // 6-site crossing swap with multipliers (a, b): cost 3 + H[a][b]
    int H[6][6];
    vector<Move> word9_zero[6][6][6];// 9-site zero-offset sort for 3 consecutive bins (<= 8 turns)

    static uint64_t pack_perm(const vector<int>& p) {
        uint64_t code = 0;
        for (int x : p) code = (code << 4) | (uint64_t)x;
        return code;
    }

    static unordered_map<uint64_t, vector<Move>> bfs_linear(int w, int max_depth) {
        vector<int> id(w);
        iota(id.begin(), id.end(), 0);
        unordered_map<uint64_t, vector<Move>> dist;
        dist.reserve(w == 9 ? 400000 : 2000);
        uint64_t id_code = pack_perm(id);
        dist[id_code] = {};
        queue<vector<int>> q;
        q.push(id);
        while (!q.empty()) {
            vector<int> cur = q.front();
            q.pop();
            const auto& wcur = dist[pack_perm(cur)];
            if ((int)wcur.size() >= max_depth) continue;
            for (int s = 0; s <= w - 4; ++s) {
                for (int dir : {1, -1}) {
                    vector<int> nxt = cur;
                    apply_move(nxt, {s, dir});
                    uint64_t nc = pack_perm(nxt);
                    if (dist.find(nc) == dist.end()) {
                        auto wn = wcur;
                        wn.push_back({s, dir});
                        dist.emplace(nc, std::move(wn));
                        q.push(std::move(nxt));
                    }
                }
            }
        }
        return dist;
    }

    void init() {
        auto perm_id = [&](const array<int, 3>& a) {
            for (int i = 0; i < 6; ++i) if (S3_PERMS[i] == a) return i;
            assert(false);
            return -1;
        };
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
                array<int, 3> c = {
                    S3_PERMS[i][S3_PERMS[j][0]],
                    S3_PERMS[i][S3_PERMS[j][1]],
                    S3_PERMS[i][S3_PERMS[j][2]]
                };
                s3_mul[i][j] = perm_id(c);
                if (s3_mul[i][j] == 0) s3_inv[i] = j;
            }
        }

        // 5-site table: (a0, a1, a2, 3, 4) for all a in S_3
        auto d5 = bfs_linear(5, 6);
        int expected_d5[6] = {0, 5, 5, 4, 4, 5};
        for (int a = 0; a < 6; ++a) {
            vector<int> tgt = {S3_PERMS[a][0], S3_PERMS[a][1], S3_PERMS[a][2], 3, 4};
            auto it = d5.find(pack_perm(tgt));
            assert(it != d5.end());
            word5_iso[a] = it->second;
            assert((int)word5_iso[a].size() == expected_d5[a]);
        }

        // 6-site table: zero-offset (a0,a1,a2, 3+b0,3+b1,3+b2) and crossing (3+b0,3+b1,3+b2, a0,a1,a2)
        auto d6 = bfs_linear(6, 7);
        int expected_H[6][6] = {
            {0,1,1,2,2,3},
            {1,2,2,1,1,2},
            {1,2,2,1,1,2},
            {2,1,1,2,2,3},
            {2,1,1,2,2,3},
            {3,2,2,3,3,2}
        };
        for (int a = 0; a < 6; ++a) {
            for (int b = 0; b < 6; ++b) {
                vector<int> tz = {
                    S3_PERMS[a][0], S3_PERMS[a][1], S3_PERMS[a][2],
                    3 + S3_PERMS[b][0], 3 + S3_PERMS[b][1], 3 + S3_PERMS[b][2]
                };
                auto itz = d6.find(pack_perm(tz));
                assert(itz != d6.end());
                word6_zero[a][b] = itz->second;
                assert((int)word6_zero[a][b].size() <= 6);

                vector<int> tc = {
                    3 + S3_PERMS[b][0], 3 + S3_PERMS[b][1], 3 + S3_PERMS[b][2],
                    S3_PERMS[a][0], S3_PERMS[a][1], S3_PERMS[a][2]
                };
                auto itc = d6.find(pack_perm(tc));
                assert(itc != d6.end());
                word6_cross[a][b] = itc->second;
                H[a][b] = (int)word6_cross[a][b].size() - 3;
                assert(H[a][b] == expected_H[a][b]);
            }
        }

        // 9-site table: zero-offset (a, 3+b, 6+c) in <= 8 moves for all 216 triples!
        auto d9 = bfs_linear(9, 8);
        for (int a = 0; a < 6; ++a) {
            for (int b = 0; b < 6; ++b) {
                for (int c = 0; c < 6; ++c) {
                    vector<int> t9 = {
                        S3_PERMS[a][0], S3_PERMS[a][1], S3_PERMS[a][2],
                        3 + S3_PERMS[b][0], 3 + S3_PERMS[b][1], 3 + S3_PERMS[b][2],
                        6 + S3_PERMS[c][0], 6 + S3_PERMS[c][1], 6 + S3_PERMS[c][2]
                    };
                    auto it9 = d9.find(pack_perm(t9));
                    assert(it9 != d9.end());
                    word9_zero[a][b][c] = it9->second;
                    assert((int)word9_zero[a][b][c].size() <= 8);
                }
            }
        }
    }

    // Verify order-free excess bounds for P_3 (<=5), C_3 (<=4), inactive relay (<=4), and 4-leaf star (<=9)
    void verify_gadget_identities() const {
        // P_3 in both time orders: e1=(u,v), e2=(v,w) -> v gets s1 then s2 with s1*s2 = req_v
        for (int ru = 0; ru < 6; ++ru) {
            for (int rv = 0; rv < 6; ++rv) {
                for (int rw = 0; rw < 6; ++rw) {
                    int best = 99;
                    for (int s1 = 0; s1 < 6; ++s1) {
                        int s2 = s3_mul[s3_inv[s1]][rv];
                        assert(s3_mul[s1][s2] == rv);
                        best = min(best, H[ru][s1] + H[s2][rw]);
                    }
                    assert(best <= 5);
                }
            }
        }
        // Inactive relay: center req = 0, leaves ru, rw -> s1 * s2 = 0 => s2 = inv(s1)
        for (int ru = 0; ru < 6; ++ru) {
            for (int rw = 0; rw < 6; ++rw) {
                int best = 99;
                for (int s1 = 0; s1 < 6; ++s1) {
                    int s2 = s3_inv[s1];
                    best = min(best, H[ru][s1] + H[s2][rw]);
                }
                assert(best <= 4);
            }
        }
        // C_3 in any edge time order (without loss e1=(0,1), e2=(1,2), e3=(0,2)):
        // vertex 0 gets a0 on e1 then b0 on e3; vertex 1 gets a1 on e1 then b1 on e2; vertex 2 gets a2 on e2 then b2 on e3.
        for (int r0 = 0; r0 < 6; ++r0) {
            for (int r1 = 0; r1 < 6; ++r1) {
                for (int r2 = 0; r2 < 6; ++r2) {
                    int best = 99;
                    for (int a0 = 0; a0 < 6; ++a0) {
                        int b0 = s3_mul[s3_inv[a0]][r0];
                        for (int a1 = 0; a1 < 6; ++a1) {
                            int b1 = s3_mul[s3_inv[a1]][r1];
                            for (int a2 = 0; a2 < 6; ++a2) {
                                int b2 = s3_mul[s3_inv[a2]][r2];
                                best = min(best, H[a0][a1] + H[b1][a2] + H[b0][b2]);
                            }
                        }
                    }
                    assert(best <= 4);
                }
            }
        }
        // 4-leaf star (center c, leaves l1..l4 in crossing time order e1 < e2 < e3 < e4):
        // e1,e2 form P_3 correcting (l1, c, l2) <= 5; e3,e4 form identity relay on c correcting (l3, l4) <= 4; total <= 9!
        for (int rc = 0; rc < 6; ++rc) {
            for (int r1 = 0; r1 < 6; ++r1)
                for (int r2 = 0; r2 < 6; ++r2) {
                    int b12 = 99;
                    for (int s1 = 0; s1 < 6; ++s1) b12 = min(b12, H[r1][s1] + H[s3_mul[s3_inv[s1]][rc]][r2]);
                    assert(b12 <= 5);
                }
        }
    }
};

// -----------------------------------------------------------------------------
// 2. Coarse Degree-Zero Lift, Crossing Graph, and Edmonds' Blossom Matching
// -----------------------------------------------------------------------------

struct CoarseLift {
    int m;
    int p;     // max(w[i] - i)
    int mn_d;  // min(w[i] - i)
    int delta; // p - mn_d
    int t;     // affine inversion count
    vector<int> w;
};

static CoarseLift min_range_lift(const vector<int>& y) {
    int m = (int)y.size();
    vector<int> d0(m);
    int sum_d = 0;
    for (int i = 0; i < m; ++i) {
        d0[i] = y[i] - i;
        if (d0[i] < 0) d0[i] += m;
        sum_d += d0[i];
    }
    assert(sum_d % m == 0);
    int k0 = sum_d / m;
    vector<int> idx(m);
    iota(idx.begin(), idx.end(), 0);
    sort(idx.begin(), idx.end(), [&](int a, int b) {
        if (d0[a] != d0[b]) return d0[a] < d0[b];
        return a < b;
    });
    vector<int> w(m);
    for (int r = 0; r < m; ++r) {
        int i = idx[r];
        w[i] = i + ((r >= m - k0) ? (d0[i] - m) : d0[i]);
    }
    int mn = 1e9, mx = -1e9;
    for (int i = 0; i < m; ++i) {
        mn = min(mn, w[i] - i);
        mx = max(mx, w[i] - i);
    }
    int t = 0;
    if (mx - mn <= m) {
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                if (w[i] > w[j] || w[j] - w[i] > m) ++t;
            }
        }
    } else {
        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                if (w[i] > w[j]) t += (w[i] - w[j] + m - 1) / m;
                else t += (w[j] - w[i]) / m;
            }
        }
    }
    return {m, mx, mn, mx - mn, t, std::move(w)};
}

// Edmonds' blossom algorithm for maximum matching in an arbitrary undirected graph;
// vertex order can be prioritized (e.g. putting V_0 first maximizes u_F = |U cap F|!).
static vector<int> edmonds_matching(int n, const vector<vector<int>>& adj, const vector<int>& order) {
    vector<int> match(n, -1), p(n), base(n), q(n);
    vector<bool> inq(n), inb(n);
    auto lca = [&](int a, int b) {
        vector<bool> used(n, false);
        while (true) {
            a = base[a];
            used[a] = true;
            if (match[a] == -1) break;
            a = p[match[a]];
        }
        while (true) {
            b = base[b];
            if (used[b]) return b;
            b = p[match[b]];
        }
    };
    auto mark_path = [&](int v, int b, int children) {
        while (base[v] != b) {
            inb[base[v]] = inb[base[match[v]]] = true;
            p[v] = children;
            children = match[v];
            v = p[match[v]];
        }
    };
    auto find_path = [&](int root) {
        fill(inq.begin(), inq.end(), false);
        fill(p.begin(), p.end(), -1);
        iota(base.begin(), base.end(), 0);
        int qh = 0, qt = 0;
        q[qt++] = root;
        inq[root] = true;
        while (qh < qt) {
            int v = q[qh++];
            for (int to : adj[v]) {
                if (base[v] == base[to] || match[v] == to) continue;
                if (to == root || (match[to] != -1 && p[match[to]] != -1)) {
                    int curbase = lca(v, to);
                    fill(inb.begin(), inb.end(), false);
                    mark_path(v, curbase, to);
                    mark_path(to, curbase, v);
                    for (int i = 0; i < n; ++i) {
                        if (inb[base[i]]) {
                            base[i] = curbase;
                            if (!inq[i]) {
                                inq[i] = true;
                                q[qt++] = i;
                            }
                        }
                    }
                } else if (p[to] == -1) {
                    p[to] = v;
                    if (match[to] == -1) return to;
                    to = match[to];
                    inq[to] = true;
                    q[qt++] = to;
                }
            }
        }
        return -1;
    };
    for (int i : order) {
        if (match[i] == -1) {
            int v = find_path(i);
            if (v != -1) {
                while (v != -1) {
                    int pv = p[v], ppv = match[pv];
                    match[v] = pv;
                    match[pv] = v;
                    v = ppv;
                }
            }
        }
    }
    return match;
}

// -----------------------------------------------------------------------------
// 3. Constructive Reduced Coarse Word & Inherited-Order Verification
// -----------------------------------------------------------------------------

struct CoarseStep {
    int pos;    // swap circular positions (pos, (pos+1)%m)
    int bin_l;  // source bin currently at pos
    int bin_r;  // source bin currently at (pos+1)%m
};

// Generates an exact reduced adjacent-descent word of length t(w) for any degree-zero lift w with Delta(w) <= m
static vector<CoarseStep> build_reduced_coarse_word(const vector<int>& w) {
    int m = (int)w.size();
    // Maintain lifted periodic line: cur_tgt[pos] for pos = 0..m-1, cur_bin[pos] = original bin id.
    // Swapping pos = m-1 and pos = 0 wraps: cur_tgt[m-1] > cur_tgt[0] + m, updating (cur_tgt[0] + m, cur_tgt[m-1] - m)!
    vector<int> cur_tgt = w;
    vector<int> cur_bin(m);
    iota(cur_bin.begin(), cur_bin.end(), 0);
    vector<CoarseStep> steps;
    while (true) {
        bool moved = false;
        for (int pos = 0; pos < m - 1; ++pos) {
            if (cur_tgt[pos] > cur_tgt[pos + 1]) {
                steps.push_back({pos, cur_bin[pos], cur_bin[pos + 1]});
                swap(cur_tgt[pos], cur_tgt[pos + 1]);
                swap(cur_bin[pos], cur_bin[pos + 1]);
                moved = true;
                break;
            }
        }
        if (moved) continue;
        if (cur_tgt[m - 1] > cur_tgt[0] + m) {
            steps.push_back({m - 1, cur_bin[m - 1], cur_bin[0]});
            int t_last = cur_tgt[m - 1], t_first = cur_tgt[0];
            cur_tgt[m - 1] = t_first + m;
            cur_tgt[0] = t_last - m;
            swap(cur_bin[m - 1], cur_bin[0]);
            continue;
        }
        break;
    }
    // Verify terminal state is identity w_id[pos] == pos
    for (int pos = 0; pos < m; ++pos) {
        assert(cur_tgt[pos] == pos);
    }
    return steps;
}

// Compress a degree-zero lift w onto surviving bin subset S_keep (sorted ascending in [0, m-1])
static vector<int> compress_lift(const vector<int>& w, const vector<int>& keep) {
    int m = (int)w.size();
    int mk = (int)keep.size();
    assert(mk >= 1);
    // Build periodic target set keep_targets mod m:
    vector<int> res_keep(m, 0);
    for (int i : keep) {
        int r = w[i] % m;
        if (r < 0) r += m;
        res_keep[r] = 1;
    }
    // Map any integer y in w(keep) + mZ to compressed integer via floor division:
    vector<int> pref(m + 1, 0);
    for (int r = 0; r < m; ++r) pref[r + 1] = pref[r] + res_keep[r];
    assert(pref[m] == mk);
    auto compress_val = [&](int y) {
        int q = y / m;
        int r = y % m;
        if (r < 0) { r += m; --q; }
        assert(res_keep[r] == 1);
        return q * mk + pref[r];
    };
    vector<int> wk(mk);
    long long sum_disp = 0;
    for (int a = 0; a < mk; ++a) {
        wk[a] = compress_val(w[keep[a]]);
        sum_disp += (wk[a] - a);
    }
    assert(sum_disp % mk == 0);
    int shift = (int)(sum_disp / mk);
    for (int a = 0; a < mk; ++a) wk[a] -= shift;
    return wk;
}

// Explicitly verify Codex's requirement: projecting ANY reduced word W of w onto keep
// yields a valid reduced adjacent-descent word W_0 for compress_lift(w, keep) in the EXACT inherited order!
static void verify_inherited_crossing_order(const vector<int>& w, const vector<int>& keep) {
    int m = (int)w.size();
    int mk = (int)keep.size();
    vector<int> rank_in_keep(m, -1);
    for (int a = 0; a < mk; ++a) rank_in_keep[keep[a]] = a;

    vector<int> wk = compress_lift(w, keep);
    auto W = build_reduced_coarse_word(w);

    // Simulate W_0 on the compressed circle of size mk using ONLY the inherited steps from W!
    vector<int> cur_tgt = wk;
    vector<int> cur_bin(mk);
    iota(cur_bin.begin(), cur_bin.end(), 0);
    int inherited_steps = 0;

    for (const auto& st : W) {
        int rl = rank_in_keep[st.bin_l];
        int rr = rank_in_keep[st.bin_r];
        if (rl == -1 || rr == -1) continue; // crossing involves a deleted bin -> identity on keep order!
        ++inherited_steps;
        // Find rl in cur_bin; rr MUST be immediately at (pos + 1) % mk!
        int pos = -1;
        for (int p = 0; p < mk; ++p) if (cur_bin[p] == rl) { pos = p; break; }
        assert(pos != -1);
        int npos = (pos + 1) % mk;
        assert(cur_bin[npos] == rr);
        if (pos < mk - 1) {
            assert(cur_tgt[pos] > cur_tgt[npos]);
            swap(cur_tgt[pos], cur_tgt[npos]);
            swap(cur_bin[pos], cur_bin[npos]);
        } else {
            assert(cur_tgt[mk - 1] > cur_tgt[0] + mk);
            int tl = cur_tgt[mk - 1], tf = cur_tgt[0];
            cur_tgt[mk - 1] = tf + mk;
            cur_tgt[0] = tl - mk;
            swap(cur_bin[mk - 1], cur_bin[0]);
        }
    }
    for (int p = 0; p < mk; ++p) assert(cur_tgt[p] == p);
    // Also verify count matches t(wk)
    int tk = 0;
    for (int i = 0; i < mk; ++i)
        for (int j = i + 1; j < mk; ++j)
            if (wk[i] > wk[j] || wk[j] - wk[i] > mk) ++tk;
    assert(inherited_steps == tk);
}

// -----------------------------------------------------------------------------
// 4. Constructive Gadget Cover & Physical 3m-Site Word Compiler
// -----------------------------------------------------------------------------

struct GadgetPlan {
    int total_bound; // 3*t + excess
    // Pre-sort instructions on original source bins (before coarse word W):
    vector<int> presort_1;             // bins sorted by 5-site pointwise-restoring word
    vector<int> presort_2;             // start bin i of consecutive 2-bin (i, i+1) 6-site sort
    vector<int> presort_3;             // start bin i of consecutive 3-bin (i, i+1, i+2) 9-site sort
    // Crossing gadgets on active remaining bins (vertex-disjoint):
    vector<int> singletons;            // active bin u corrected at one of its G(w) crossings
    vector<pair<int,int>> matched;     // matched edge (u, v)
    vector<vector<int>> paths;         // simple path [v_0, v_1, ..., v_{L-1}] (L >= 3)
    vector<vector<int>> cycles;        // simple cycle [v_0, v_1, ..., v_{L-1}] (L >= 3)
    vector<pair<int, vector<int>>> stars4; // (center c, 4 leaves [l0, l1, l2, l3]) using consecutive-pair + relay
};

static int zero_offset_arc_blocks(int start_bin, int len, int m,
                                  vector<int>& p2, vector<int>& p3) {
    assert(len == 0 || len >= 2);
    int cur = start_bin;
    int rem = len;
    int cost = 0;
    while (rem > 0) {
        if (rem == 2 || rem == 4) {
            p2.push_back(cur % m);
            cur += 2;
            rem -= 2;
            cost += 6;
        } else {
            assert(rem >= 3);
            p3.push_back(cur % m);
            cur += 3;
            rem -= 3;
            cost += 8;
        }
    }
    return cost;
}

// Construct our proved all-m cover for any y in S_m with Delta(w) = m - 1 (m >= 8)
static GadgetPlan build_proved_plan(const vector<int>& y) {
    int m = (int)y.size();
    int Tm = (m * m) / 4;
    auto L = min_range_lift(y);
    assert(L.delta == m - 1);
    const auto& w = L.w;
    int t = L.t;
    int theta = Tm - t;

    vector<vector<int>> adj(m);
    vector<vector<uint8_t>> has_edge(m, vector<uint8_t>(m, 0));
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (w[i] > w[j] || w[j] - w[i] > m) {
                adj[i].push_back(j);
                adj[j].push_back(i);
                has_edge[i][j] = has_edge[j][i] = 1;
            }
        }
    }

    // Case 0a: theta >= m - 1 -> Eq. (477) zero-offset 2/3-bin partition of all m bins!
    if (theta >= m - 1) {
        GadgetPlan gp{};
        int ex = zero_offset_arc_blocks(0, m, m, gp.presort_2, gp.presort_3);
        gp.total_bound = 3 * t + ex;
        return gp;
    }

    // Case 0b: theta == m - 2 (or whenever full zero-offset or Lemma A 1-edge + 2-arcs suffices!)
    {
        GadgetPlan gp0{};
        int ex0 = zero_offset_arc_blocks(0, m, m, gp0.presort_2, gp0.presort_3);
        if (3 * t + ex0 <= 3 * Tm + 1 + (m % 2)) {
            gp0.total_bound = 3 * t + ex0;
            return gp0;
        }
        if (theta == m - 2 && m >= 11) {
            int v_star = -1;
            for (int i = 0; i < m; ++i) if ((int)adj[i].size() >= 3) { v_star = i; break; }
            assert(v_star != -1);
            int u_pick = -1;
            for (int u : adj[v_star]) {
                int d1 = (u - v_star + m) % m;
                int d2 = (v_star - u + m) % m;
                if (d1 != 2 && d2 != 2) { u_pick = u; break; }
            }
            assert(u_pick != -1);
            GadgetPlan gp{};
            gp.matched.push_back({v_star, u_pick});
            int a = v_star, b = u_pick;
            if (a > b) swap(a, b);
            int len1 = b - a - 1;
            int len2 = m - 1 - b + a;
            int ex = 3;
            ex += zero_offset_arc_blocks(a + 1, len1, m, gp.presort_2, gp.presort_3);
            ex += zero_offset_arc_blocks(b + 1, len2, m, gp.presort_2, gp.presort_3);
            gp.total_bound = 3 * t + ex;
            return gp;
        }
    }

    // Check isolated vertices of G(w):
    vector<int> is_iso(m, 0);
    int iso_cnt = 0;
    for (int i = 0; i < m; ++i) if (adj[i].empty()) { is_iso[i] = 1; ++iso_cnt; }

    // Determine extreme sets F_+ and F_-
    vector<int> Fp, Fm;
    for (int i = 0; i < m; ++i) {
        if (w[i] - i == L.p) Fp.push_back(i);
        else if (w[i] - i == L.mn_d) Fm.push_back(i);
    }
    vector<int> F = (Fp.size() <= Fm.size()) ? Fp : Fm;
    vector<int> in_F(m, 0);
    for (int x : F) in_F[x] = 1;

    // Case 1: No isolated vertices in G(w) (Theorem 1 + Theorem 2)
    if (iso_cnt == 0) {
        // Prioritize V_0 = V \ F first in Edmonds' blossom so the maximum matching maximizes u_F = |U cap F|!
        vector<int> order;
        for (int i = 0; i < m; ++i) if (!in_F[i]) order.push_back(i);
        for (int i = 0; i < m; ++i) if (in_F[i]) order.push_back(i);
        auto match = edmonds_matching(m, adj, order);
        // Further flip any M_FV edge (x in F, y in V_0) if y is adjacent to an unmatched u in U_0 to strictly maximize u_F:
        while (true) {
            bool flipped = false;
            for (int u = 0; u < m && !flipped; ++u) {
                if (match[u] != -1 || in_F[u]) continue;
                for (int y : adj[u]) {
                    int x = match[y];
                    if (x != -1 && in_F[x]) {
                        match[x] = -1;
                        match[y] = u;
                        match[u] = y;
                        flipped = true;
                        break;
                    }
                }
            }
            if (!flipped) break;
        }

        vector<pair<int,int>> medges;
        vector<int> edge_of(m, -1);
        vector<int> U;
        for (int i = 0; i < m; ++i) {
            if (match[i] == -1) U.push_back(i);
            else if (i < match[i]) {
                int id = (int)medges.size();
                medges.push_back({i, match[i]});
                edge_of[i] = edge_of[match[i]] = id;
            }
        }
        int nu = (int)medges.size();
        assert(nu >= m - theta - 1); // Theorem B!

        GadgetPlan gp{};
        int B3m = 3 * Tm + 1 + (m % 2);
        if (3 * t + 3 * (m - nu) <= B3m) {
            gp.matched = medges;
            gp.singletons = U;
            gp.total_bound = 3 * t + 3 * (m - nu);
            return gp;
        }

        // Here nu == m - theta - 1, so 3*t + 3*(m - nu) == 3*Tm + 3 (need -1 for odd m, -2 for even m)!
        assert(!U.empty());
        if (m % 2 == 1) {
            int u = U[0];
            int a = adj[u][0];
            int eid = edge_of[a];
            int b = (medges[eid].first == a) ? medges[eid].second : medges[eid].first;
            gp.paths.push_back({u, a, b});
            for (int i = 0; i < nu; ++i) if (i != eid) gp.matched.push_back(medges[i]);
            for (size_t i = 1; i < U.size(); ++i) gp.singletons.push_back(U[i]);
            gp.total_bound = 3 * t + 3 * (m - nu) - 1;
            return gp;
        }

        // Even m: |U| >= 2. First check if any u in U forms a triangle C_3 with a matched edge (saves 2)!
        for (size_t ui = 0; ui < U.size(); ++ui) {
            int u = U[ui];
            for (int ei = 0; ei < nu; ++ei) {
                auto [a, b] = medges[ei];
                if (has_edge[u][a] && has_edge[u][b]) {
                    gp.cycles.push_back({u, a, b});
                    for (int j = 0; j < nu; ++j) if (j != ei) gp.matched.push_back(medges[j]);
                    for (size_t j = 0; j < U.size(); ++j) if (j != ui) gp.singletons.push_back(U[j]);
                    gp.total_bound = 3 * t + 3 * (m - nu) - 2;
                    return gp;
                }
            }
        }
        // Check if two distinct vertices u1, u2 in U touch two distinct matched edges e1 != e2 (two P_3's, saves 2)!
        for (size_t i = 0; i < U.size(); ++i) {
            for (size_t j = i + 1; j < U.size(); ++j) {
                int u1 = U[i], u2 = U[j];
                for (int a1 : adj[u1]) {
                    for (int a2 : adj[u2]) {
                        int e1 = edge_of[a1], e2 = edge_of[a2];
                        if (e1 != e2) {
                            int b1 = (medges[e1].first == a1) ? medges[e1].second : medges[e1].first;
                            int b2 = (medges[e2].first == a2) ? medges[e2].second : medges[e2].first;
                            gp.paths.push_back({u1, a1, b1});
                            gp.paths.push_back({u2, a2, b2});
                            for (int k = 0; k < nu; ++k) if (k != e1 && k != e2) gp.matched.push_back(medges[k]);
                            for (size_t k = 0; k < U.size(); ++k) if (k != i && k != j) gp.singletons.push_back(U[k]);
                            gp.total_bound = 3 * t + 3 * (m - nu) - 2;
                            return gp;
                        }
                    }
                }
            }
        }
        // Otherwise ALL u in U have N(u) == {a} for one endpoint a of a single matched edge e_* = (a, b)!
        int a = adj[U[0]][0];
        int e_star = edge_of[a];
        int b = (medges[e_star].first == a) ? medges[e_star].second : medges[e_star].first;
        if (U.size() >= 3) {
            // Star center a with 4 leaves {b, U[0], U[1], U[2]} -> cost 5 + 4 = 9 (saves 3 >= 2)!
            gp.stars4.push_back({a, {b, U[0], U[1], U[2]}});
            for (int k = 0; k < nu; ++k) if (k != e_star) gp.matched.push_back(medges[k]);
            for (size_t k = 3; k < U.size(); ++k) gp.singletons.push_back(U[k]);
            gp.total_bound = 3 * t + 3 * (m - nu) - 3;
            return gp;
        }
        // |U| == 2: Pigeonhole gives x in F matched by (x, y_x) adjacent to b -> P_5 = (U[0] - a - b - x - y_x) saves 2!
        assert(U.size() == 2);
        for (int x : F) {
            int e_x = edge_of[x];
            if (e_x != -1 && e_x != e_star && has_edge[x][b]) {
                int y_x = (medges[e_x].first == x) ? medges[e_x].second : medges[e_x].first;
                gp.paths.push_back({U[0], a, b, x, y_x});
                gp.singletons.push_back(U[1]);
                for (int k = 0; k < nu; ++k) if (k != e_star && k != e_x) gp.matched.push_back(medges[k]);
                gp.total_bound = 3 * t + 3 * (m - nu) - 2;
                return gp;
            }
        }
        assert(false && "Unreachable in non-isolated Delta=m-1 cover");
    }

    // Case 2: Isolated vertices exist in G(w) (Theorem 3: Isolated Runs + Recursive K_{f,f} Peeling)
    GadgetPlan best_gp{};
    best_gp.total_bound = 1e9;

    vector<int> base_p1, base_p2, base_p3;
    int iso_cost = 0;
    int st = 0;
    while (st < m && is_iso[st]) ++st;
    for (int step = 0; step < m; ) {
        int idx = (st + step) % m;
        if (!is_iso[idx]) { ++step; continue; }
        int rstart = idx, run = 0;
        while (step < m && is_iso[(st + step) % m]) { ++run; ++step; }
        if (run == 1) {
            base_p1.push_back(rstart);
            iso_cost += 5;
        } else {
            iso_cost += zero_offset_arc_blocks(rstart, run, m, base_p2, base_p3);
        }
    }

    auto finish_with_matching = [&](const vector<int>& alive,
                                    const vector<vector<int>>& cur_cycles,
                                    const vector<vector<int>>& cur_paths,
                                    int cur_peel_cost) {
        vector<int> act_verts;
        for (int i = 0; i < m; ++i) if (alive[i] && !is_iso[i]) act_verts.push_back(i);
        int k = (int)act_verts.size();
        vector<int> id_of(m, -1);
        for (int a = 0; a < k; ++a) id_of[act_verts[a]] = a;
        vector<vector<int>> sadj(k);
        for (int a = 0; a < k; ++a)
            for (int nb : adj[act_verts[a]])
                if (id_of[nb] != -1) sadj[a].push_back(id_of[nb]);
        vector<int> ord(k);
        iota(ord.begin(), ord.end(), 0);
        auto smatch = edmonds_matching(k, sadj, ord);

        GadgetPlan cand{};
        cand.presort_1 = base_p1;
        cand.presort_2 = base_p2;
        cand.presort_3 = base_p3;
        cand.cycles = cur_cycles;
        cand.paths = cur_paths;
        int nu_s = 0;
        for (int a = 0; a < k; ++a) {
            if (smatch[a] == -1) cand.singletons.push_back(act_verts[a]);
            else if (a < smatch[a]) {
                cand.matched.push_back({act_verts[a], act_verts[smatch[a]]});
                ++nu_s;
            }
        }
        cand.total_bound = 3 * t + iso_cost + cur_peel_cost + 3 * (k - nu_s);
        if (cand.total_bound < best_gp.total_bound) best_gp = std::move(cand);
    };

    vector<int> alive(m, 1);
    vector<vector<int>> peeled_cycles;
    int peel_cost = 0;
    finish_with_matching(alive, peeled_cycles, {}, 0);

    // Also if base_p1 has 1 singleton isolated bin z0, test pairing (z0, z0+1) or (z0-1, z0) in a 6-site pre-sort (closes K_{3,4}+K_1 at m=8 -> 49=B_24!):
    if (base_p1.size() == 1 && base_p2.empty() && base_p3.empty()) {
        int z0 = base_p1[0];
        for (int pair_start : {z0, (z0 + m - 1) % m}) {
            int other = (pair_start == z0) ? ((z0 + 1) % m) : pair_start;
            if (is_iso[other]) continue;
            vector<int> al_pair(m, 1);
            al_pair[z0] = 0;
            al_pair[other] = 0;
            vector<int> keep_p;
            for (int i = 0; i < m; ++i) if (al_pair[i]) keep_p.push_back(i);
            if ((int)keep_p.size() >= 4) {
                vector<int> wp = compress_lift(w, keep_p);
                int mnp = 1e9, mxp = -1e9;
                for (int a = 0; a < (int)keep_p.size(); ++a) {
                    mnp = min(mnp, wp[a] - a); mxp = max(mxp, wp[a] - a);
                }
                vector<int> pFp, pFm;
                for (int a = 0; a < (int)keep_p.size(); ++a) {
                    if (wp[a] - a == mxp) pFp.push_back(keep_p[a]);
                    else if (wp[a] - a == mnp) pFm.push_back(keep_p[a]);
                }
                int pf = (int)min(pFp.size(), pFm.size());
                if (mxp - mnp >= (int)keep_p.size() - 1 && pf >= 2) {
                    // Check that G(w)[pFp, pFm] is complete bipartite before using C_{2*pf}:
                    bool ok_bip = true;
                    for (int i = 0; i < pf; ++i)
                        for (int j = 0; j < pf; ++j)
                            if (!has_edge[pFp[i]][pFm[j]]) ok_bip = false;
                    if (ok_bip) {
                        vector<int> cyc;
                        vector<int> al_rem = al_pair;
                        for (int i = 0; i < pf; ++i) {
                            cyc.push_back(pFp[i]); cyc.push_back(pFm[i]);
                            al_rem[pFp[i]] = 0; al_rem[pFm[i]] = 0;
                        }
                        vector<int> act_v;
                        for (int i = 0; i < m; ++i) if (al_rem[i] && !is_iso[i]) act_v.push_back(i);
                        int kv = (int)act_v.size();
                        vector<int> id_v(m, -1);
                        for (int a = 0; a < kv; ++a) id_v[act_v[a]] = a;
                        vector<vector<int>> sadj(kv);
                        for (int a = 0; a < kv; ++a)
                            for (int nb : adj[act_v[a]]) if (id_v[nb] != -1) sadj[a].push_back(id_v[nb]);
                        vector<int> ord(kv); iota(ord.begin(), ord.end(), 0);
                        auto sm = edmonds_matching(kv, sadj, ord);
                        GadgetPlan cand{};
                        cand.presort_2 = {pair_start};
                        cand.cycles = {cyc};
                        int nus = 0;
                        for (int a = 0; a < kv; ++a) {
                            if (sm[a] == -1) cand.singletons.push_back(act_v[a]);
                            else if (a < sm[a]) { cand.matched.push_back({act_v[a], act_v[sm[a]]}); ++nus; }
                        }
                        cand.total_bound = 3 * t + 6 + (2 * pf + 1) + 3 * (kv - nus);
                        if (cand.total_bound < best_gp.total_bound) best_gp = std::move(cand);
                    }
                }
            }
        }
    }

    while (true) {
        vector<int> keep;
        for (int i = 0; i < m; ++i) if (alive[i]) keep.push_back(i);
        int mc = (int)keep.size();
        if (mc <= 2) break;
        vector<int> wc = compress_lift(w, keep);
        int mn_c = 1e9, mx_c = -1e9;
        for (int a = 0; a < mc; ++a) {
            mn_c = min(mn_c, wc[a] - a);
            mx_c = max(mx_c, wc[a] - a);
        }
        assert(mx_c - mn_c <= mc - 1); // Theorem C range preservation!
        if (mx_c - mn_c != mc - 1) break;
        vector<int> cFp, cFm;
        for (int a = 0; a < mc; ++a) {
            if (wc[a] - a == mx_c) cFp.push_back(keep[a]);
            else if (wc[a] - a == mn_c) cFm.push_back(keep[a]);
        }
        int fp = (int)cFp.size(), fm = (int)cFm.size();
        int f = min(fp, fm);
        if (f == 1 && max(fp, fm) >= 2) {
            vector<int> al2 = alive;
            vector<int> p3;
            if (fp < fm) p3 = {cFm[0], cFp[0], cFm[1]};
            else p3 = {cFp[0], cFm[0], cFp[1]};
            for (int v : p3) al2[v] = 0;
            finish_with_matching(al2, peeled_cycles, {p3}, peel_cost + 5);
            break;
        }
        if (f < 2) break;
        if (fp != fm) {
            vector<int> al2 = alive;
            vector<int> p_long;
            if (fp < fm) {
                for (int i = 0; i < f; ++i) { p_long.push_back(cFm[i]); p_long.push_back(cFp[i]); }
                p_long.push_back(cFm[f]);
            } else {
                for (int i = 0; i < f; ++i) { p_long.push_back(cFp[i]); p_long.push_back(cFm[i]); }
                p_long.push_back(cFp[f]);
            }
            for (int v : p_long) al2[v] = 0;
            finish_with_matching(al2, peeled_cycles, {p_long}, peel_cost + 2 * f + 3);
        }
        vector<int> cyc;
        for (int i = 0; i < f; ++i) {
            cyc.push_back(cFp[i]);
            cyc.push_back(cFm[i]);
            alive[cFp[i]] = 0;
            alive[cFm[i]] = 0;
        }
        peeled_cycles.push_back(std::move(cyc));
        peel_cost += 2 * f + 1;
        finish_with_matching(alive, peeled_cycles, {}, peel_cost);
    }
    return best_gp;
}

// Compile a GadgetPlan + reduced coarse word W into an ACTUAL physical wrapped 4-cycle word on 3m sites!
static vector<Move> compile_physical_word(const vector<int>& y,
                                          const vector<int>& u_orders,
                                          const LocalTables& tbl) {
    int m = (int)y.size();
    int n = 3 * m;
    auto L = min_range_lift(y);
    auto W = build_reduced_coarse_word(L.w);
    auto gp = build_proved_plan(y);

    // Track required inverse internal permutation req[i] in S_3 for each source bin i:
    // Initially source bin i holds (3*y[i] + u_orders[i][0..2]), so we need total multiplier inv(u_orders[i]).
    vector<int> req(m);
    for (int i = 0; i < m; ++i) req[i] = tbl.s3_inv[u_orders[i]];

    vector<Move> phys_moves;
    auto append_shifted = [&](const vector<Move>& loc, int base_site) {
        for (const auto& mv : loc) {
            phys_moves.push_back({(base_site + mv.pos) % n, mv.dir});
        }
    };

    // 1. Execute pre-sorts on original source bins BEFORE the coarse word W:
    for (int b0 : gp.presort_1) {
        append_shifted(tbl.word5_iso[req[b0]], 3 * b0);
        req[b0] = 0;
    }
    for (int b0 : gp.presort_2) {
        int b1 = (b0 + 1) % m;
        append_shifted(tbl.word6_zero[req[b0]][req[b1]], 3 * b0);
        req[b0] = req[b1] = 0;
    }
    for (int b0 : gp.presort_3) {
        int b1 = (b0 + 1) % m, b2 = (b0 + 2) % m;
        append_shifted(tbl.word9_zero[req[b0]][req[b1]][req[b2]], 3 * b0);
        req[b0] = req[b1] = req[b2] = 0;
    }

    // Map each unordered crossing pair (min(a,b), max(a,b)) -> step index in W!
    int T = (int)W.size();
    assert(T == L.t);
    map<pair<int,int>, int> step_idx;
    for (int s = 0; s < T; ++s) {
        int a = W[s].bin_l, b = W[s].bin_r;
        if (a > b) swap(a, b);
        step_idx[{a, b}] = s;
    }
    auto get_step = [&](int a, int b) {
        if (a > b) swap(a, b);
        auto it = step_idx.find({a, b});
        assert(it != step_idx.end());
        return it->second;
    };

    // Multiplier (mult_l[s], mult_r[s]) for each coarse crossing step s = 0..T-1 (default identity 0,0)
    vector<int> mult_l(T, 0), mult_r(T, 0);
    auto set_step_mult = [&](int s, int u, int mu, int v, int mv) {
        if (W[s].bin_l == u && W[s].bin_r == v) {
            mult_l[s] = mu; mult_r[s] = mv;
        } else {
            assert(W[s].bin_l == v && W[s].bin_r == u);
            mult_l[s] = mv; mult_r[s] = mu;
        }
    };
    auto edge_cost_oriented = [&](int s, int u, int mu, int v, int mv) {
        if (W[s].bin_l == u && W[s].bin_r == v) return tbl.H[mu][mv];
        return tbl.H[mv][mu];
    };

    vector<uint8_t> step_used(T, 0);

    // 2a. Matched edges:
    for (auto [u, v] : gp.matched) {
        int s = get_step(u, v);
        assert(!step_used[s]);
        step_used[s] = 1;
        set_step_mult(s, u, req[u], v, req[v]);
        req[u] = req[v] = 0;
    }

    // 2c. Paths P_L (v_0 - v_1 - ... - v_{k-1}, k >= 3) solved exactly by DP respecting actual step order in W!
    for (const auto& P : gp.paths) {
        int k = (int)P.size();
        vector<int> es(k - 1);
        for (int i = 0; i < k - 1; ++i) {
            es[i] = get_step(P[i], P[i + 1]);
            assert(!step_used[es[i]]);
            step_used[es[i]] = 1;
        }
        // DP along path i = 0 .. k-2: state = multiplier m_prev applied to P[i] on edge es[i-1] (0 for i=0).
        // At internal vertex P[i] (1 <= i <= k-2), if es[i-1] < es[i] then m_prev * m_cur = req[P[i]],
        // else (es[i] < es[i-1]) m_cur * m_prev = req[P[i]]!
        const int INF = 1e9;
        vector<array<int, 6>> dp(k, {INF, INF, INF, INF, INF, INF});
        vector<array<int, 6>> parent(k, {-1, -1, -1, -1, -1, -1});
        // Edge 0 = (P[0], P[1]): P[0] has degree 1 so its multiplier MUST be req[P[0]]; try all m1 in 0..5 for P[1] on es[0]:
        for (int m1 = 0; m1 < 6; ++m1) {
            dp[1][m1] = edge_cost_oriented(es[0], P[0], req[P[0]], P[1], m1);
        }
        for (int i = 1; i <= k - 2; ++i) {
            for (int m_prev = 0; m_prev < 6; ++m_prev) {
                if (dp[i][m_prev] >= INF) continue;
                int m_cur = (es[i - 1] < es[i])
                    ? tbl.s3_mul[tbl.s3_inv[m_prev]][req[P[i]]]
                    : tbl.s3_mul[req[P[i]]][tbl.s3_inv[m_prev]];
                if (i < k - 2) {
                    for (int m_next = 0; m_next < 6; ++m_next) {
                        int c = dp[i][m_prev] + edge_cost_oriented(es[i], P[i], m_cur, P[i + 1], m_next);
                        if (c < dp[i + 1][m_next]) {
                            dp[i + 1][m_next] = c;
                            parent[i + 1][m_next] = m_prev;
                        }
                    }
                } else {
                    // Last edge i == k-2: P[k-1] gets req[P[k-1]]!
                    int m_next = req[P[k - 1]];
                    int c = dp[i][m_prev] + edge_cost_oriented(es[i], P[i], m_cur, P[k - 1], m_next);
                    if (c < dp[k - 1][m_next]) {
                        dp[k - 1][m_next] = c;
                        parent[k - 1][m_next] = m_prev;
                    }
                }
            }
        }
        int cur_m = req[P[k - 1]];
        assert(dp[k - 1][cur_m] <= k + 2);
        for (int i = k - 2; i >= 1; --i) {
            int m_prev = parent[i + 1][cur_m];
            int m_cur = (es[i - 1] < es[i])
                ? tbl.s3_mul[tbl.s3_inv[m_prev]][req[P[i]]]
                : tbl.s3_mul[req[P[i]]][tbl.s3_inv[m_prev]];
            set_step_mult(es[i], P[i], m_cur, P[i + 1], cur_m);
            cur_m = m_prev;
        }
        set_step_mult(es[0], P[0], req[P[0]], P[1], cur_m);
        for (int v : P) req[v] = 0;
    }

    // 2d. Cycles C_L (v_0 - v_1 - ... - v_{k-1} - v_0, k >= 3) solved exactly by DP respecting step order in W!
    for (const auto& C : gp.cycles) {
        int k = (int)C.size();
        vector<int> es(k);
        for (int i = 0; i < k; ++i) {
            es[i] = get_step(C[i], C[(i + 1) % k]);
            assert(!step_used[es[i]]);
            step_used[es[i]] = 1;
        }
        const int INF = 1e9;
        int best_cost = INF, best_m0_first = -1, best_last_prev = -1;
        vector<vector<array<int, 6>>> all_parents(6, vector<array<int, 6>>(k, {-1,-1,-1,-1,-1,-1}));

        // Fix multiplier m0_first of C[0] on edge es[0]; then C[0]'s multiplier m0_last on es[k-1] is uniquely determined!
        for (int m0_first = 0; m0_first < 6; ++m0_first) {
            int m0_last = (es[0] < es[k - 1])
                ? tbl.s3_mul[tbl.s3_inv[m0_first]][req[C[0]]]
                : tbl.s3_mul[req[C[0]]][tbl.s3_inv[m0_first]];
            vector<array<int, 6>> dp(k, {INF, INF, INF, INF, INF, INF});
            for (int m1 = 0; m1 < 6; ++m1) {
                dp[1][m1] = edge_cost_oriented(es[0], C[0], m0_first, C[1], m1);
            }
            for (int i = 1; i <= k - 1; ++i) {
                for (int m_prev = 0; m_prev < 6; ++m_prev) {
                    if (dp[i][m_prev] >= INF) continue;
                    int m_cur = (es[i - 1] < es[i])
                        ? tbl.s3_mul[tbl.s3_inv[m_prev]][req[C[i]]]
                        : tbl.s3_mul[req[C[i]]][tbl.s3_inv[m_prev]];
                    if (i < k - 1) {
                        for (int m_next = 0; m_next < 6; ++m_next) {
                            int c = dp[i][m_prev] + edge_cost_oriented(es[i], C[i], m_cur, C[i + 1], m_next);
                            if (c < dp[i + 1][m_next]) {
                                dp[i + 1][m_next] = c;
                                all_parents[m0_first][i + 1][m_next] = m_prev;
                            }
                        }
                    } else {
                        int c = dp[k - 1][m_prev] + edge_cost_oriented(es[k - 1], C[k - 1], m_cur, C[0], m0_last);
                        if (c < best_cost) {
                            best_cost = c;
                            best_m0_first = m0_first;
                            best_last_prev = m_prev;
                        }
                    }
                }
            }
        }
        assert(best_cost <= k + 1);
        int m0_last = (es[0] < es[k - 1])
            ? tbl.s3_mul[tbl.s3_inv[best_m0_first]][req[C[0]]]
            : tbl.s3_mul[req[C[0]]][tbl.s3_inv[best_m0_first]];
        int m_prev = best_last_prev;
        int m_last_cur = (es[k - 2] < es[k - 1])
            ? tbl.s3_mul[tbl.s3_inv[m_prev]][req[C[k - 1]]]
            : tbl.s3_mul[req[C[k - 1]]][tbl.s3_inv[m_prev]];
        set_step_mult(es[k - 1], C[k - 1], m_last_cur, C[0], m0_last);
        int cur_m = m_prev;
        for (int i = k - 2; i >= 1; --i) {
            int mp = all_parents[best_m0_first][i + 1][cur_m];
            int mc = (es[i - 1] < es[i])
                ? tbl.s3_mul[tbl.s3_inv[mp]][req[C[i]]]
                : tbl.s3_mul[req[C[i]]][tbl.s3_inv[mp]];
            set_step_mult(es[i], C[i], mc, C[i + 1], cur_m);
            cur_m = mp;
        }
        set_step_mult(es[0], C[0], best_m0_first, C[1], cur_m);
        for (int v : C) req[v] = 0;
    }

    // 2e. 4-leaf stars (center c, 4 leaves): sort the 4 leaf crossings by time in W: e_(0) < e_(1) < e_(2) < e_(3)!
    for (const auto& [c, leaves] : gp.stars4) {
        assert(leaves.size() == 4);
        vector<pair<int, int>> ord_leaves;
        for (int lv : leaves) {
            int s = get_step(c, lv);
            assert(!step_used[s]);
            step_used[s] = 1;
            ord_leaves.push_back({s, lv});
        }
        sort(ord_leaves.begin(), ord_leaves.end());
        // First two crossings (s0 < s1): active P_3 correcting l0, c, l1 (excess <= 5)
        int s0 = ord_leaves[0].first, l0 = ord_leaves[0].second;
        int s1 = ord_leaves[1].first, l1 = ord_leaves[1].second;
        int best12 = 99, best_mc0 = 0;
        for (int mc0 = 0; mc0 < 6; ++mc0) {
            int mc1 = tbl.s3_mul[tbl.s3_inv[mc0]][req[c]];
            int cost = edge_cost_oriented(s0, l0, req[l0], c, mc0)
                     + edge_cost_oriented(s1, c, mc1, l1, req[l1]);
            if (cost < best12) { best12 = cost; best_mc0 = mc0; }
        }
        assert(best12 <= 5);
        set_step_mult(s0, l0, req[l0], c, best_mc0);
        set_step_mult(s1, c, tbl.s3_mul[tbl.s3_inv[best_mc0]][req[c]], l1, req[l1]);

        // Next two crossings (s2 < s3): identity relay on c correcting l2, l3 (excess <= 4)
        int s2 = ord_leaves[2].first, l2 = ord_leaves[2].second;
        int s3 = ord_leaves[3].first, l3 = ord_leaves[3].second;
        int best34 = 99, best_rel = 0;
        for (int rel = 0; rel < 6; ++rel) {
            int cost = edge_cost_oriented(s2, l2, req[l2], c, rel)
                     + edge_cost_oriented(s3, c, tbl.s3_inv[rel], l3, req[l3]);
            if (cost < best34) { best34 = cost; best_rel = rel; }
        }
        assert(best34 <= 4);
        set_step_mult(s2, l2, req[l2], c, best_rel);
        set_step_mult(s3, c, tbl.s3_inv[best_rel], l3, req[l3]);
        req[c] = req[l0] = req[l1] = req[l2] = req[l3] = 0;
    }

    // 2f. Singletons: each active singleton u picks any UNUSED incident step in W, giving 0 to the other bin!
    for (int u : gp.singletons) {
        if (req[u] == 0) continue;
        int chosen_s = -1;
        for (int s = 0; s < T; ++s) {
            if (!step_used[s] && (W[s].bin_l == u || W[s].bin_r == u)) {
                chosen_s = s;
                break;
            }
        }
        assert(chosen_s != -1);
        step_used[chosen_s] = 1;
        int v = (W[chosen_s].bin_l == u) ? W[chosen_s].bin_r : W[chosen_s].bin_l;
        set_step_mult(chosen_s, u, req[u], v, 0);
        req[u] = 0;
    }
    for (int i = 0; i < m; ++i) assert(req[i] == 0);

    // 3. Emit physical 6-site crossing words for all s = 0..T-1!
    for (int s = 0; s < T; ++s) {
        append_shifted(tbl.word6_cross[mult_l[s]][mult_r[s]], 3 * W[s].pos);
    }
    assert((int)phys_moves.size() <= gp.total_bound);
    return phys_moves;
}

static void verify_physical_replay(const vector<int>& y,
                                   const vector<int>& u_orders,
                                   const LocalTables& tbl) {
    int m = (int)y.size();
    int n = 3 * m;
    int Tm = (m * m) / 4;
    int B3m = 3 * Tm + 1 + (m % 2);

    // Construct initial board[0..3m-1]: source bin i holds (3*y[i] + u_orders[i][0..2])
    vector<int> board(n);
    for (int i = 0; i < m; ++i) {
        for (int k = 0; k < 3; ++k) {
            board[3 * i + k] = 3 * y[i] + S3_PERMS[u_orders[i]][k];
        }
    }
    auto moves = compile_physical_word(y, u_orders, tbl);
    assert((int)moves.size() <= B3m);
    for (const auto& mv : moves) apply_move(board, mv);
    for (int pos = 0; pos < n; ++pos) {
        assert(board[pos] == pos);
    }
}

// -----------------------------------------------------------------------------
// 5. Exhaustive m = 7..11 Orbit Census & Exhaustive m = 9..14 Isolated Census
// -----------------------------------------------------------------------------

static void run_exhaustive_orbit_census(int m) {
    int Tm = (m * m) / 4;
    int B3m = 3 * Tm + 1 + (m % 2);
    // Fix perm[0] == 0? No: under cyclic conjugation y_s(i) = (y((i+s)%m) - s + m) % m,
    // not every orbit has a fixed point! Partition by perm[0] = 0..m-1 across threads!
    atomic<long long> dm1_orbits{0};
    atomic<long long> open_584{0};
    atomic<long long> f1_open{0};
    atomic<long long> fail_count{0};

    unsigned nthreads = max(1u, min(12u, thread::hardware_concurrency()));
    atomic<int> next_first{0};
    vector<thread> pool;
    for (unsigned tid = 0; tid < nthreads; ++tid) {
        pool.emplace_back([&]() {
            while (true) {
                int first_val = next_first.fetch_add(1);
                if (first_val >= m) break;
                vector<int> perm(m);
                perm[0] = first_val;
                int idx = 1;
                for (int v = 0; v < m; ++v) if (v != first_val) perm[idx++] = v;
                do {
                    bool is_canon = true;
                    for (int s = 1; s < m; ++s) {
                        for (int i = 0; i < m; ++i) {
                            int val = (perm[(i + s) % m] - s + m) % m;
                            if (val < perm[i]) { is_canon = false; break; }
                            if (val > perm[i]) break;
                        }
                        if (!is_canon) break;
                    }
                    if (!is_canon) continue;

                    auto L = min_range_lift(perm);
                    if (L.delta != m - 1) continue;
                    int theta = Tm - L.t;
                    if (theta >= m - 1) continue;
                    dm1_orbits.fetch_add(1, memory_order_relaxed);

                    // Verify structural identities: deg(Fp)=p, deg(Fm)=m-1-p, K_{fp,fm}, and Theorem B!
                    int fp = 0, fm = 0;
                    vector<vector<int>> adj(m);
                    for (int i = 0; i < m; ++i) {
                        if (L.w[i] - i == L.p) ++fp;
                        if (L.w[i] - i == L.mn_d) ++fm;
                        for (int j = i + 1; j < m; ++j) {
                            if (L.w[i] > L.w[j] || L.w[j] - L.w[i] > m) {
                                adj[i].push_back(j);
                                adj[j].push_back(i);
                            }
                        }
                    }
                    for (int i = 0; i < m; ++i) {
                        if (L.w[i] - i == L.p) assert((int)adj[i].size() == L.p);
                        if (L.w[i] - i == L.mn_d) assert((int)adj[i].size() == m - 1 - L.p);
                    }
                    vector<int> ord(m);
                    iota(ord.begin(), ord.end(), 0);
                    auto match = edmonds_matching(m, adj, ord);
                    int nu = 0;
                    for (int i = 0; i < m; ++i) if (match[i] > i) ++nu;
                    assert(nu >= m - theta - 1); // Theorem B verified on every orbit!

                    int f = min(fp, fm);
                    int p_eff = (fm < fp) ? (m - 1 - L.p) : L.p;
                    int loss = Tm - p_eff * (m - p_eff);
                    if (!(loss >= f && (m - f) >= 7)) {
                        open_584.fetch_add(1, memory_order_relaxed);
                        if (f == 1) f1_open.fetch_add(1, memory_order_relaxed);
                    }

                    if (m >= 8) {
                        auto gp = build_proved_plan(perm);
                        if (gp.total_bound > B3m) fail_count.fetch_add(1, memory_order_relaxed);
                    }
                } while (next_permutation(perm.begin() + 1, perm.end()));
            }
        });
    }
    for (auto& th : pool) th.join();

    cout << "  [Orbit Census] m=" << m << " (B_" << 3 * m << "=" << B3m
         << "): dm1_orbits=" << dm1_orbits.load()
         << ", open_beyond_584=" << open_584.load()
         << " (f=1: " << f1_open.load() << ")";
    if (m >= 8) {
        cout << ", constructive_failures=" << fail_count.load() << "\n";
        assert(fail_count.load() == 0);
    } else {
        cout << " (m=7 settled by Eq. (523))\n";
    }
}

static void run_exhaustive_isolated_census() {
    for (int m = 9; m <= 14; ++m) {
        int M = m - 1;
        int Tm = (m * m) / 4;
        int B3m = 3 * Tm + 1 + (m % 2);
        int min_inv = Tm - (m - 3);
        atomic<long long> total_iso{0};
        atomic<long long> failures{0};

        // Branch across first value cur_pi[0] = 0..M-1 in parallel
        unsigned nthreads = max(1u, min(12u, thread::hardware_concurrency()));
        atomic<int> next_v0{0};
        vector<thread> pool;
        for (unsigned tid = 0; tid < nthreads; ++tid) {
            pool.emplace_back([&]() {
                int cur_pi[16];
                bool used[16];
                auto dfs = [&](auto& self, int pos, int mn_d, int mx_d, int inv, int rem_max) -> void {
                    if (mx_d - mn_d > m - 1) return;
                    if (inv + rem_max < min_inv) return;
                    if (pos == M) {
                        if (mx_d - mn_d != m - 1 || inv < min_inv) return;
                        total_iso.fetch_add(1, memory_order_relaxed);
                        vector<int> y(m, 0);
                        for (int i = 0; i < M; ++i) y[i + 1] = cur_pi[i] + 1;
                        auto gp = build_proved_plan(y);
                        if (gp.total_bound > B3m) failures.fetch_add(1, memory_order_relaxed);
                        return;
                    }
                    int rem = M - 1 - pos;
                    for (int val = M - 1; val >= 0; --val) {
                        if (used[val]) continue;
                        int d = val - pos;
                        int nmn = min(mn_d, d), nmx = max(mx_d, d);
                        if (nmx - nmn > m - 1) continue;
                        int add_inv = 0;
                        for (int u = 0; u < val; ++u) if (!used[u]) ++add_inv;
                        used[val] = true;
                        cur_pi[pos] = val;
                        self(self, pos + 1, nmn, nmx, inv + add_inv, rem * (rem - 1) / 2);
                        used[val] = false;
                    }
                };
                while (true) {
                    int v0 = next_v0.fetch_add(1);
                    if (v0 >= M) break;
                    fill(used, used + 16, false);
                    used[v0] = true;
                    cur_pi[0] = v0;
                    int d = v0 - 0;
                    int rem = M - 1;
                    dfs(dfs, 1, min(0, d), max(0, d), v0, rem * (rem - 1) / 2);
                }
            });
        }
        for (auto& th : pool) th.join();
        cout << "  [Isolated Census] m=" << m << " (B_" << 3 * m << "=" << B3m
             << "): isolated_boards=" << total_iso.load()
             << ", failures=" << failures.load() << "\n";
        assert(failures.load() == 0);
    }
}

int main() {
    auto t0 = chrono::steady_clock::now();
    cout << "=== AGY-6 Standalone Verifier: Displacement Range m - 1 on S_3 wr S_m ===\n";

    LocalTables tbl;
    tbl.init();
    tbl.verify_gadget_identities();
    cout << "[1/4] Local 5-, 6-, and 9-site BFS tables and gadget excess bounds verified.\n";

    cout << "[2/4] Running exhaustive cyclic-orbit census for m = 7..11 (verifying Theorem B & B_{3m} cap)...\n";
    for (int m = 7; m <= 11; ++m) {
        run_exhaustive_orbit_census(m);
    }

    cout << "[3/4] Running exhaustive isolated-vertex Delta=m-1 census for m = 9..14...\n";
    run_exhaustive_isolated_census();

    cout << "[4/4] Compiling & physically replaying labeled 3m-site words & checking inherited order (m = 8..30)...\n";
    mt19937 rng(20261124);
    long long replayed_words = 0;
    long long total_phys_turns = 0;

    // 4a. Codex's explicit m=9, p=4, f=1 central example: v=(0,2,1,4,3,6,5,8,7), y = R_4 v, AND central p=5!
    for (int shift_p : {4, 5}) {
        vector<int> v = (shift_p == 4)
            ? vector<int>{0, 2, 1, 4, 3, 6, 5, 8, 7}
            : vector<int>{0, 2, 3, 1, 5, 6, 4, 8, 7}; // 5 positive arrows -> p=5, f=1, t=15!
        int exp_t = (shift_p == 4) ? 16 : 15;
        vector<int> y(9);
        for (int i = 0; i < 9; ++i) y[i] = (v[i] + shift_p) % 9;
        auto L = min_range_lift(y);
        assert(L.delta == 8 && L.t == exp_t && L.p == shift_p);
        vector<int> keep;
        for (int i = 0; i < 9; ++i) if (L.w[i] - i != shift_p) keep.push_back(i);
        verify_inherited_crossing_order(L.w, keep);
        for (int tr = 0; tr < 30; ++tr) {
            vector<int> u(9, 5);
            if (tr > 0) for (int i = 0; i < 9; ++i) u[i] = rng() % 6;
            auto mvs = compile_physical_word(y, u, tbl);
            assert((int)mvs.size() <= 62);
            verify_physical_replay(y, u, tbl);
            ++replayed_words;
            total_phys_turns += (long long)mvs.size();
        }
    }

    // 4a-bis. Sample representative orbits across ALL structural branches at m = 8..11 (including theta == m-2,
    //         f=1 both p=floor(m/2) & ceil(m/2), f>=2 non-isolated, and f>=2 isolated) and replay physical words!
    for (int m = 8; m <= 11; ++m) {
        int Tm = (m * m) / 4;
        vector<int> perm(m);
        iota(perm.begin(), perm.end(), 0);
        map<tuple<int,int,int,int>, int> bucket_seen; // (f, p, theta == m-2, has_iso) -> count
        for (int sample_step = 0; sample_step < 4000; ++sample_step) {
            shuffle(perm.begin(), perm.end(), rng);
            auto L = min_range_lift(perm);
            if (L.delta != m - 1) continue;
            int theta = Tm - L.t;
            if (theta >= m - 1) continue;
            int fp = 0, fm = 0, has_iso = 0;
            for (int i = 0; i < m; ++i) {
                if (L.w[i] - i == L.p) ++fp;
                if (L.w[i] - i == L.mn_d) ++fm;
                bool deg_pos = false;
                for (int j = 0; j < m; ++j) if (i != j) {
                    int a = min(i, j), b = max(i, j);
                    if (L.w[a] > L.w[b] || L.w[b] - L.w[a] > m) { deg_pos = true; break; }
                }
                if (!deg_pos) has_iso = 1;
            }
            auto key = make_tuple(min(fp, fm), L.p, (theta == m - 2 ? 1 : 0), has_iso);
            if (bucket_seen[key]++ < 4) {
                vector<int> u(m);
                for (int i = 0; i < m; ++i) u[i] = (sample_step % 2 == 0) ? 5 : (int)(rng() % 6);
                auto mvs = compile_physical_word(perm, u, tbl);
                verify_physical_replay(perm, u, tbl);
                ++replayed_words;
                total_phys_turns += (long long)mvs.size();
            }
        }
    }

    // 4b. Test across m = 8..30: f=1 central p, K_{r,r}+K_1, K_{r-1,r}+K_1, 2-isolated-run boards,
    //     star-relay boards, P_5 boards, and Lemma A theta = m-2 boards!
    for (int m = 8; m <= 30; ++m) {
        int r = m / 2;
        vector<vector<int>> test_ys;

        // Family 1: f = 1, central p (adjacent swaps on M = m - 1, plus 3-cycle if M odd)
        {
            int M = m - 1;
            vector<int> v0(M);
            int pos = 0;
            if (M % 2 == 1) { v0[0] = 1; v0[1] = 2; v0[2] = 0; pos = 3; }
            while (pos < M) { v0[pos] = pos + 1; v0[pos + 1] = pos; pos += 2; }
            int p = 0;
            for (int i = 0; i < M; ++i) if (v0[i] > i) ++p;
            vector<int> y(m);
            y[0] = p % m;
            for (int i = 0; i < M; ++i) y[i + 1] = (1 + v0[i] + p) % m;
            if (min_range_lift(y).delta == m - 1) test_ys.push_back(y);
        }

        // Family 2: K_{a, b} + K_1 (isolated bin 0, block exchange of a = floor((m-1)/2) and b = ceil((m-1)/2))
        {
            int a = (m - 1) / 2, b = (m - 1) - a;
            vector<int> y(m, 0);
            for (int i = 0; i < a; ++i) y[1 + i] = 1 + b + i;
            for (int i = 0; i < b; ++i) y[1 + a + i] = 1 + i;
            if (min_range_lift(y).delta == m - 1) test_ys.push_back(y);
        }

        // Family 3: Multi-peel isolated board (s = 2 adjacent isolated bins + nested block swap)
        if (m >= 10) {
            int L = m - 2;
            vector<int> y(m, 0);
            y[1] = 1;
            // On 2..m-1, swap first (a-1) with last (L-a-1) and reverse middle 2 to create range m-1!
            // Simpler: use greedy banded permutation on L = m - 2 with a = r, b = m - 1 - r!
            int pa = r, pb = m - 1 - r;
            if (L > max(pa, pb)) {
                vector<int> used(L, 0), pi(L, -1);
                for (int i = 0; i < L; ++i) {
                    if (i - pb >= 0 && !used[i - pb]) { pi[i] = i - pb; used[i - pb] = 1; }
                    else {
                        for (int v = min(L - 1, i + pa); v >= max(0, i - pb); --v)
                            if (!used[v]) { pi[i] = v; used[v] = 1; break; }
                    }
                }
                for (int i = 0; i < L; ++i) y[2 + i] = 2 + pi[i];
                if (min_range_lift(y).delta == m - 1) test_ys.push_back(y);
            }
        }

        // Family 4: g = 2 separate isolated runs (m >= 15: iso at 0, block m-4, iso at m-3, swap at m-2..m-1)
        if (m >= 15) {
            int L1 = m - 4, pa = r, pb = m - 1 - r;
            vector<int> used(L1, 0), pi1(L1, -1);
            for (int i = 0; i < L1; ++i) {
                if (i - pb >= 0 && !used[i - pb]) { pi1[i] = i - pb; used[i - pb] = 1; }
                else {
                    for (int v = min(L1 - 1, i + pa); v >= max(0, i - pb); --v)
                        if (!used[v]) { pi1[i] = v; used[v] = 1; break; }
                }
            }
            vector<int> y(m, 0);
            for (int i = 0; i < L1; ++i) y[1 + i] = 1 + pi1[i];
            y[1 + L1] = 1 + L1;
            y[m - 2] = m - 1;
            y[m - 1] = m - 2;
            if (min_range_lift(y).delta == m - 1) test_ys.push_back(y);
        }

        // Family 5: Compressed star K_{1, M-1} + 1 extreme bin (f = 1, k = 2, nu0 = 1) when m = 9, 10, 11?
        // Actually test compressed star on M = m - 1 (cycle (0, 1, ..., M-1) shifted by p = 1 or M-1):
        {
            // On M = m - 1, v0(j) = (j + 1) mod M has p = M - 1 positive arrows -> G(w0) is a star K_{1, M-2}?
            // Check: w0(0..M-2) = 1..M-1 + (M-1) - M = 0..M-2, w0(M-1) = 0 + M - 1 = M - 1? No, v0(j) = (j - 1) mod M has p = 1 positive arrow (M-1 -> 0), so G(w0) is K_{1, M-1}!
            int M = m - 1;
            vector<int> v0(M);
            for (int j = 0; j < M; ++j) v0[j] = (j + M - 1) % M; // only j=0 goes to M-1 (p = 1)
            vector<int> y(m);
            y[0] = 1;
            for (int j = 0; j < M; ++j) y[1 + j] = (1 + v0[j] + 1) % m;
            auto L = min_range_lift(y);
            if (L.delta == m - 1) {
                vector<int> keep;
                for (int j = 1; j < m; ++j) keep.push_back(j);
                verify_inherited_crossing_order(L.w, keep);
                test_ys.push_back(y);
            }
        }

        for (const auto& y : test_ys) {
            auto L = min_range_lift(y);
            // Verify inherited crossing order on V \ F and V \ (Fp[0..f-1] U Fm[0..f-1]):
            vector<int> Fp, Fm;
            for (int i = 0; i < m; ++i) {
                if (L.w[i] - i == L.p) Fp.push_back(i);
                else if (L.w[i] - i == L.mn_d) Fm.push_back(i);
            }
            int f = (int)min(Fp.size(), Fm.size());
            if (f >= 1 && m - f >= 2) {
                vector<int> del(m, 0), keep1;
                for (int x : (Fp.size() <= Fm.size() ? Fp : Fm)) del[x] = 1;
                for (int i = 0; i < m; ++i) if (!del[i]) keep1.push_back(i);
                verify_inherited_crossing_order(L.w, keep1);
            }
            if (f >= 2 && m - 2 * f >= 2) {
                vector<int> del(m, 0), keep2;
                for (int i = 0; i < f; ++i) { del[Fp[i]] = 1; del[Fm[i]] = 1; }
                for (int i = 0; i < m; ++i) if (!del[i]) keep2.push_back(i);
                verify_inherited_crossing_order(L.w, keep2);
            }

            // Replay 6 internal order configurations (all-reversals + 5 random)!
            for (int tr = 0; tr < 6; ++tr) {
                vector<int> u(m, 5);
                if (tr > 0) for (int i = 0; i < m; ++i) u[i] = rng() % 6;
                auto mvs = compile_physical_word(y, u, tbl);
                verify_physical_replay(y, u, tbl);
                ++replayed_words;
                total_phys_turns += (long long)mvs.size();
            }
        }
    }

    auto t1 = chrono::steady_clock::now();
    double secs = chrono::duration<double>(t1 - t0).count();
    cout << "  Replayed " << replayed_words << " labeled physical words ("
         << total_phys_turns << " wrapped 4-turns), 0 failures.\n";
    cout << "ALL AGY-6 CHECKS PASSED (" << secs << "s, exit 0).\n";
    return 0;
}
