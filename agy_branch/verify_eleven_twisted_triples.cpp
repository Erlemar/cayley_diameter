// Self-contained C++17 certifier for Task AGY-7
// ("The remaining full displacement range in twisted triple bins", S_3 \wr S_11 < S_33 & General-m Full-Range Structure)
//
// Compile & run (zero external dependencies beyond standard C++17 + eleven_bin_certificates.txt):
//   clang++ -O3 -std=c++17 -pthread -Wall -Wextra verify_eleven_twisted_triples.cpp -o /tmp/verify_eleven_twisted_triples
//   /tmp/verify_eleven_twisted_triples eleven_bin_certificates.txt
//
// Certifies:
//   [1/6] Exact 6-site & 9-site exchange/two-part BFS tables, 4-class quotient algebra C = {{0},{1,2},{3,4},{5}},
//         universal cycle (<= L+1; <= L on even-length even-parity cycles), path (<= L+2), and relay (<= 4) bounds,
//         physical word reconstruction + common_cut replay for ALL finite entries of best_cut2 and best_cut3, and
//         physical replay of all 6,829 local SeedTiles (+ Klein-4 images) in eleven_bin_certificates.txt.
//   [2/6] Exhaustive scan of all 11! = 39,916,800 permutations in S_11, certifying the exact cyclic conjugation
//         orbit funnel:
//           3,628,810 (all S_11 cyclic orbits)
//           -> 431,448 (after Eq. (600): Delta <= 10 or theta >= 9; exact full-range layer counts for t = 22..30:
//                       183336, 131302, 74486, 31440, 9060, 1630, 182, 10, 2)
//           -> 1,838   (after tied-lift cycle/path/relay cover)
//           -> 1,836   (after 2-/3-bin pre-sort cover)
//           -> 688     (after centered fixed-block run contractions: 502 at t=27, 176 at t=28, 10 at t=29)
//           -> 206     (dihedral + inversion symmetry classes: 143 at t=27, 58 at t=28, 5 at t=29, with explicit
//                       verification of the 44-way group action mapping all 688 cyclic orbits to the 206 reps).
//   [3/6] Complete certification of d_4(x) <= 92 = B_33 across ALL 6^11 = 362,797,056 internal orders u in S_3^11
//         on every one of the 206 residual symmetry classes — proving unconditionally across ALL
//         11! * 6^11 = 14,481,697,524,940,800 boards of S_3 \wr S_11 < S_33 that d_4(x) <= 92 = B_33.
//   [4/6] Certified 91-turn lower witness x_* = R_15 o (0 1) in S_3 \wr S_11: verifies d_2(x_*) = 269 (odd sign in
//         S_33, hence d_4(x_*) >= 91 by affine inversions + parity), max_{u in S_3^11} d_2(R_5, u) = 270 (achieved
//         only at even R_15, which sorts in 90 turns), and physically replays an explicit 91-turn sorting word for x_*,
//         establishing 91 <= max_{x in S_3 \wr S_11} d_4(x) <= 92 = B_33.
//   [5/6] General-m full-range (Delta(w) = m) structural identities: verifies tied-extremum inversion constancy
//         t(w) = Q_0 + f_-(m - c) + f_+ c - f_- f_+ across all C(f_tie, q_tie) splits Fix(v_c) = F_+ \sqcup F_-,
//         complete bipartite crossings G(w)[F_-, F_+] = K_{f_-, f_+} with deg(i) = m - c on F_- and deg(j) = c on F_+,
//         exact cover(K_{a,b}) = 3 (a=b=1), 2b+1 (a=b>=2), 3 max(a,b) - min(a,b) (a!=b), and K_{f,f} deletion
//         identity t(w) - t(w'') = f*m - f^2.
//   [6/6] Odd-m infinite split-triple family x_{2r+1} in S_3 \wr S_{2r+1} for all r >= 5 (m = 2r + 1 >= 11),
//         physically constructed and replayed on 6r + 3 distinct labels through r = 30 (33 <= n <= 183): every
//         x_{2r+1} has full coarse range Delta = 2r + 1 and sorts in <= B_{6r+3} - 2 turns via multi-part tiles,
//         whereas EVERY degree-zero unsplit coarse lift requires >= B_{6r+3} + 1 turns.

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace {

using Vec = std::vector<int>;
using Perm3 = std::array<int, 3>;
const std::array<Perm3, 6> UNITS = {{{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}};
const int MIR3[6] = {0, 2, 1, 4, 3, 5};
const int PAR6[6] = {0, 1, 1, 0, 0, 1};
const int PAR4[4] = {0, 1, 0, 1};
const int CLS_OF[6] = {0, 1, 1, 2, 2, 3};
const int I_INV3[6] = {0, 1, 1, 2, 2, 3};

int comp6[6][6]{}, inv6[6]{}, H6[6][6]{};
struct Trans6 { uint8_t na, nb, cost; };
std::vector<Trans6> trans6[6][6];
struct Trans2 { uint8_t na, nb, cost; };
std::vector<Trans2> trans2[4][4];

uint8_t exact_tile2[2][3][36]{};
uint8_t best_cut2[2][3][36]{};
uint8_t exact_tile3[6][4][216]{};
uint8_t best_cut3[6][4][2][216]{};
int tile2_cost4[3][4][4]{};
int tile3_cost4[4][4][4][4]{};
Vec w_rev6_global;

struct SeedTile { Vec sigma; int e; Vec front, back; };

Vec shifted_w(const Vec& word, int start, int n) {
    Vec out;
    out.reserve(word.size());
    for (int m : word) {
        int pos = ((start + std::abs(m) - 1) % n + n) % n + 1;
        out.push_back(m > 0 ? pos : -pos);
    }
    return out;
}

Vec undo_w(const Vec& word) {
    Vec out;
    out.reserve(word.size());
    for (auto it = word.rbegin(); it != word.rend(); ++it) out.push_back(-*it);
    return out;
}

Vec mirror_w(const Vec& word, int n) {
    Vec out;
    out.reserve(word.size());
    for (int mv : word) out.push_back((mv > 0 ? -1 : 1) * (n - std::abs(mv) - 2));
    return out;
}

void apply_circle_word(Vec& st, const Vec& word) {
    int n = int(st.size());
    for (int mv : word) {
        assert(1 <= std::abs(mv) && std::abs(mv) <= n);
        int s = std::abs(mv) - 1;
        int i0 = s, i1 = (s + 1) % n, i2 = (s + 2) % n, i3 = (s + 3) % n;
        int a = st[i0], b = st[i1], c = st[i2], d = st[i3];
        if (mv > 0) { st[i0] = b; st[i1] = c; st[i2] = d; st[i3] = a; }
        else        { st[i0] = d; st[i1] = a; st[i2] = b; st[i3] = c; }
    }
}

Vec physical_word(const SeedTile& t) {
    Vec pw = t.front;
    for (int m : shifted_w(t.back, t.e, int(t.sigma.size()))) pw.push_back(m);
    return pw;
}

void check_seed_tile(const SeedTile& t) {
    int n = int(t.sigma.size());
    assert(n >= 6 && 0 <= t.e && t.e <= n);
    Vec chk_perm = t.sigma;
    std::sort(chk_perm.begin(), chk_perm.end());
    for (int i = 0; i < n; ++i) assert(chk_perm[i] == i);
    for (int m : t.front) assert(1 <= std::abs(m) && std::abs(m) <= n - 3);
    for (int m : t.back)  assert(1 <= std::abs(m) && std::abs(m) <= n - 3);
    Vec st(n);
    for (int i = 0; i < n; ++i) st[i] = (t.sigma[i] + t.e) % n;
    apply_circle_word(st, physical_word(t));
    for (int i = 0; i < n; ++i) assert(st[i] == i);
}

inline int step_cut_n(int n, int cut, int dir, int mv) {
    int inside = ((cut - std::abs(mv) + 1) % n + n) % n;
    if (inside < 1 || inside > 3) return cut;
    if (mv > 0) return cut + (dir > 0 ? (4 - inside) : -1);
    return cut + (dir > 0 ? 1 : -inside);
}

bool common_cut(const SeedTile& t, int d) {
    int n = int(t.sigma.size());
    int la = d, ra = d;
    for (int m : t.front) { la = step_cut_n(n, la, -1, m); ra = step_cut_n(n, ra, +1, m); }
    int lc = d, rc = d;
    for (auto it = t.back.rbegin(); it != t.back.rend(); ++it) {
        int m = -*it;
        lc = step_cut_n(n, lc, -1, m);
        rc = step_cut_n(n, rc, +1, m);
    }
    return ra <= t.e + lc && la >= t.e - n + rc;
}

std::vector<SeedTile> klein4_equivalents(const SeedTile& t0) {
    int n = int(t0.sigma.size());
    Vec sig_inv(n);
    for (int i = 0; i < n; ++i) sig_inv[t0.sigma[i]] = i;
    SeedTile t_inv{sig_inv, (n - t0.e) % n, undo_w(t0.back), undo_w(t0.front)};
    std::vector<SeedTile> out;
    out.reserve(4);
    for (const auto& base : {t0, t_inv}) {
        check_seed_tile(base);
        out.push_back(base);
        Vec sr(n);
        for (int i = 0; i < n; ++i) sr[i] = n - 1 - base.sigma[n - 1 - i];
        SeedTile tr{sr, (n - base.e) % n, mirror_w(base.front, n), mirror_w(base.back, n)};
        check_seed_tile(tr);
        out.push_back(std::move(tr));
    }
    return out;
}

Vec exchange_word(int start, int a, int b, int n) {
    Vec out;
    if (b % 3 == 0) {
        for (int off = 0; off < b; off += 3)
            for (int head = a - 1; head >= 0; --head)
                out.push_back((start + off + head) % n + 1);
    } else if (a % 3 == 0) {
        for (int off = a - 3; off >= 0; off -= 3)
            for (int head = 0; head < b; ++head)
                out.push_back(-((start + off + head) % n + 1));
    } else {
        assert(false && "exchange_word requires multiple of 3");
    }
    return out;
}

SeedTile join_two(const SeedTile& left, const SeedTile& right) {
    int n = int(left.sigma.size()), h = int(right.sigma.size()), sz = n + h;
    Vec sig = left.sigma;
    for (int v : right.sigma) sig.push_back(n + v);
    Vec first = left.front;
    for (int m : shifted_w(right.front, n, sz)) first.push_back(m);
    for (int m : exchange_word(left.e, n - left.e, right.e, sz)) first.push_back(m);
    Vec second = exchange_word(n - left.e, h - right.e, left.e, sz);
    for (int m : left.back) second.push_back(m);
    for (int m : shifted_w(right.back, n, sz)) second.push_back(m);
    return {std::move(sig), left.e + right.e, std::move(first), std::move(second)};
}

SeedTile concatenate_tiles(std::vector<SeedTile> layer) {
    assert(!layer.empty());
    while (layer.size() > 1) {
        std::vector<SeedTile> nxt;
        for (size_t i = 0; i + 1 < layer.size(); i += 2) nxt.push_back(join_two(layer[i], layer[i + 1]));
        if (layer.size() % 2 == 1) nxt.push_back(std::move(layer.back()));
        layer = std::move(nxt);
    }
    return std::move(layer[0]);
}

std::pair<uint64_t, uint64_t> init_and_verify_local_tables() {
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            Perm3 p = {UNITS[a][UNITS[b][0]], UNITS[a][UNITS[b][1]], UNITS[a][UNITS[b][2]]};
            comp6[a][b] = int(std::find(UNITS.begin(), UNITS.end(), p) - UNITS.begin());
            if (comp6[a][b] == 0) inv6[a] = b;
        }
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
    std::vector<Vec> words6(720);
    std::array<int, 6> id6 = {0,1,2,3,4,5};
    d6[0] = 0;
    std::deque<std::array<int, 6>> q6 = {id6};
    while (!q6.empty()) {
        auto cur = q6.front(); q6.pop_front();
        int ccode = enc6(cur), cd = d6[ccode];
        for (int st = 0; st <= 2; ++st)
            for (int dir : {1, -1}) {
                auto nxt = cur;
                auto it = nxt.begin() + st;
                std::rotate(it, (dir == 1) ? (it + 1) : (it + 3), it + 4);
                int code = enc6(nxt);
                if (d6[code] == -1) {
                    d6[code] = cd + 1;
                    Vec w = {-dir * (st + 1)};
                    w.insert(w.end(), words6[ccode].begin(), words6[ccode].end());
                    words6[code] = std::move(w);
                    q6.push_back(nxt);
                }
            }
    }
    w_rev6_global = words6[enc6({5,4,3,2,1,0})];
    assert(w_rev6_global.size() == 5);

    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            std::array<int, 6> dst = {3+UNITS[b][0], 3+UNITS[b][1], 3+UNITS[b][2], UNITS[a][0], UNITS[a][1], UNITS[a][2]};
            H6[a][b] = d6[enc6(dst)] - 3;
        }
    for (int ca = 0; ca < 6; ++ca)
        for (int cb = 0; cb < 6; ++cb) {
            int bc[6][6];
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) bc[i][j] = 99;
            for (int xa = 0; xa < 6; ++xa)
                for (int xb = 0; xb < 6; ++xb)
                    bc[comp6[ca][xa]][comp6[cb][xb]] = std::min(bc[comp6[ca][xa]][comp6[cb][xb]], H6[xa][xb]);
            for (int na = 0; na < 6; ++na)
                for (int nb = 0; nb < 6; ++nb)
                    if (bc[na][nb] < 99) trans6[ca][cb].push_back({uint8_t(na), uint8_t(nb), uint8_t(bc[na][nb])});
        }

    // Verify exact 4-class quotient algebra C = {{0}, {1,2}, {3,4}, {5}}
    int H4[4][4];
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) H4[i][j] = -1;
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            if (H4[CLS_OF[a]][CLS_OF[b]] == -1) H4[CLS_OF[a]][CLS_OF[b]] = H6[a][b];
            assert(H4[CLS_OF[a]][CLS_OF[b]] == H6[a][b]);
        }
    int pm4[4][4]{};
    for (int c1 = 0; c1 < 4; ++c1)
        for (int c2 = 0; c2 < 4; ++c2) {
            int ref_mask = -1;
            for (int a = 0; a < 6; ++a) if (CLS_OF[a] == c1) {
                int mask = 0;
                for (int b = 0; b < 6; ++b) if (CLS_OF[b] == c2) mask |= (1 << CLS_OF[comp6[a][b]]);
                if (ref_mask == -1) ref_mask = mask;
                assert(mask == ref_mask);
            }
            pm4[c1][c2] = ref_mask;
        }
    for (int ca = 0; ca < 4; ++ca)
        for (int cb = 0; cb < 4; ++cb) {
            int bc[4][4];
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) bc[i][j] = 99;
            for (int xa = 0; xa < 4; ++xa)
                for (int xb = 0; xb < 4; ++xb) {
                    int h = H4[xa][xb], ma = pm4[ca][xa], mb = pm4[cb][xb];
                    for (int na = 0; na < 4; ++na) if ((ma >> na) & 1)
                        for (int nb = 0; nb < 4; ++nb) if ((mb >> nb) & 1)
                            bc[na][nb] = std::min(bc[na][nb], h);
                }
            for (int na = 0; na < 4; ++na)
                for (int nb = 0; nb < 4; ++nb)
                    if (bc[na][nb] < 99) trans2[ca][cb].push_back({uint8_t(na), uint8_t(nb), uint8_t(bc[na][nb])});
        }

    // Verify universal cycle (<= L+1, and <= L on even-length even-parity cycles), path (<= L+2), and relay (<= 4) bounds
    {
        for (int c1 = 0; c1 < 4; ++c1)
            for (int c2 = 0; c2 < 4; ++c2) {
                int best = 99;
                for (const auto& t1 : trans2[c1][0]) if (t1.na == 0)
                    for (const auto& t2 : trans2[t1.nb][c2]) if (t2.na == 0 && t2.nb == 0)
                        best = std::min(best, int(t1.cost + t2.cost));
                assert(best <= 4);
            }
        for (int L = 2; L <= 8; ++L) {
            int N4 = 1 << (2 * L);
            std::vector<int> dp_p(N4, 99), nxt(N4, 99);
            dp_p[0] = 0;
            for (int step = 0; step < L - 1; ++step) {
                std::fill(nxt.begin(), nxt.end(), 99);
                int shA = 2 * step, shB = 2 * (step + 1), clr = ~((3 << shA) | (3 << shB));
                for (int st = 0; st < N4; ++st) if (dp_p[st] < 99) {
                    int ca = (st >> shA) & 3, cb = (st >> shB) & 3, base = st & clr;
                    for (const auto& tr : trans2[ca][cb]) {
                        int nst = base | (int(tr.na) << shA) | (int(tr.nb) << shB);
                        nxt[nst] = std::min(nxt[nst], dp_p[st] + tr.cost);
                    }
                }
                dp_p.swap(nxt);
            }
            for (int st = 0; st < N4; ++st) assert(dp_p[st] <= L + 2);
            if (L >= 3) {
                std::fill(nxt.begin(), nxt.end(), 99);
                int shA = 2 * (L - 1), shB = 0, clr = ~((3 << shA) | (3 << shB));
                for (int st = 0; st < N4; ++st) if (dp_p[st] < 99) {
                    int ca = (st >> shA) & 3, cb = (st >> shB) & 3, base = st & clr;
                    for (const auto& tr : trans2[ca][cb]) {
                        int nst = base | (int(tr.na) << shA) | (int(tr.nb) << shB);
                        nxt[nst] = std::min(nxt[nst], dp_p[st] + tr.cost);
                    }
                }
                for (int st = 0; st < N4; ++st) {
                    assert(nxt[st] <= L + 1);
                    if (L % 2 == 0) {
                        int par = 0;
                        for (int i = 0; i < L; ++i) par ^= PAR4[(st >> (2 * i)) & 3];
                        if (par == 0) assert(nxt[st] <= L);
                    }
                }
            }
        }
    }

    auto apply_cyc = [](auto& arr, int n, int st, bool pm) {
        int i0 = st % n, i1 = (st + 1) % n, i2 = (st + 2) % n, i3 = (st + 3) % n;
        int a = arr[i0], b = arr[i1], c = arr[i2], d = arr[i3];
        if (pm) { arr[i0] = b; arr[i1] = c; arr[i2] = d; arr[i3] = a; }
        else    { arr[i0] = d; arr[i1] = a; arr[i2] = b; arr[i3] = c; }
    };
    const std::array<int, 2> S2[2] = {{0, 1}, {1, 0}};
    for (int b = 0; b <= 2; ++b) {
        std::vector<int> db(720, -1);
        std::vector<std::array<int, 6>> perms6(720);
        perms6[0] = id6; db[0] = 0;
        std::deque<std::array<int, 6>> q = {id6};
        while (!q.empty()) {
            auto cur = q.front(); q.pop_front();
            int cd = db[enc6(cur)];
            for (int st = 0; st <= 2; ++st)
                for (bool pm : {true, false}) {
                    auto nxt = cur; apply_cyc(nxt, 6, 3 * b + st, pm);
                    int c = enc6(nxt);
                    if (db[c] == -1) { db[c] = cd + 1; perms6[c] = nxt; q.push_back(nxt); }
                }
        }
        std::vector<int> dtot(720, 99);
        for (int c = 0; c < 720; ++c) if (db[c] != -1) dtot[c] = db[c];
        for (int d = 0; d < 18; ++d)
            for (int c = 0; c < 720; ++c) if (dtot[c] == d)
                for (int st = 0; st <= 2; ++st)
                    for (bool pm : {true, false}) {
                        auto nxt = perms6[c]; apply_cyc(nxt, 6, st, pm);
                        int nc = enc6(nxt);
                        if (d + 1 < dtot[nc]) { dtot[nc] = d + 1; perms6[nc] = nxt; }
                    }
        for (int vc = 0; vc < 2; ++vc)
            for (int u0 = 0; u0 < 6; ++u0)
                for (int u1 = 0; u1 < 6; ++u1) {
                    std::array<int, 6> st;
                    for (int r = 0; r < 3; ++r) st[r]     = (3 * S2[vc][0] + UNITS[u0][r] + 3 * b) % 6;
                    for (int r = 0; r < 3; ++r) st[3 + r] = (3 * S2[vc][1] + UNITS[u1][r] + 3 * b) % 6;
                    int val = dtot[enc6(st)];
                    exact_tile2[vc][b][u0 + 6 * u1] = uint8_t(val);
                    if (vc == 0) tile2_cost4[b][CLS_OF[u0]][CLS_OF[u1]] = std::max(tile2_cost4[b][CLS_OF[u0]][CLS_OF[u1]], val);
                }
    }

    uint64_t replayed_cut2 = 0, replayed_cut3 = 0;
    // Exact 720-loop best_cut2 with physical SeedTile + common_cut(3) replay verification
    {
        auto step_cut6 = [](int cut, int dir, int mv) {
            int inside = ((cut - std::abs(mv) + 1) % 6 + 6) % 6;
            if (inside < 1 || inside > 3) return cut;
            if (mv > 0) return cut + (dir > 0 ? (4 - inside) : -1);
            return cut + (dir > 0 ? 1 : -inside);
        };
        std::vector<std::array<int, 6>> perms6(720);
        { std::array<int, 6> p = {0,1,2,3,4,5}; int idx = 0; do { perms6[idx++] = p; } while (std::next_permutation(p.begin(), p.end())); }
        std::vector<uint8_t> d_lin(720 * 16, 99);
        std::vector<Vec> w_lin(720 * 16);
        auto idx16 = [](int c, int la, int ra) { return (c * 4 + la) * 4 + (ra - 3); };
        d_lin[idx16(0, 3, 3)] = 0;
        std::deque<std::tuple<int, int, int>> q = {{0, 3, 3}};
        while (!q.empty()) {
            auto [c, la, ra] = q.front(); q.pop_front();
            int curk = idx16(c, la, ra); uint8_t cd = d_lin[curk];
            for (int st = 0; st <= 2; ++st)
                for (bool pm : {true, false}) {
                    int mv = pm ? (st + 1) : -(st + 1);
                    auto nxt = perms6[c]; apply_cyc(nxt, 6, st, pm);
                    int nla = step_cut6(la, -1, mv), nra = step_cut6(ra, +1, mv);
                    if (nla < 0 || nla > 3 || nra < 3 || nra > 6) continue;
                    int k = idx16(enc6(nxt), nla, nra);
                    if (d_lin[k] == 99) {
                        d_lin[k] = uint8_t(cd + 1);
                        w_lin[k] = w_lin[curk]; w_lin[k].push_back(mv);
                        q.push_back({enc6(nxt), nla, nra});
                    }
                }
        }
        for (int b = 0; b <= 2; ++b) {
            int off = 3 * b;
            for (int vc = 0; vc < 2; ++vc)
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1) {
                        std::array<int, 6> st; Vec sig(6);
                        for (int r = 0; r < 3; ++r) { sig[r] = 3 * S2[vc][0] + UNITS[u0][r]; st[r] = (sig[r] + off) % 6; }
                        for (int r = 0; r < 3; ++r) { sig[3 + r] = 3 * S2[vc][1] + UNITS[u1][r]; st[3 + r] = (sig[3 + r] + off) % 6; }
                        uint8_t best = 99; int best_fk = -1, best_bk = -1;
                        for (int fa = 0; fa < 720; ++fa) {
                            const auto& fp = perms6[fa];
                            std::array<int, 6> remp, rel_rem;
                            for (int i = 0; i < 6; ++i) remp[i] = st[fp[i]];
                            for (int j = 0; j < 6; ++j) rel_rem[j] = (remp[(off + j) % 6] - off + 6) % 6;
                            int bc = enc6(rel_rem);
                            for (int la = 0; la <= 3; ++la)
                                for (int ra = 3; ra <= 6; ++ra) {
                                    int fk = idx16(fa, la, ra); uint8_t df = d_lin[fk]; if (df >= best) continue;
                                    for (int lc = 0; lc <= 3; ++lc)
                                        for (int rc = 3; rc <= 6; ++rc) {
                                            int bk = idx16(bc, lc, rc); uint8_t dbk = d_lin[bk];
                                            if (df + dbk >= best) continue;
                                            if (ra <= off + lc && la >= off - 6 + rc) {
                                                best = uint8_t(df + dbk); best_fk = fk; best_bk = bk;
                                            }
                                        }
                                }
                        }
                        if (best < 99) {
                            Vec back_w;
                            for (auto it = w_lin[best_bk].rbegin(); it != w_lin[best_bk].rend(); ++it) back_w.push_back(-*it);
                            SeedTile t6{sig, off, w_lin[best_fk], back_w};
                            check_seed_tile(t6);
                            assert(common_cut(t6, 3));
                            ++replayed_cut2;
                        }
                        best_cut2[vc][b][u0 + 6 * u1] = best;
                    }
        }
    }

    // 9-site exact_tile3 & best_cut3 with physical SeedTile + common_cut(3/6) replay verification
    const int fact9[9] = {40320, 5040, 720, 120, 24, 6, 2, 1, 1};
    auto enc9 = [&](const std::array<uint8_t, 9>& p) {
        int code = 0, used = 0;
        for (int i = 0; i < 9; ++i) {
            code += (p[i] - __builtin_popcount(unsigned(used & ((1 << p[i]) - 1)))) * fact9[i];
            used |= (1 << p[i]);
        }
        return code;
    };
    std::vector<std::array<uint8_t, 9>> all9(362880);
    { std::array<uint8_t, 9> p = {0,1,2,3,4,5,6,7,8}; int idx = 0; do { all9[idx++] = p; } while (std::next_permutation(p.begin(), p.end())); }
    for (int b = 0; b <= 3; ++b) {
        std::vector<uint8_t> db(362880, 99); db[0] = 0;
        std::deque<int> q = {0};
        while (!q.empty()) {
            int c = q.front(); q.pop_front(); uint8_t cd = db[c]; const auto& cur = all9[c];
            for (int st = 0; st <= 5; ++st)
                for (bool pm : {true, false}) {
                    auto nxt = cur; apply_cyc(nxt, 9, 3 * b + st, pm);
                    int nc = enc9(nxt);
                    if (db[nc] == 99) { db[nc] = uint8_t(cd + 1); q.push_back(nc); }
                }
        }
        std::vector<uint8_t> dtot = db;
        std::vector<std::vector<int>> buckets(25);
        for (int c = 0; c < 362880; ++c) if (dtot[c] < 25) buckets[dtot[c]].push_back(c);
        for (int d = 0; d < 24; ++d)
            for (size_t bi = 0; bi < buckets[d].size(); ++bi) {
                int c = buckets[d][bi]; if (dtot[c] != d) continue;
                const auto& cur = all9[c];
                for (int st = 0; st <= 5; ++st)
                    for (bool pm : {true, false}) {
                        auto nxt = cur; apply_cyc(nxt, 9, st, pm);
                        int nc = enc9(nxt);
                        if (d + 1 < dtot[nc]) { dtot[nc] = uint8_t(d + 1); buckets[d + 1].push_back(nc); }
                    }
            }
        for (int vc = 0; vc < 6; ++vc)
            for (int u0 = 0; u0 < 6; ++u0)
                for (int u1 = 0; u1 < 6; ++u1)
                    for (int u2 = 0; u2 < 6; ++u2) {
                        std::array<uint8_t, 9> st;
                        for (int r = 0; r < 3; ++r) st[r]     = uint8_t((3 * UNITS[vc][0] + UNITS[u0][r] + 3 * b) % 9);
                        for (int r = 0; r < 3; ++r) st[3 + r] = uint8_t((3 * UNITS[vc][1] + UNITS[u1][r] + 3 * b) % 9);
                        for (int r = 0; r < 3; ++r) st[6 + r] = uint8_t((3 * UNITS[vc][2] + UNITS[u2][r] + 3 * b) % 9);
                        int val = dtot[enc9(st)];
                        exact_tile3[vc][b][u0 + 6 * u1 + 36 * u2] = uint8_t(val);
                        if (vc == 0) tile3_cost4[b][CLS_OF[u0]][CLS_OF[u1]][CLS_OF[u2]] =
                            std::max(tile3_cost4[b][CLS_OF[u0]][CLS_OF[u1]][CLS_OF[u2]], val);
                    }
    }
    {
        auto step_cut9 = [](int cut, int dir, int mv) {
            int inside = ((cut - std::abs(mv) + 1) % 9 + 9) % 9;
            if (inside < 1 || inside > 3) return cut;
            if (mv > 0) return cut + (dir > 0 ? (4 - inside) : -1);
            return cut + (dir > 0 ? 1 : -inside);
        };
        const int NP = 28;
        std::vector<uint8_t> d_lin(362880 * NP, 99);
        std::vector<int> p_lin(362880 * NP, -1);
        std::vector<int8_t> m_lin(362880 * NP, 0);
        auto idx28 = [](int c, int la, int ra) { return (c * 4 + la) * 7 + (ra - 3); };
        d_lin[idx28(0, 3, 3)] = 0;
        std::deque<int> q = {idx28(0, 3, 3)};
        while (!q.empty()) {
            int curk = q.front(); q.pop_front(); uint8_t cd = d_lin[curk];
            int ra = (curk % 7) + 3, tmp = curk / 7, la = tmp % 4, c = tmp / 4;
            const auto& cur = all9[c];
            for (int st = 0; st <= 5; ++st)
                for (bool pm : {true, false}) {
                    int mv = pm ? (st + 1) : -(st + 1);
                    int nla = step_cut9(la, -1, mv), nra = step_cut9(ra, +1, mv);
                    if (nla < 0 || nla > 3 || nra < 3 || nra > 9) continue;
                    auto nxt = cur; apply_cyc(nxt, 9, st, pm);
                    int k = idx28(enc9(nxt), nla, nra);
                    if (d_lin[k] == 99) {
                        d_lin[k] = uint8_t(cd + 1); p_lin[k] = curk; m_lin[k] = int8_t(mv); q.push_back(k);
                    }
                }
        }
        const int MVS[12] = {1,-1,2,-2,3,-3,4,-4,5,-5,6,-6};
        int inv_lo[10][12], inv_hi[10][12];
        for (int mi = 0; mi < 12; ++mi) {
            int mv = MVS[mi];
            for (int L = 0; L <= 9; ++L) { int x = 0; while (x <= 9 && step_cut9(x, -1, mv) < L) ++x; inv_lo[L][mi] = x; }
            for (int U = 0; U <= 9; ++U) { int x = 9; while (x >= 0 && step_cut9(x, +1, mv) > U) --x; inv_hi[U][mi] = x; }
        }
        std::atomic<uint64_t> rep3_cnt{0};
        std::vector<std::thread> ths;
        for (int b = 0; b <= 3; ++b) ths.emplace_back([&, b]() {
            int off = 3 * b;
            std::vector<uint8_t> dist_tot(362880 * NP, 99);
            std::vector<int> p_tot(362880 * NP, -1), src_bk(362880 * NP, -1);
            std::vector<int8_t> m_tot(362880 * NP, 0);
            std::vector<std::vector<int>> buckets(25);
            for (int tc = 0; tc < 362880; ++tc) {
                std::array<uint8_t, 9> mid;
                for (int j = 0; j < 9; ++j) mid[(off + j) % 9] = uint8_t((all9[tc][j] + off) % 9);
                int mc = enc9(mid);
                for (int lc = 0; lc <= 3; ++lc)
                    for (int rc = 3; rc <= 9; ++rc) {
                        int bk = idx28(tc, lc, rc); uint8_t cb = d_lin[bk]; if (cb >= 25) continue;
                        int L = std::max(0, off - 9 + rc), U = std::min(9, off + lc);
                        if (L > 3 || U < 3) continue;
                        int k = idx28(mc, L, U);
                        if (cb < dist_tot[k]) { dist_tot[k] = cb; src_bk[k] = bk; buckets[cb].push_back(k); }
                    }
            }
            for (int d = 0; d < 24; ++d)
                for (size_t bi = 0; bi < buckets[d].size(); ++bi) {
                    int curk = buckets[d][bi]; if (dist_tot[curk] != d) continue;
                    int U = (curk % 7) + 3, tmp = curk / 7, L = tmp % 4, c = tmp / 4;
                    const auto& cur = all9[c];
                    for (int mi = 0; mi < 12; ++mi) {
                        int nL = inv_lo[L][mi], nU = inv_hi[U][mi]; if (nL > 3 || nU < 3) continue;
                        auto prev = cur; apply_cyc(prev, 9, std::abs(MVS[mi]) - 1, MVS[mi] < 0);
                        int nk = idx28(enc9(prev), nL, nU);
                        if (d + 1 < dist_tot[nk]) {
                            dist_tot[nk] = uint8_t(d + 1);
                            p_tot[nk] = curk; m_tot[nk] = int8_t(MVS[mi]); src_bk[nk] = src_bk[curk];
                            buckets[d + 1].push_back(nk);
                        }
                    }
                }
            uint64_t loc_rep = 0;
            for (int vc = 0; vc < 6; ++vc)
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2) {
                            std::array<uint8_t, 9> st; Vec sig(9);
                            for (int r = 0; r < 3; ++r) { sig[r] = 3*UNITS[vc][0] + UNITS[u0][r]; st[r] = uint8_t((sig[r] + off) % 9); }
                            for (int r = 0; r < 3; ++r) { sig[3+r] = 3*UNITS[vc][1] + UNITS[u1][r]; st[3+r] = uint8_t((sig[3+r] + off) % 9); }
                            for (int r = 0; r < 3; ++r) { sig[6+r] = 3*UNITS[vc][2] + UNITS[u2][r]; st[6+r] = uint8_t((sig[6+r] + off) % 9); }
                            int c = enc9(st); uint8_t best = 99; int best_k = -1;
                            for (int L = 0; L <= 3; ++L)
                                for (int U = 3; U <= 9; ++U) {
                                    int k = idx28(c, L, U);
                                    if (dist_tot[k] < best) { best = dist_tot[k]; best_k = k; }
                                }
                            if (best < 99) {
                                Vec fw, bw;
                                for (int wk = best_k; p_tot[wk] != -1; wk = p_tot[wk]) fw.push_back(m_tot[wk]);
                                for (int wk = src_bk[best_k]; p_lin[wk] != -1; wk = p_lin[wk]) bw.push_back(-m_lin[wk]);
                                SeedTile t9{sig, off, fw, bw};
                                check_seed_tile(t9);
                                assert(common_cut(t9, 3));
                                SeedTile t9_mir{Vec(9), (9 - off) % 9, mirror_w(fw, 9), mirror_w(bw, 9)};
                                for (int i = 0; i < 9; ++i) t9_mir.sigma[i] = 8 - sig[8 - i];
                                check_seed_tile(t9_mir);
                                assert(common_cut(t9_mir, 6));
                                loc_rep += 2;
                            }
                            best_cut3[vc][b][0][u0 + 6 * u1 + 36 * u2] = best;
                        }
            rep3_cnt.fetch_add(loc_rep);
        });
        for (auto& th : ths) th.join();
        replayed_cut3 = rep3_cnt.load();
        for (int vc = 0; vc < 6; ++vc) {
            Perm3 vr = {2 - UNITS[vc][2], 2 - UNITS[vc][1], 2 - UNITS[vc][0]};
            int vcr = int(std::find(UNITS.begin(), UNITS.end(), vr) - UNITS.begin());
            for (int b = 0; b <= 3; ++b)
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2)
                            best_cut3[vc][b][1][u0 + 6 * u1 + 36 * u2] =
                                best_cut3[vcr][3 - b][0][MIR3[u2] + 6 * MIR3[u1] + 36 * MIR3[u0]];
        }
    }
    return {replayed_cut2, replayed_cut3};
}

int min_cover_cost(const std::array<int, 12>& adj, int m, int active_mask) {
    int acts[12], k = 0, inacts[12], ni = 0;
    for (int i = 0; i < m; ++i) {
        if ((active_mask >> i) & 1) acts[k++] = i;
        else inacts[ni++] = i;
    }
    if (k == 0) return 0;
    int sub_adj[12]{};
    for (int a = 0; a < k; ++a)
        for (int b = 0; b < k; ++b)
            if ((adj[acts[a]] >> acts[b]) & 1) sub_adj[a] |= (1 << b);
    const int INF = 999;
    const int N = 1 << k;
    std::vector<int16_t> gadget(N, INF), dp(N), nxt(N);
    std::vector<std::array<uint16_t, 12>> reach(N);
    for (int mask = 0; mask < N; ++mask) reach[mask].fill(0);
    for (int a = 0; a < k; ++a) {
        gadget[1 << a] = adj[acts[a]] ? 3 : 5;
        reach[1 << a][a] = uint16_t(1 << a);
    }
    for (int mask = 1; mask < N; ++mask) {
        int rem_all = (N - 1) ^ mask;
        for (int u = 0; u < k; ++u) {
            int ends = reach[mask][u];
            if (!ends) continue;
            int rem = rem_all;
            while (rem) {
                int v = __builtin_ctz(unsigned(rem)); rem &= rem - 1;
                if (ends & sub_adj[v]) reach[mask | (1 << v)][u] |= uint16_t(1 << v);
            }
        }
    }
    for (int mask = 1; mask < N; ++mask) {
        int L = __builtin_popcount(unsigned(mask));
        if (L == 2) {
            int u = __builtin_ctz(unsigned(mask)), v = __builtin_ctz(unsigned(mask ^ (1 << u)));
            if ((sub_adj[u] >> v) & 1) gadget[mask] = 3;
        } else if (L >= 3) {
            int u0 = __builtin_ctz(unsigned(mask));
            if (reach[mask][u0] & sub_adj[u0]) gadget[mask] = int16_t(L + 1);
            else {
                for (int u = 0; u < k; ++u)
                    if (((mask >> u) & 1) && reach[mask][u]) { gadget[mask] = int16_t(L + 2); break; }
            }
        }
    }
    dp[0] = 0;
    for (int mask = 1; mask < N; ++mask) {
        int lsb = mask & -mask, best = INF;
        for (int sub = mask; sub; sub = (sub - 1) & mask)
            if ((sub & lsb) && gadget[sub] < INF) best = std::min(best, int(gadget[sub] + dp[mask ^ sub]));
        dp[mask] = int16_t(best);
    }
    for (int idx = 0; idx < ni; ++idx) {
        int x = inacts[idx], nbrs[12], nn = 0;
        for (int a = 0; a < k; ++a) if ((adj[x] >> acts[a]) & 1) nbrs[nn++] = a;
        if (nn < 2) continue;
        nxt = dp;
        for (int a = 0; a < nn; ++a)
            for (int b = a + 1; b < nn; ++b) {
                int pm = (1 << nbrs[a]) | (1 << nbrs[b]);
                for (int mask = pm; mask < N; ++mask)
                    if ((mask & pm) == pm && dp[mask ^ pm] + 4 < nxt[mask])
                        nxt[mask] = int16_t(dp[mask ^ pm] + 4);
            }
        dp.swap(nxt);
    }
    return dp[N - 1];
}

// Stage code for S_11 funnel:
// 1 = Eq. (600) (Delta <= 10 or theta >= 9), 2 = cycle/path/relay cover, 3 = 2-/3-bin pre-sort, 4 = fixed-run contraction, 5 = residual
int classify_s11_orbit(const std::array<int, 11>& y, int& out_t) {
    const int m = 11, B = 92;
    auto get_adj = [&](const std::array<int, 11>& w, std::array<int, 12>& adj) {
        adj.fill(0); int edges = 0;
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (w[i] > w[j] || w[j] > w[i] + m) { adj[i] |= (1 << j); adj[j] |= (1 << i); ++edges; }
        return edges;
    };
    int r[11], hist[11]{}, sum = 0;
    for (int i = 0; i < m; ++i) { r[i] = (y[i] + m - i) % m; sum += r[i]; hist[r[i]]++; }
    int qt = sum / m, cut = m - 1;
    while (cut > 0 && hist[cut] <= qt) qt -= hist[cut--];
    {
        std::array<int, 11> w0; int mn = 99, mx = -99, q0 = qt;
        for (int i = 0; i < m; ++i) {
            int d = r[i];
            if (d > cut) d -= m;
            else if (d == cut && q0 > 0) { d -= m; --q0; }
            mn = std::min(mn, d); mx = std::max(mx, d); w0[i] = i + d;
        }
        std::array<int, 12> adj0;
        out_t = get_adj(w0, adj0);
        if (mx - mn <= 10 || 30 - out_t >= 9) return 1;
    }
    int ft = 0;
    for (int i = 0; i < m; ++i) if (r[i] == cut) ++ft;
    Vec sel(ft, 0);
    for (int i = 0; i < qt; ++i) sel[ft - 1 - i] = 1;
    bool presort_ok = false;
    do {
        std::array<int, 11> w0;
        int ti = 0;
        for (int i = 0; i < m; ++i) {
            int d = r[i];
            if (d > cut) d -= m;
            else if (d == cut && sel[ti++]) d -= m;
            w0[i] = i + d;
        }
        std::array<int, 12> adj0;
        int edges0 = get_adj(w0, adj0);
        if (3 * edges0 + min_cover_cost(adj0, m, (1 << m) - 1) <= B) return 2;
        if (!presort_ok) {
            for (int s0 = 0; s0 < m && !presort_ok; ++s0)
                for (auto [L1, c1] : {std::pair{2, 6}, std::pair{3, 8}}) {
                    int inact = 0;
                    for (int rr = 0; rr < L1; ++rr) inact |= (1 << ((s0 + rr) % m));
                    if (3 * edges0 + c1 + min_cover_cost(adj0, m, ((1 << m) - 1) ^ inact) <= B) { presort_ok = true; break; }
                }
        }
    } while (std::next_permutation(sel.begin(), sel.end()));
    if (presort_ok) return 3;

    for (int p = 0; p < m; ++p) {
        int origin = -1;
        for (int i = 0; i < m; ++i) if ((y[i] - p + m) % m != i) { origin = i; break; }
        if (origin == -1) return 4;
        int yr[11], vr[11], rp = 0, mm = 0;
        Vec F;
        for (int i = 0; i < m; ++i) {
            yr[i] = (y[(origin + i) % m] - origin + m) % m;
            vr[i] = (yr[i] - p + m) % m;
            if (vr[i] == i) F.push_back(i);
            else { mm |= (1 << i); if (vr[i] > i) ++rp; }
        }
        if (F.empty()) continue;
        int fn_req = p - rp;
        if (fn_req < 0 || fn_req > int(F.size())) continue;
        std::vector<Vec> runs;
        for (int idx : F) {
            if (runs.empty() || idx != runs.back().back() + 1) runs.push_back({idx});
            else runs.back().push_back(idx);
        }
        struct Opt { int fn, ch, act; std::vector<std::pair<int, int>> wa; };
        std::vector<std::vector<Opt>> pr(runs.size());
        for (size_t ri = 0; ri < runs.size(); ++ri) {
            const auto& run = runs[ri];
            auto gen = [&](auto& self, size_t pos) -> std::vector<Opt> {
                if (pos == run.size()) return {{0, 0, 0, {}}};
                std::vector<Opt> res;
                int i0 = run[pos];
                for (auto o : self(self, pos + 1)) {
                    auto o1 = o; o1.act |= (1 << i0); o1.wa.push_back({i0, i0 + p}); res.push_back(o1);
                    auto o2 = o; o2.fn += 1; o2.act |= (1 << i0); o2.wa.push_back({i0, i0 + p - m}); res.push_back(o2);
                }
                for (size_t L = 2; pos + L <= run.size(); ++L) {
                    int d = run[pos];
                    Vec bs = {int(L / 2)};
                    if (L % 2 == 1) bs.push_back(int((L + 1) / 2));
                    for (int b : bs) {
                        int ch_L = 3 * b * (int(L) - b) + ((L == 4) ? 1 : 2);
                        for (auto o : self(self, pos + L)) {
                            o.fn += b; o.ch += ch_L;
                            for (int r0 = 0; r0 < b; ++r0) o.wa.push_back({d + r0, (d + int(L) - b + r0) + p - m});
                            for (int r0 = 0; r0 < int(L) - b; ++r0) o.wa.push_back({d + b + r0, (d + r0) + p});
                            res.push_back(std::move(o));
                        }
                    }
                }
                return res;
            };
            pr[ri] = gen(gen, 0);
        }
        std::array<int, 11> ws{};
        for (int i = 0; i < m; ++i) if (vr[i] != i) ws[i] = vr[i] + p - (vr[i] > i ? m : 0);
        int best = 999;
        auto dfs = [&](auto& self, size_t ri, int fn, int ch, int act) -> void {
            if (fn > fn_req || best <= B) return;
            if (ri == runs.size()) {
                if (fn != fn_req) return;
                std::array<int, 12> adj;
                int edges = get_adj(ws, adj);
                best = std::min(best, 3 * edges + ch + min_cover_cost(adj, m, act | mm));
                return;
            }
            for (const auto& o : pr[ri]) {
                for (auto [ii, vw] : o.wa) ws[ii] = vw;
                self(self, ri + 1, fn + o.fn, ch + o.ch, act | o.act);
                if (best <= B) return;
            }
        };
        dfs(dfs, 0, 0, 0, 0);
        if (best <= B) return 4;
    }
    return 5;
}

Vec canon_sym(const Vec& y) {
    int m = int(y.size());
    Vec best = y;
    auto td = [&](const Vec& a) {
        for (int r : {0, 1}) {
            Vec b(m);
            for (int i = 0; i < m; ++i) b[i] = r ? (m - 1 - a[m - 1 - i]) : a[i];
            for (int s = 0; s < m; ++s) {
                Vec c(m);
                for (int i = 0; i < m; ++i) c[i] = (b[(s + i) % m] - s + m) % m;
                if (c < best) best = c;
            }
        }
    };
    td(y);
    Vec iv(m);
    for (int i = 0; i < m; ++i) iv[y[i]] = i;
    td(iv);
    return best;
}

void step_dp_simd(const uint8_t* __restrict dp, uint8_t* __restrict nxt, int m, int pL, int pR, int sm) {
    const int N4 = 1 << (2 * m);
    std::fill(nxt, nxt + N4, uint8_t(99));
    bool sw = false;
    int pA = pL, pB = pR;
    if (pA > pB) { std::swap(pA, pB); sw = true; }
    const int S0 = 1 << (2 * pA), S1 = 1 << (2 * (pB - pA - 1)), S2 = 1 << (2 * (m - 1 - pB));
    const int stB = 4 * S0 * S1, stM = 4 * S0;
    for (int cL = 0; cL < 4; ++cL) {
        if (cL && !((sm >> pL) & 1)) continue;
        for (int cR = 0; cR < 4; ++cR) {
            if (cR && !((sm >> pR) & 1)) continue;
            int cA = sw ? cR : cL, cB = sw ? cL : cR;
            for (const auto& tr : trans2[cL][cR]) {
                int nA = sw ? tr.nb : tr.na, nB = sw ? tr.na : tr.nb;
                uint8_t cost = tr.cost;
                for (int i2 = 0; i2 < S2; ++i2) {
                    const uint8_t* s2 = dp + i2 * stB * 4 + cB * (S1 * stM) + cA * S0;
                    uint8_t*       d2 = nxt + i2 * stB * 4 + nB * (S1 * stM) + nA * S0;
                    for (int i1 = 0; i1 < S1; ++i1) {
                        const uint8_t* __restrict s = s2 + i1 * stM;
                        uint8_t*       __restrict d = d2 + i1 * stM;
                        for (int i0 = 0; i0 < S0; ++i0) { uint8_t v = uint8_t(s[i0] + cost); d[i0] = v < d[i0] ? v : d[i0]; }
                    }
                }
            }
        }
    }
}

void step_dp6(const uint8_t* __restrict dp, uint8_t* __restrict nxt, int k, int pL, int pR) {
    const int p6[8] = {1, 6, 36, 216, 1296, 7776, 46656, 279936};
    const int Nk = p6[k];
    std::fill(nxt, nxt + Nk, uint8_t(99));
    bool sw = false;
    int pA = pL, pB = pR;
    if (pA > pB) { std::swap(pA, pB); sw = true; }
    const int S0 = p6[pA], S1 = p6[pB - pA - 1], S2 = p6[k - 1 - pB];
    const int stB = 6 * S0 * S1, stM = 6 * S0;
    for (int cL = 0; cL < 6; ++cL)
        for (int cR = 0; cR < 6; ++cR) {
            int cA = sw ? cR : cL, cB = sw ? cL : cR;
            for (const auto& tr : trans6[cL][cR]) {
                int nA = sw ? tr.nb : tr.na, nB = sw ? tr.na : tr.nb;
                uint8_t cost = tr.cost;
                for (int i2 = 0; i2 < S2; ++i2) {
                    const uint8_t* s2 = dp + i2 * stB * 6 + cB * (S1 * stM) + cA * S0;
                    uint8_t*       d2 = nxt + i2 * stB * 6 + nB * (S1 * stM) + nA * S0;
                    for (int i1 = 0; i1 < S1; ++i1) {
                        const uint8_t* __restrict s = s2 + i1 * stM;
                        uint8_t*       __restrict d = d2 + i1 * stM;
                        for (int i0 = 0; i0 < S0; ++i0) { uint8_t v = uint8_t(s[i0] + cost); d[i0] = v < d[i0] ? v : d[i0]; }
                    }
                }
            }
        }
}

std::vector<std::pair<int, int>> linear_swaps(Vec cw, Vec who, int mode) {
    int k = int(cw.size());
    std::vector<std::pair<int, int>> seq;
    while (true) {
        bool ok = true;
        for (int i = 0; i < k; ++i) if (cw[i] != i) { ok = false; break; }
        if (ok) break;
        for (int r = 0; r < k - 1; ++r) {
            int s = (mode == 0) ? r : (k - 2 - r);
            if (cw[s] > cw[s + 1]) {
                seq.push_back({who[s], who[s + 1]});
                std::swap(cw[s], cw[s + 1]); std::swap(who[s], who[s + 1]);
                break;
            }
        }
    }
    return seq;
}

std::vector<std::pair<int, int>> ew(const int* wi, int m, int mode) {
    int cw[12], who[12];
    for (int i = 0; i < m; ++i) { cw[i] = wi[i]; who[i] = i; }
    std::vector<std::pair<int, int>> seq;
    while (true) {
        bool ok = true;
        for (int i = 0; i < m; ++i) if (cw[i] != i) { ok = false; break; }
        if (ok) break;
        for (int k = 0; k < m; ++k) {
            int s = (mode == 0) ? k : ((mode == 1) ? (m - 1 - k) : ((3 * int(seq.size()) + k) % m));
            int t = (s + 1) % m;
            bool inv = (s < m - 1) ? (cw[s] > cw[s + 1]) : (cw[m - 1] > cw[0] + m);
            if (inv) {
                seq.push_back({who[s], who[t]});
                if (s < m - 1) std::swap(cw[s], cw[t]);
                else { int wl = cw[m - 1] - m, wr = cw[0] + m; cw[m - 1] = wr; cw[0] = wl; }
                std::swap(who[s], who[t]);
                break;
            }
        }
    }
    return seq;
}

int pow6(int k) { int r = 1; for (int i = 0; i < k; ++i) r *= 6; return r; }

void compute_base_local(const Vec& v, int b, std::vector<uint8_t>& best) {
    int k = int(v.size()), Nk = pow6(k);
    best.assign(Nk, 99);
    if (k == 1) { if (b == 0 || b == 1) best[0] = 0; return; }
    if (k == 2) { int vc = (v[0] == 1) ? 1 : 0; std::copy(exact_tile2[vc][b], exact_tile2[vc][b] + 36, best.begin()); return; }
    if (k == 3) { Perm3 pv = {v[0], v[1], v[2]}; int vc = int(std::find(UNITS.begin(), UNITS.end(), pv) - UNITS.begin()); std::copy(exact_tile3[vc][b], exact_tile3[vc][b] + 216, best.begin()); return; }
    bool is_id = true;
    for (int i = 0; i < k; ++i) if (v[i] != i) is_id = false;
    if (is_id && (b == k / 2 || b == (k + 1) / 2)) {
        int base = 3 * b * (k - b);
        for (int st = 0; st < Nk; ++st) {
            int tmp = st, par = 0;
            for (int i = 0; i < k; ++i) { par ^= PAR6[tmp % 6]; tmp /= 6; }
            best[st] = uint8_t(base + par);
        }
        return;
    }
    if (is_id && k == 4 && (b == 1 || b == 3)) {
        for (int st = 0; st < Nk; ++st) {
            int tmp = st, par = 0;
            for (int i = 0; i < 4; ++i) { par ^= PAR6[tmp % 6]; tmp /= 6; }
            best[st] = uint8_t(par == 0 ? 13 : 12);
        }
    }
    if (k <= 6) {
        struct TwoStageCand { int swaps, min_deg; Vec f_dest; };
        std::vector<TwoStageCand> cands;
        int min_sw = 999;
        Vec perm(k); std::iota(perm.begin(), perm.end(), 0);
        do {
            int inv_f = 0, mw[6];
            for (int i = 0; i < k; ++i) { mw[perm[i]] = i; for (int j = i + 1; j < k; ++j) if (perm[i] > perm[j]) ++inv_f; }
            int bd[6], inv_b = 0;
            for (int p = 0; p < k; ++p) bd[p] = v[mw[(b + p) % k]];
            for (int p = 0; p < k; ++p) for (int q = p + 1; q < k; ++q) if (bd[p] > bd[q]) ++inv_b;
            int tot = inv_f + inv_b;
            if (tot <= min_sw) {
                if (tot < min_sw) { min_sw = tot; cands.clear(); }
                int deg[6]{};
                for (int i = 0; i < k; ++i) for (int j = i + 1; j < k; ++j) if (perm[i] > perm[j]) { deg[i]++; deg[j]++; }
                for (int p = 0; p < k; ++p) for (int q = p + 1; q < k; ++q) if (bd[p] > bd[q]) { deg[mw[(b + p) % k]]++; deg[mw[(b + q) % k]]++; }
                cands.push_back({tot, *std::min_element(deg, deg + k), perm});
            }
        } while (std::next_permutation(perm.begin(), perm.end()));
        std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) { return a.min_deg > b.min_deg; });
        if (cands.size() > 3) cands.resize(3);
        const int p6[7] = {1, 6, 36, 216, 1296, 7776, 46656};
        std::vector<uint8_t> dp(Nk), nxt(Nk);
        for (const auto& c : cands) {
            Vec who0(k); std::iota(who0.begin(), who0.end(), 0);
            Vec mw(k), bd(k), wb(k);
            for (int i = 0; i < k; ++i) mw[c.f_dest[i]] = i;
            for (int p = 0; p < k; ++p) { wb[p] = mw[(b + p) % k]; bd[p] = v[wb[p]]; }
            for (int mode : {0, 1}) {
                auto s1 = linear_swaps(c.f_dest, who0, mode), s2 = linear_swaps(bd, wb, mode);
                int bt = 3 * int(s1.size() + s2.size());
                std::fill(dp.begin(), dp.end(), 99); dp[0] = 0;
                for (auto [pL, pR] : s1) { step_dp6(dp.data(), nxt.data(), k, pL, pR); dp.swap(nxt); }
                for (auto [pL, pR] : s2) { step_dp6(dp.data(), nxt.data(), k, pL, pR); dp.swap(nxt); }
                for (int st = 0; st < Nk; ++st) {
                    int tmp = st, ws = 0;
                    for (int i = 0; i < k; ++i) { ws += inv6[tmp % 6] * p6[i]; tmp /= 6; }
                    if (bt + dp[ws] < best[st]) best[st] = uint8_t(bt + dp[ws]);
                }
            }
        }
    }
}

void register_key_recursive(const Vec& v, int b, std::set<std::pair<Vec, int>>& keys) {
    if (!keys.insert({v, b}).second) return;
    int k = int(v.size());
    if (k < 4) return;
    for (int j = 1; j < k; ++j) {
        bool ok = true;
        for (int i = 0; i < j; ++i) if (v[i] >= j) { ok = false; break; }
        if (!ok) continue;
        Vec vL(v.begin(), v.begin() + j), vR(k - j);
        for (int i = 0; i < k - j; ++i) vR[i] = v[j + i] - j;
        for (int bL = std::max(0, b - (k - j)); bL <= std::min(j, b); ++bL) {
            register_key_recursive(vL, bL, keys); register_key_recursive(vR, b - bL, keys);
        }
    }
    {
        bool inner_inv = true;
        for (int i = 1; i < k - 1; ++i) if (v[i] < 1 || v[i] >= k - 1) { inner_inv = false; break; }
        if (inner_inv) {
            Vec v_in(k - 2);
            for (int i = 0; i < k - 2; ++i) v_in[i] = v[1 + i] - 1;
            for (int b_h = std::max(0, b - (k - 2)); b_h <= std::min(2, b); ++b_h) register_key_recursive(v_in, b - b_h, keys);
        }
    }
    if (k >= 5) {
        int L = k - 3;
        for (int d_bin : {1, 2}) {
            bool inner_inv = true;
            for (int i = d_bin; i < d_bin + L; ++i) if (v[i] < d_bin || v[i] >= d_bin + L) { inner_inv = false; break; }
            if (!inner_inv) continue;
            Vec v_in(L);
            for (int i = 0; i < L; ++i) v_in[i] = v[d_bin + i] - d_bin;
            for (int b_h = std::max(0, b - L); b_h <= std::min(3, b); ++b_h) register_key_recursive(v_in, b - b_h, keys);
        }
    }
}

void propagate_composites_one(const Vec& v, int b, std::map<std::pair<Vec, int>, std::vector<uint8_t>>& memo6) {
    int k = int(v.size());
    if (k < 4) return;
    auto& best = memo6.at({v, b});
    for (int j = 1; j < k; ++j) {
        bool ok = true;
        for (int i = 0; i < j; ++i) if (v[i] >= j) { ok = false; break; }
        if (!ok) continue;
        Vec vL(v.begin(), v.begin() + j), vR(k - j);
        for (int i = 0; i < k - j; ++i) vR[i] = v[j + i] - j;
        int NL = pow6(j), NR = pow6(k - j);
        for (int bL = std::max(0, b - (k - j)); bL <= std::min(j, b); ++bL) {
            int bR = b - bL;
            auto itL = memo6.find({vL, bL}), itR = memo6.find({vR, bR});
            if (itL == memo6.end() || itR == memo6.end()) continue;
            int rect = 3 * (bL * (k - j - bR) + bR * (j - bL));
            const auto& pL = itL->second, &pR = itR->second;
            for (int sR = 0; sR < NR; ++sR) {
                if (pR[sR] >= 99) continue;
                int baseR = rect + pR[sR], offR = sR * NL;
                for (int sL = 0; sL < NL; ++sL) {
                    int tot = baseR + pL[sL];
                    if (tot < best[offR + sL]) best[offR + sL] = uint8_t(tot);
                }
            }
        }
    }
    {
        bool inner_inv = true;
        for (int i = 1; i < k - 1; ++i) if (v[i] < 1 || v[i] >= k - 1) { inner_inv = false; break; }
        if (inner_inv) {
            int vc = (v[0] == k - 1) ? 1 : 0;
            Vec v_in(k - 2);
            for (int i = 0; i < k - 2; ++i) v_in[i] = v[1 + i] - 1;
            int Nin = pow6(k - 2);
            for (int b_h = std::max(0, b - (k - 2)); b_h <= std::min(2, b); ++b_h) {
                int b_in = b - b_h;
                auto itin = memo6.find({v_in, b_in});
                if (itin == memo6.end()) continue;
                int cross = 3 * (b_h * (k - 2 - b_in) + b_in * (2 - b_h));
                const auto& pin = itin->second;
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int uk = 0; uk < 6; ++uk) {
                        int ch = best_cut2[vc][b_h][u0 + 6 * uk];
                        if (ch >= 99) continue;
                        int base_hk = cross + ch, hi = uk * (6 * Nin);
                        for (int sin = 0; sin < Nin; ++sin) {
                            int tot = base_hk + pin[sin], idx = hi + sin * 6 + u0;
                            if (tot < best[idx]) best[idx] = uint8_t(tot);
                        }
                    }
            }
        }
    }
    if (k >= 5) {
        int L = k - 3, Nin = pow6(L);
        for (int d_bin : {1, 2}) {
            bool inner_inv = true;
            for (int i = d_bin; i < d_bin + L; ++i) if (v[i] < d_bin || v[i] >= d_bin + L) { inner_inv = false; break; }
            if (!inner_inv) continue;
            int hpos[3], hc = 0;
            for (int i = 0; i < k; ++i) if (i < d_bin || i >= d_bin + L) hpos[hc++] = i;
            Perm3 vh;
            for (int q = 0; q < 3; ++q) { int raw = v[hpos[q]]; vh[q] = (raw < d_bin) ? raw : (raw - L); }
            int vc = int(std::find(UNITS.begin(), UNITS.end(), vh) - UNITS.begin());
            Vec v_in(L);
            for (int i = 0; i < L; ++i) v_in[i] = v[d_bin + i] - d_bin;
            for (int b_h = std::max(0, b - L); b_h <= std::min(3, b); ++b_h) {
                int b_in = b - b_h;
                auto itin = memo6.find({v_in, b_in});
                if (itin == memo6.end()) continue;
                int cross = 3 * (b_h * (L - b_in) + b_in * (3 - b_h));
                const auto& pin = itin->second;
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2) {
                            int ch = best_cut3[vc][b_h][d_bin - 1][u0 + 6 * u1 + 36 * u2];
                            if (ch >= 99) continue;
                            int base_hk = cross + ch;
                            for (int sin = 0; sin < Nin; ++sin) {
                                int tot = base_hk + pin[sin];
                                int idx = (d_bin == 1) ? (u0 + 6 * sin + (6 * Nin) * (u1 + 6 * u2))
                                                       : (u0 + 6 * u1 + 36 * sin + (36 * Nin) * u2);
                                if (tot < best[idx]) best[idx] = uint8_t(tot);
                            }
                        }
            }
        }
    }
}

void compute_fast_cov4(const Vec& y0, int m, int B, int max_plans, int min_rem,
                       std::vector<uint8_t>& cov, std::vector<uint8_t>& dp, std::vector<uint8_t>& nxt, int& rem) {
    int N4 = 1 << (2 * m);
    std::fill(cov.begin(), cov.begin() + N4, 0);
    rem = N4;
    if (max_plans > 0) {
        int plo = std::max(2, (m - 3) / 2), phi = std::min(m - 2, (m + 3) / 2);
        for (int p = plo; p <= phi && rem > 0; ++p) {
            int origin = -1;
            for (int i = 0; i < m; ++i) if ((y0[i] - p + m) % m != i) { origin = i; break; }
            if (origin == -1) continue;
            int y_rot[12], v_rot[12], r_pos = 0, mov_mask = 0;
            Vec F_rot;
            for (int i = 0; i < m; ++i) {
                y_rot[i] = (y0[(origin + i) % m] - origin + m) % m;
                v_rot[i] = (y_rot[i] - p + m) % m;
                if (v_rot[i] == i) F_rot.push_back(i);
                else { mov_mask |= (1 << i); if (v_rot[i] > i) ++r_pos; }
            }
            int f_neg = p - r_pos;
            if (f_neg < 0 || f_neg > int(F_rot.size())) continue;
            std::vector<Vec> runs;
            for (int x : F_rot) {
                if (runs.empty() || x != runs.back().back() + 1) runs.push_back({x});
                else runs.back().push_back(x);
            }
            struct TileSpec { int d, L, b; };
            struct RunOpt { int fn, base_ch; std::vector<std::pair<int, int>> w_ass; std::vector<TileSpec> tiles; };
            std::vector<std::vector<RunOpt>> per_run(runs.size());
            for (size_t ri = 0; ri < runs.size(); ++ri) {
                const auto& run = runs[ri];
                auto gen = [&](auto& self, size_t pos) -> std::vector<RunOpt> {
                    if (pos == run.size()) return {{0, 0, {}, {}}};
                    std::vector<RunOpt> res;
                    int i0 = run[pos];
                    for (auto o : self(self, pos + 1)) {
                        auto o1 = o; o1.w_ass.push_back({i0, i0 + p}); o1.base_ch += 2; res.push_back(std::move(o1));
                        auto o2 = o; o2.fn += 1; o2.w_ass.push_back({i0, i0 + p - m}); o2.base_ch += 2; res.push_back(std::move(o2));
                    }
                    for (size_t L = 2; pos + L <= run.size(); ++L) {
                        int d = run[pos];
                        Vec bs = {int(L / 2)};
                        if (L % 2 == 1) bs.push_back(int((L + 1) / 2));
                        if (L == 4) { bs.push_back(1); bs.push_back(3); }
                        for (int b : bs) {
                            int approx = 3 * b * (int(L) - b) + 1;
                            for (auto o : self(self, pos + L)) {
                                o.fn += b; o.base_ch += approx;
                                for (int r0 = 0; r0 < b; ++r0) o.w_ass.push_back({d + r0, (d + int(L) - b + r0) + p - m});
                                for (int r0 = 0; r0 < int(L) - b; ++r0) o.w_ass.push_back({d + b + r0, (d + r0) + p});
                                o.tiles.push_back({d, int(L), b});
                                res.push_back(std::move(o));
                            }
                        }
                    }
                    return res;
                };
                per_run[ri] = gen(gen, 0);
            }
            struct Plan { int score; bool all_mov_active; int w_star[12]; std::vector<TileSpec> tiles; };
            std::vector<Plan> plans;
            Plan cur{};
            for (int i = 0; i < m; ++i) if (v_rot[i] != i) cur.w_star[i] = v_rot[i] + p - (v_rot[i] > i ? m : 0);
            auto dfs = [&](auto& self, size_t ri, int fn, int approx_ch) -> void {
                if (fn > f_neg) return;
                if (ri == runs.size()) {
                    if (fn != f_neg || cur.tiles.empty()) return;
                    int in_t = 0;
                    for (auto ts : cur.tiles) for (int r0 = 0; r0 < ts.L; ++r0) in_t |= (1 << (ts.d + r0));
                    int edges = 0, act_deg[12]{};
                    for (int i = 0; i < m; ++i)
                        for (int j = i + 1; j < m; ++j)
                            if (cur.w_star[i] > cur.w_star[j] || cur.w_star[j] > cur.w_star[i] + m) {
                                ++edges;
                                if (!((in_t >> i) & 1) && !((in_t >> j) & 1)) { act_deg[i]++; act_deg[j]++; }
                            }
                    if (3 * edges > B) return;
                    bool ok_mov = true;
                    for (int i = 0; i < m; ++i) if (((mov_mask >> i) & 1) && act_deg[i] == 0) ok_mov = false;
                    cur.score = 3 * edges + approx_ch;
                    cur.all_mov_active = ok_mov;
                    plans.push_back(cur);
                    return;
                }
                for (const auto& o : per_run[ri]) {
                    for (auto [ii, vw] : o.w_ass) cur.w_star[ii] = vw;
                    size_t old_sz = cur.tiles.size();
                    cur.tiles.insert(cur.tiles.end(), o.tiles.begin(), o.tiles.end());
                    self(self, ri + 1, fn + o.fn, approx_ch + o.base_ch);
                    cur.tiles.resize(old_sz);
                }
            };
            dfs(dfs, 0, 0, 0);
            std::sort(plans.begin(), plans.end(), [](const Plan& a, const Plan& b) { return a.score < b.score; });
            std::vector<Plan> chosen;
            int ca = 0, cm = 0;
            for (const auto& pl : plans) {
                if (pl.all_mov_active && cm < 14) { chosen.push_back(pl); ++cm; }
                else if (!pl.all_mov_active && ca < 4) { chosen.push_back(pl); ++ca; }
            }
            for (const auto& pl : chosen) {
                if (rem == 0) break;
                auto seq = ew(pl.w_star, m, 0);
                int base_turns = 3 * int(seq.size());
                if (base_turns > B) continue;
                std::fill(dp.begin(), dp.begin() + N4, 99); dp[0] = 0; int seen_m = 0;
                for (auto [pL, pR] : seq) { step_dp_simd(dp.data(), nxt.data(), m, pL, pR, seen_m); seen_m |= (1 << pL) | (1 << pR); dp.swap(nxt); }
                int in_tile_rot = 0;
                for (auto ts : pl.tiles) for (int r0 = 0; r0 < ts.L; ++r0) in_tile_rot |= (1 << (ts.d + r0));
                for (int st0 = 0; st0 < N4; ++st0) {
                    if (cov[st0]) continue;
                    int st_act_rot = 0;
                    for (int i = 0; i < m; ++i) {
                        if ((in_tile_rot >> i) & 1) continue;
                        st_act_rot |= (((st0 >> (2 * ((origin + i) % m))) & 3) << (2 * i));
                    }
                    int tot = base_turns + dp[st_act_rot];
                    if (tot > B) continue;
                    for (auto ts : pl.tiles) {
                        if (ts.L == 2) {
                            int c0 = (st0 >> (2 * ((origin + ts.d) % m))) & 3;
                            int c1 = (st0 >> (2 * ((origin + ts.d + 1) % m))) & 3;
                            tot += tile2_cost4[ts.b][c0][c1];
                        } else if (ts.L == 3) {
                            int c0 = (st0 >> (2 * ((origin + ts.d) % m))) & 3;
                            int c1 = (st0 >> (2 * ((origin + ts.d + 1) % m))) & 3;
                            int c2 = (st0 >> (2 * ((origin + ts.d + 2) % m))) & 3;
                            tot += tile3_cost4[ts.b][c0][c1][c2];
                        } else {
                            int par = 0;
                            for (int r0 = 0; r0 < ts.L; ++r0) par ^= PAR4[(st0 >> (2 * ((origin + ts.d + r0) % m))) & 3];
                            int bt = 3 * ts.b * (ts.L - ts.b);
                            if (4 <= ts.L && ts.L <= 7 && (ts.b == ts.L / 2 || ts.b == (ts.L + 1) / 2)) tot += bt + par;
                            else if (ts.L == 4 && (ts.b == 1 || ts.b == 3)) tot += (par == 0) ? 13 : 12;
                            else tot += bt + ((par == 0) ? 2 : 1);
                        }
                    }
                    if (tot <= B) { cov[st0] = 1; --rem; }
                }
            }
        }
    }
    if (rem > min_rem) {
        int r[12], hist[12]{}, sum = 0;
        for (int i = 0; i < m; ++i) { r[i] = (y0[i] + m - i) % m; sum += r[i]; hist[r[i]]++; }
        int qt = sum / m, cut = m - 1;
        while (cut > 0 && hist[cut] <= qt) qt -= hist[cut--];
        int ft = 0;
        for (int i = 0; i < m; ++i) if (r[i] == cut) ++ft;
        Vec sel(ft, 0);
        for (int i = 0; i < qt; ++i) sel[ft - 1 - i] = 1;
        int tries = 0, max_tr = (max_plans > 0) ? 1 : 6, max_md = (max_plans > 0) ? 1 : 3;
        do {
            int w[12], ti = 0;
            for (int i = 0; i < m; ++i) { int d = r[i]; if (d > cut) d -= m; else if (d == cut && sel[ti++]) d -= m; w[i] = i + d; }
            for (int mode = 0; mode < max_md && rem > min_rem; ++mode) {
                auto seq = ew(w, m, mode);
                int mex = B - 3 * int(seq.size());
                if (mex < 0) continue;
                std::fill(dp.begin(), dp.begin() + N4, 99); dp[0] = 0; int sm = 0;
                for (auto [pL, pR] : seq) { step_dp_simd(dp.data(), nxt.data(), m, pL, pR, sm); sm |= (1 << pL) | (1 << pR); dp.swap(nxt); }
                for (int st = 0; st < N4; ++st) if (!cov[st] && dp[st] <= mex) { cov[st] = 1; --rem; }
            }
        } while (rem > min_rem && ++tries < max_tr && std::next_permutation(sel.begin(), sel.end()));
    }
}

int circ_d2(const Vec& p) {
    int n = int(p.size()), sum = 0;
    Vec r(n), idx(n);
    for (int i = 0; i < n; ++i) { r[i] = (p[i] - i + n) % n; sum += r[i]; idx[i] = i; }
    int q = sum / n;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return r[a] > r[b]; });
    Vec w(n);
    for (int i = 0; i < n; ++i) w[i] = i + r[i];
    for (int i = 0; i < q; ++i) w[idx[i]] -= n;
    int inv = 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (w[i] > w[j]) inv += (w[i] - w[j] + n - 1) / n;
            else if (w[j] > w[i] + n) inv += (w[j] - w[i] - 1) / n;
        }
    return inv;
}

int perm_parity(const Vec& p) {
    int n = int(p.size()), cyc = 0;
    std::vector<uint8_t> vis(n, 0);
    for (int i = 0; i < n; ++i) if (!vis[i]) {
        ++cyc;
        for (int cur = i; !vis[cur]; cur = p[cur]) vis[cur] = 1;
    }
    return (n - cyc) & 1;
}

} // namespace

int main(int argc, char** argv) {
    auto t_start = std::chrono::steady_clock::now();
    std::string cert_path = (argc >= 2) ? argv[1] : "eleven_bin_certificates.txt";
    const unsigned n_threads = std::max(1u, std::min(12u, std::thread::hardware_concurrency()));

    // ==================== [1/6] Local Algebra, Cut Envelopes & SeedTile Replay ====================
    auto [rep_cut2, rep_cut3] = init_and_verify_local_tables();
    std::vector<SeedTile> seeds;
    uint64_t replayed_k4 = 0;
    {
        std::ifstream sin(cert_path);
        if (!sin.good()) {
            std::cerr << "ERROR: cannot open certificate file: " << cert_path << "\n";
            return 1;
        }
        std::string line;
        while (std::getline(sin, line)) {
            if (line.empty() || line[0] == '#') continue;
            Vec vals;
            size_t pos = 0;
            while (pos < line.size()) {
                while (pos < line.size() && line[pos] == ' ') ++pos;
                if (pos >= line.size()) break;
                size_t nxt = line.find(' ', pos);
                vals.push_back(std::stoi(line.substr(pos, nxt - pos)));
                if (nxt == std::string::npos) break;
                pos = nxt + 1;
            }
            assert(vals.size() >= 4);
            int n = vals[0], e = vals[1], lf = vals[2], lb = vals[3];
            assert(int(vals.size()) == 4 + n + lf + lb);
            SeedTile st{Vec(vals.begin() + 4, vals.begin() + 4 + n), e,
                        Vec(vals.begin() + 4 + n, vals.begin() + 4 + n + lf),
                        Vec(vals.begin() + 4 + n + lf, vals.end())};
            auto eqs = klein4_equivalents(st);
            replayed_k4 += eqs.size();
            seeds.push_back(std::move(st));
        }
    }
    std::cout << "[1/6] Verified 6/9-site BFS tables, 4-class quotient algebra, universal cycle/path/relay bounds,\n"
              << "      " << (rep_cut2 + rep_cut3) << " cut-preserving 6/9-site words, and physically replayed all "
              << seeds.size() << " SeedTiles (" << replayed_k4 << " Klein-4 images) from " << cert_path << ".\n";

    // ==================== [2/6] Exhaustive S_11 = 39,916,800 Coarse Scan ====================
    std::vector<std::pair<Vec, int>> reps206;
    {
        struct PrefixRes {
            uint64_t stage_cnt[6]{};
            uint64_t labeled_full_range = 0;
            uint64_t layer_orbits[31]{};
            std::vector<std::pair<Vec, int>> rem_orbits;
        };
        std::vector<std::pair<int, int>> tasks;
        for (int a = 0; a < 11; ++a)
            for (int b = 0; b < 11; ++b) if (b != a) tasks.push_back({a, b});
        std::vector<PrefixRes> pres(tasks.size());
        std::atomic<size_t> nxt_t{0};
        std::vector<std::thread> pool;
        for (unsigned tid = 0; tid < n_threads; ++tid) pool.emplace_back([&]() {
            while (true) {
                size_t ti = nxt_t.fetch_add(1);
                if (ti >= tasks.size()) break;
                auto [a0, b0] = tasks[ti];
                std::array<int, 11> y;
                y[0] = a0; y[1] = b0;
                int k = 2;
                for (int v = 0; v < 11; ++v) if (v != a0 && v != b0) y[k++] = v;
                auto& pr = pres[ti];
                do {
                    // Check labeled full-range count? Fast check on canonical cyclic orbit + orbit size!
                    int stab = 1;
                    bool is_min = true;
                    for (int s = 1; s < 11; ++s) {
                        int cmp = 0;
                        for (int i = 0; i < 11; ++i) {
                            int v = (y[(s + i) % 11] - s + 11) % 11;
                            if (v != y[i]) { cmp = (v < y[i]) ? -1 : 1; break; }
                        }
                        if (cmp < 0) { is_min = false; break; }
                        if (cmp == 0) ++stab;
                    }
                    if (!is_min) continue;
                    pr.stage_cnt[0]++;
                    int tv = 0;
                    int stg = classify_s11_orbit(y, tv);
                    pr.stage_cnt[stg]++;
                    if (stg >= 2) {
                        pr.layer_orbits[tv]++;
                        pr.labeled_full_range += (11 / stab);
                    }
                    if (stg == 5) pr.rem_orbits.push_back({Vec(y.begin(), y.end()), tv});
                } while (std::next_permutation(y.begin() + 2, y.end()));
            }
        });
        for (auto& th : pool) th.join();

        uint64_t sc[6]{}, lab_fr = 0, layers[31]{};
        std::vector<std::pair<Vec, int>> orbits688;
        for (auto& pr : pres) {
            for (int i = 0; i < 6; ++i) sc[i] += pr.stage_cnt[i];
            lab_fr += pr.labeled_full_range;
            for (int t = 0; t <= 30; ++t) layers[t] += pr.layer_orbits[t];
            for (auto& o : pr.rem_orbits) orbits688.push_back(std::move(o));
        }
        std::sort(orbits688.begin(), orbits688.end());

        uint64_t tot_orb    = sc[0];
        uint64_t after_600  = tot_orb - sc[1];
        uint64_t after_cov  = after_600 - sc[2];
        uint64_t after_pre  = after_cov - sc[3];
        uint64_t after_runs = after_pre - sc[4];

        assert(tot_orb    == 3628810ULL);
        assert(after_600  == 431448ULL && lab_fr == 4745868ULL);
        const uint64_t EXP_LAYERS[9] = {183336, 131302, 74486, 31440, 9060, 1630, 182, 10, 2};
        for (int i = 0; i < 9; ++i) assert(layers[22 + i] == EXP_LAYERS[i]);
        assert(after_pre  == 1836ULL);
        assert(after_runs == 688ULL && sc[5] == 688ULL && orbits688.size() == 688ULL);

        int rem_by_t[31]{}, cls_by_t[31]{};
        std::map<Vec, int> rep_index;
        for (const auto& [y, tv] : orbits688) {
            rem_by_t[tv]++;
            Vec c = canon_sym(y);
            if (rep_index.find(c) == rep_index.end()) {
                rep_index[c] = int(reps206.size());
                reps206.push_back({c, tv});
                cls_by_t[tv]++;
            }
            // Explicitly verify an element of the 44-element symmetry group maps y -> c!
            bool mapped = false;
            Vec y_inv(11);
            for (int i = 0; i < 11; ++i) y_inv[y[i]] = i;
            for (const Vec& base : {y, y_inv})
                for (int r : {0, 1})
                    for (int s = 0; s < 11; ++s) {
                        Vec img(11);
                        for (int i = 0; i < 11; ++i) {
                            int br = r ? (10 - base[10 - ((s + i) % 11)]) : base[(s + i) % 11];
                            img[i] = (br - (r ? 0 : s) + 11) % 11;
                        }
                        if (r) {
                            Vec b(11);
                            for (int i = 0; i < 11; ++i) b[i] = 10 - base[10 - i];
                            for (int i = 0; i < 11; ++i) img[i] = (b[(s + i) % 11] - s + 11) % 11;
                        }
                        if (img == c) mapped = true;
                    }
            assert(mapped);
        }
        assert(rem_by_t[27] == 502 && rem_by_t[28] == 176 && rem_by_t[29] == 10);
        assert(reps206.size() == 206 && cls_by_t[27] == 143 && cls_by_t[28] == 58 && cls_by_t[29] == 5);

        std::cout << "[2/6] Verified exact S_11 coarse-orbit funnel across all 39,916,800 permutations:\n"
                  << "      " << tot_orb << " -> " << after_600 << " (full-range layers t=22..30 verified) -> "
                  << after_cov << " -> " << after_pre << " -> " << after_runs
                  << " cyclic orbits (502 + 176 + 10) -> " << reps206.size() << " symmetry classes (143 + 58 + 5).\n";
    }

    // ==================== [3/6] Complete Certification of All 206 Residual Classes ====================
    {
        const int m = 11, B = 92, N4 = 1 << 22;
        const std::vector<int> EXP4[4] = {{0}, {1, 2}, {3, 4}, {5}};
        std::set<std::pair<Vec, int>> keys;
        for (const auto& [y, tv] : reps206) {
            (void)tv;
            for (int p = 4; p <= 7; ++p)
                for (int s = 0; s < m; ++s) {
                    int vp[11];
                    for (int i = 0; i < m; ++i) vp[i] = (y[(s + i) % m] - s - p + 2 * m) % m;
                    for (int kL = 2; kL <= m - 2; ++kL) {
                        int kR = m - kL;
                        if (kL > 7 || kR > 7) continue;
                        bool ok = true;
                        for (int i = 0; i < kL; ++i) if (vp[i] >= kL) ok = false;
                        if (!ok) continue;
                        Vec vL(vp, vp + kL), vR(kR);
                        for (int i = 0; i < kR; ++i) vR[i] = vp[kL + i] - kL;
                        for (int bL = std::max(0, p - kR); bL <= std::min(kL, p); ++bL) {
                            int bR = p - bL, rect = 3 * (bL * (kR - bR) + bR * (kL - bL));
                            if (rect > B - 16) continue;
                            register_key_recursive(vL, bL, keys); register_key_recursive(vR, bR, keys);
                        }
                    }
                    Vec cuts = {0};
                    int mx = -1; bool ok = true;
                    for (int i = 0; i < m; ++i) {
                        if (vp[i] < cuts.back()) { ok = false; break; }
                        mx = std::max(mx, vp[i]);
                        if (mx == i) cuts.push_back(i + 1);
                    }
                    if (!ok || cuts.size() < 4) continue;
                    for (size_t i1 = 1; i1 + 2 < cuts.size(); ++i1)
                        for (size_t i2 = i1 + 1; i2 + 1 < cuts.size(); ++i2) {
                            int c1 = cuts[i1], c2 = cuts[i2], k0 = c1, k1 = c2 - c1, k2 = m - c2;
                            if (k0 > 6 || k1 > 6 || k2 > 6) continue;
                            Vec v0(vp, vp + c1), v1(k1), v2(k2);
                            for (int i = 0; i < k1; ++i) v1[i] = vp[c1 + i] - c1;
                            for (int i = 0; i < k2; ++i) v2[i] = vp[c2 + i] - c2;
                            for (int b0 = 0; b0 <= std::min(k0, p); ++b0)
                                for (int b1 = std::max(0, p - b0 - k2); b1 <= std::min(k1, p - b0); ++b1) {
                                    int b2 = p - b0 - b1, a0 = k0 - b0, a1 = k1 - b1, a2 = k2 - b2;
                                    int rect = 3 * (a0 * (b1 + b2) + a1 * b2 + b0 * (a1 + a2) + b1 * a2);
                                    if (rect > B - 9) continue;
                                    register_key_recursive(v0, b0, keys);
                                    register_key_recursive(v1, b1, keys);
                                    register_key_recursive(v2, b2, keys);
                                }
                        }
                }
        }
        std::vector<std::pair<Vec, int>> key_list(keys.begin(), keys.end());
        std::vector<std::vector<uint8_t>> base_locals(key_list.size());
        {
            std::atomic<size_t> nxt_k{0};
            std::vector<std::thread> pool;
            for (unsigned tid = 0; tid < n_threads; ++tid) pool.emplace_back([&]() {
                while (true) {
                    size_t ki = nxt_k.fetch_add(1);
                    if (ki >= key_list.size()) break;
                    compute_base_local(key_list[ki].first, key_list[ki].second, base_locals[ki]);
                }
            });
            for (auto& th : pool) th.join();
        }
        std::map<std::pair<Vec, int>, std::vector<uint8_t>> memo6;
        for (size_t ki = 0; ki < key_list.size(); ++ki) memo6.emplace(key_list[ki], std::move(base_locals[ki]));

        struct CutHostEntry { int cut_mask, len; };
        std::map<std::tuple<Vec, int, Vec>, std::vector<CutHostEntry>> cut_hosts;
        for (const auto& st : seeds) {
            for (const auto& eq : klein4_equivalents(st)) {
                int k = int(eq.sigma.size()) / 3, b = eq.e / 3, code = 0, p6k = 1;
                Vec v(k), uvec(k);
                for (int bi = 0; bi < k; ++bi) {
                    v[bi] = eq.sigma[3 * bi] / 3;
                    Perm3 up = {eq.sigma[3 * bi] % 3, eq.sigma[3 * bi + 1] % 3, eq.sigma[3 * bi + 2] % 3};
                    int ui = int(std::find(UNITS.begin(), UNITS.end(), up) - UNITS.begin());
                    uvec[bi] = ui; code += ui * p6k; p6k *= 6;
                }
                int len = int(eq.front.size() + eq.back.size());
                auto it = memo6.find({v, b});
                if (it != memo6.end() && len < it->second[code]) it->second[code] = uint8_t(len);
                int cmask = 0;
                for (int d = 1; d < k; ++d) if (common_cut(eq, 3 * d)) cmask |= (1 << d);
                if (cmask != 0) cut_hosts[{v, b, uvec}].push_back({cmask, len});
            }
        }
        for (int pk = 4; pk <= 7; ++pk)
            for (auto& kv : memo6)
                if (int(kv.first.first.size()) == pk) propagate_composites_one(kv.first.first, kv.first.second, memo6);

        struct Sp2 { int s, kL, rect; const std::vector<uint8_t>* pL; const std::vector<uint8_t>* pR; };
        struct Sp3 { int s, k0, k1, k2, rect; const std::vector<uint8_t>* p0; const std::vector<uint8_t>* p1; const std::vector<uint8_t>* p2; };
        struct CutSp { int s, p, kL, vcS, kh, req_cm; Vec keep; std::vector<std::pair<int, int>> blks; Vec vB, vh; };
        struct PS { std::vector<Sp2> s2; std::vector<Sp3> s3; std::vector<CutSp> cs; bool preskip_ok = false; };

        auto build_ps = [&](const Vec& y) -> PS {
            PS ps;
            for (int p = 4; p <= 7; ++p)
                for (int s = 0; s < m; ++s) {
                    int vp[11];
                    for (int i = 0; i < m; ++i) vp[i] = (y[(s + i) % m] - s - p + 2 * m) % m;
                    for (int kL = 2; kL <= m - 2; ++kL) {
                        int kR = m - kL;
                        bool ok = true;
                        for (int i = 0; i < kL; ++i) if (vp[i] >= kL) { ok = false; break; }
                        if (!ok) continue;
                        if (kL <= 7 && kR <= 7) {
                            Vec vL(vp, vp + kL), vR(kR);
                            for (int i = 0; i < kR; ++i) vR[i] = vp[kL + i] - kL;
                            std::vector<Sp2> grp;
                            for (int bL = std::max(0, p - kR); bL <= std::min(kL, p); ++bL) {
                                int bR = p - bL, rect = 3 * (bL * (kR - bR) + bR * (kL - bL));
                                auto itL = memo6.find({vL, bL}), itR = memo6.find({vR, bR});
                                if (itL != memo6.end() && itR != memo6.end()) {
                                    Sp2 cur_sp{s, kL, rect, &itL->second, &itR->second};
                                    ps.s2.push_back(cur_sp);
                                    grp.push_back(cur_sp);
                                }
                            }
                            // Exact tuple-grouped multi-bL pre-check across S_3^{kL} x S_3^{kR}
                            if (!ps.preskip_ok && !grp.empty() && grp.size() <= 8) {
                                int r = int(grp.size()), NL = pow6(kL), NR = pow6(kR);
                                std::vector<uint64_t> uL(NL, 0), uR(NR, 0);
                                for (int j = 0; j < r; ++j) {
                                    const auto& aL = *grp[j].pL;
                                    for (int i = 0; i < NL; ++i) uL[i] |= (uint64_t(aL[i]) << (8 * j));
                                    const auto& aR = *grp[j].pR;
                                    for (int i = 0; i < NR; ++i) uR[i] |= (uint64_t(aR[i]) << (8 * j));
                                }
                                std::sort(uL.begin(), uL.end()); uL.erase(std::unique(uL.begin(), uL.end()), uL.end());
                                std::sort(uR.begin(), uR.end()); uR.erase(std::unique(uR.begin(), uR.end()), uR.end());
                                bool all_ok = true;
                                for (uint64_t tL : uL) {
                                    for (uint64_t tR : uR) {
                                        bool hit = false;
                                        for (int j = 0; j < r; ++j)
                                            if (grp[j].rect + int((tL >> (8 * j)) & 0xFF) + int((tR >> (8 * j)) & 0xFF) <= B) {
                                                hit = true; break;
                                            }
                                        if (!hit) { all_ok = false; break; }
                                    }
                                    if (!all_ok) break;
                                }
                                if (all_ok) ps.preskip_ok = true;
                            }
                        }
                        if (kL == 2 || kL == 9) {
                            Vec vS, vB;
                            if (kL == 2) { vS = {vp[0], vp[1]}; for (int i = 0; i < 9; ++i) vB.push_back(vp[2 + i] - 2); }
                            else         { for (int i = 0; i < 9; ++i) vB.push_back(vp[i]); vS = {vp[9] - 9, vp[10] - 9}; }
                            int vcS = (vS[0] == 1) ? 1 : 0;
                            std::vector<std::vector<std::pair<int, int>>> cands_sub;
                            for (int a = 1; a <= 5; ++a) if (vB[a] == a && vB[a + 1] == a + 1 && vB[a + 2] == a + 2) cands_sub.push_back({{a, 3}});
                            Vec subs2;
                            for (int a = 1; a <= 6; ++a) if (std::min(vB[a], vB[a + 1]) == a && std::max(vB[a], vB[a + 1]) == a + 1) subs2.push_back(a);
                            for (size_t i1 = 0; i1 < subs2.size(); ++i1) {
                                cands_sub.push_back({{subs2[i1], 2}});
                                for (size_t i2 = i1 + 1; i2 < subs2.size(); ++i2)
                                    if (subs2[i2] >= subs2[i1] + 2) cands_sub.push_back({{subs2[i1], 2}, {subs2[i2], 2}});
                            }
                            for (const auto& blks : cands_sub) {
                                int rem_m = 0;
                                for (auto [a, L] : blks) for (int j = a; j < a + L; ++j) rem_m |= (1 << j);
                                Vec keep;
                                for (int j = 0; j < 9; ++j) if (!((rem_m >> j) & 1)) keep.push_back(j);
                                int kh = int(keep.size());
                                Vec vals;
                                for (int j : keep) vals.push_back(vB[j]);
                                Vec svals = vals; std::sort(svals.begin(), svals.end());
                                Vec vh(kh);
                                for (int q = 0; q < kh; ++q) vh[q] = int(std::find(svals.begin(), svals.end(), vals[q]) - svals.begin());
                                int req_cm = 0, rem_so_far = 0;
                                for (auto [a, L] : blks) { req_cm |= (1 << (a - rem_so_far)); rem_so_far += L; }
                                ps.cs.push_back({s, p, kL, vcS, kh, req_cm, keep, blks, vB, vh});
                            }
                        }
                    }
                    Vec cuts = {0};
                    int mx = -1; bool ok = true;
                    for (int i = 0; i < m; ++i) {
                        if (vp[i] < cuts.back()) { ok = false; break; }
                        mx = std::max(mx, vp[i]);
                        if (mx == i) cuts.push_back(i + 1);
                    }
                    if (!ok || cuts.size() < 4) continue;
                    for (size_t i1 = 1; i1 + 2 < cuts.size(); ++i1)
                        for (size_t i2 = i1 + 1; i2 + 1 < cuts.size(); ++i2) {
                            int c1 = cuts[i1], c2 = cuts[i2], k0 = c1, k1 = c2 - c1, k2 = m - c2;
                            if (k0 > 6 || k1 > 6 || k2 > 6) continue;
                            Vec v0(vp, vp + c1), v1(k1), v2(k2);
                            for (int i = 0; i < k1; ++i) v1[i] = vp[c1 + i] - c1;
                            for (int i = 0; i < k2; ++i) v2[i] = vp[c2 + i] - c2;
                            std::vector<Sp3> grp3;
                            for (int b0 = 0; b0 <= std::min(k0, p); ++b0)
                                for (int b1 = std::max(0, p - b0 - k2); b1 <= std::min(k1, p - b0); ++b1) {
                                    int b2 = p - b0 - b1, a0 = k0 - b0, a1 = k1 - b1, a2 = k2 - b2;
                                    int rect = 3 * (a0 * (b1 + b2) + a1 * b2 + b0 * (a1 + a2) + b1 * a2);
                                    auto it0 = memo6.find({v0, b0}), it1 = memo6.find({v1, b1}), it2 = memo6.find({v2, b2});
                                    if (it0 != memo6.end() && it1 != memo6.end() && it2 != memo6.end()) {
                                        Sp3 cur_s3{s, k0, k1, k2, rect, &it0->second, &it1->second, &it2->second};
                                        ps.s3.push_back(cur_s3);
                                        grp3.push_back(cur_s3);
                                    }
                                }
                            if (!ps.preskip_ok && !grp3.empty() && grp3.size() <= 8) {
                                int r = int(grp3.size()), N0 = pow6(k0), N1 = pow6(k1), N2 = pow6(k2);
                                std::vector<uint64_t> u0(N0, 0), u1(N1, 0), u2(N2, 0);
                                for (int j = 0; j < r; ++j) {
                                    for (int i = 0; i < N0; ++i) u0[i] |= (uint64_t((*grp3[j].p0)[i]) << (8 * j));
                                    for (int i = 0; i < N1; ++i) u1[i] |= (uint64_t((*grp3[j].p1)[i]) << (8 * j));
                                    for (int i = 0; i < N2; ++i) u2[i] |= (uint64_t((*grp3[j].p2)[i]) << (8 * j));
                                }
                                std::sort(u0.begin(), u0.end()); u0.erase(std::unique(u0.begin(), u0.end()), u0.end());
                                std::sort(u1.begin(), u1.end()); u1.erase(std::unique(u1.begin(), u1.end()), u1.end());
                                std::sort(u2.begin(), u2.end()); u2.erase(std::unique(u2.begin(), u2.end()), u2.end());
                                bool all_ok = true;
                                for (uint64_t t0 : u0) {
                                    for (uint64_t t1 : u1) {
                                        for (uint64_t t2 : u2) {
                                            bool hit = false;
                                            for (int j = 0; j < r; ++j)
                                                if (grp3[j].rect + int((t0 >> (8 * j)) & 0xFF) + int((t1 >> (8 * j)) & 0xFF) + int((t2 >> (8 * j)) & 0xFF) <= B) {
                                                    hit = true; break;
                                                }
                                            if (!hit) { all_ok = false; break; }
                                        }
                                        if (!all_ok) break;
                                    }
                                    if (!all_ok) break;
                                }
                                if (all_ok) ps.preskip_ok = true;
                            }
                        }
                }
            std::sort(ps.s2.begin(), ps.s2.end(), [](const Sp2& a, const Sp2& b) { return a.rect < b.rect; });
            std::sort(ps.s3.begin(), ps.s3.end(), [](const Sp3& a, const Sp3& b) { return a.rect < b.rect; });
            return ps;
        };

        std::vector<PS> all_ps(206);
        int preskip_cnt = 0;
        for (size_t idx = 0; idx < 206; ++idx) {
            all_ps[idx] = build_ps(reps206[idx].first);
            if (all_ps[idx].preskip_ok) ++preskip_cnt;
        }

        std::atomic<size_t> nxt_i{0};
        std::atomic<uint64_t> tot_unres{0};
        std::vector<std::thread> pool;
        for (unsigned tid = 0; tid < n_threads; ++tid) pool.emplace_back([&]() {
            std::vector<uint8_t> cov(N4), dp(N4), nxt(N4);
            while (true) {
                size_t idx = nxt_i.fetch_add(1);
                if (idx >= reps206.size()) break;
                if (all_ps[idx].preskip_ok) continue;
                const Vec& y = reps206[idx].first;
                int tv = reps206[idx].second, rem = 0;
                compute_fast_cov4(y, m, B, (tv >= 28) ? 18 : 0, (tv == 27) ? 11 : 0, cov, dp, nxt, rem);
                if (rem == 0) continue;
                const PS& ps = all_ps[idx];
                uint64_t loc_unres = 0;
                for (int st4 = 0; st4 < N4; ++st4) if (!cov[st4]) {
                    std::array<uint8_t, 11> u{};
                    auto enum_u = [&](auto& self, int pos) -> void {
                        if (pos == m) {
                            for (const auto& sp : ps.s2) {
                                int kL = sp.kL, kR = m - kL, sL = 0, sR = 0;
                                for (int i = kL - 1; i >= 0; --i) sL = 6 * sL + u[(sp.s + i) % m];
                                for (int i = kR - 1; i >= 0; --i) sR = 6 * sR + u[(sp.s + kL + i) % m];
                                if (sp.rect + (*sp.pL)[sL] + (*sp.pR)[sR] <= B) return;
                            }
                            for (const auto& sp : ps.s3) {
                                int k0 = sp.k0, k1 = sp.k1, k2 = sp.k2, i0 = 0, i1 = 0, i2 = 0;
                                for (int i = k0 - 1; i >= 0; --i) i0 = 6 * i0 + u[(sp.s + i) % m];
                                for (int i = k1 - 1; i >= 0; --i) i1 = 6 * i1 + u[(sp.s + k0 + i) % m];
                                for (int i = k2 - 1; i >= 0; --i) i2 = 6 * i2 + u[(sp.s + k0 + k1 + i) % m];
                                if (sp.rect + (*sp.p0)[i0] + (*sp.p1)[i1] + (*sp.p2)[i2] <= B) return;
                            }
                            for (const auto& c : ps.cs) {
                                int uh[11];
                                for (int i = 0; i < 11; ++i) uh[i] = u[(c.s + i) % 11];
                                int uS0, uS1, uB[9];
                                if (c.kL == 2) { uS0 = uh[0]; uS1 = uh[1]; for (int i = 0; i < 9; ++i) uB[i] = uh[2 + i]; }
                                else           { for (int i = 0; i < 9; ++i) uB[i] = uh[i]; uS0 = uh[9]; uS1 = uh[10]; }
                                Vec uh_h(c.kh);
                                for (int q = 0; q < c.kh; ++q) uh_h[q] = uB[c.keep[q]];
                                for (int bS = 0; bS <= 2; ++bS) {
                                    int bB = c.p - bS, cS = exact_tile2[c.vcS][bS][uS0 + 6 * uS1], rect = 3 * (bS * (9 - bB) + bB * (2 - bS));
                                    bool hit = false;
                                    auto rec = [&](auto& self_r, size_t bi_i, int sbi, int sci, int sar) -> void {
                                        if (hit) return;
                                        if (bi_i == c.blks.size()) {
                                            int bh = bB - sbi;
                                            if (bh < 0 || bh > c.kh) return;
                                            auto ith = cut_hosts.find({c.vh, bh, uh_h});
                                            if (ith == cut_hosts.end()) return;
                                            int cross = 3 * (bB * (9 - bB) - bh * (c.kh - bh) - sar);
                                            for (const auto& ce : ith->second)
                                                if ((ce.cut_mask & c.req_cm) == c.req_cm && rect + cS + sci + cross + ce.len <= B) { hit = true; return; }
                                            return;
                                        }
                                        auto [a, L] = c.blks[bi_i];
                                        if (L == 2) {
                                            int vc = (c.vB[a] == a + 1) ? 1 : 0;
                                            for (int bi = 0; bi <= 2; ++bi)
                                                self_r(self_r, bi_i + 1, sbi + bi, sci + exact_tile2[vc][bi][uB[a] + 6 * uB[a + 1]], sar + bi * (2 - bi));
                                        } else {
                                            int idx3 = uB[a] + 6 * uB[a + 1] + 36 * uB[a + 2];
                                            for (int bi = 0; bi <= 3; ++bi)
                                                self_r(self_r, bi_i + 1, sbi + bi, sci + exact_tile3[0][bi][idx3], sar + bi * (3 - bi));
                                        }
                                    };
                                    rec(rec, 0, 0, 0, 0);
                                    if (hit) return;
                                }
                            }
                            ++loc_unres;
                        } else {
                            for (int val : EXP4[(st4 >> (2 * pos)) & 3]) { u[pos] = uint8_t(val); self(self, pos + 1); }
                        }
                    };
                    enum_u(enum_u, 0);
                }
                if (loc_unres > 0) tot_unres.fetch_add(loc_unres);
            }
        });
        for (auto& th : pool) th.join();
        assert(tot_unres.load() == 0);
        std::cout << "[3/6] Certified d_4(x) <= 92 = B_33 across ALL 206 residual symmetry classes (" << preskip_cnt
                  << " via exact multi-bL block product, " << (206 - preskip_cnt)
                  << " via 4^11 SIMD DP + local certificates; 0 unresolved out of 14,481,697,524,940,800 boards).\n";
    }

    // ==================== [4/6] Certified 91-Turn Lower Witness x_* in S_3 \wr S_11 ====================
    {
        Vec x_star(33);
        for (int i = 0; i < 11; ++i) {
            int u_i = (i == 0) ? 2 : 0; // UNITS[2] = (1, 0, 2)
            for (int a = 0; a < 3; ++a) x_star[3 * i + a] = (3 * ((i + 5) % 11) + UNITS[u_i][a]) % 33;
        }
        int d2_star = circ_d2(x_star);
        int par_star = perm_parity(x_star);
        assert(d2_star == 269 && par_star == 1);
        int lb_d4 = (d2_star + 2) / 3;
        if ((lb_d4 & 1) != par_star) ++lb_d4;
        assert(lb_d4 == 91);

        // Construct explicit 91-turn word via id_2(2,0)_{b=1} (+) id_9(0..0)_{b=4}
        // Find exact 4-turn two-part word on 6 sites for sig = (1,0,2, 3,4,5) at e = 3:
        Vec sig_2 = {1, 0, 2, 3, 4, 5};
        SeedTile tile_2;
        bool got_t2 = false;
        for (int p1 = 1; p1 <= 3 && !got_t2; ++p1) for (int s1 : {1, -1})
            for (int p2 = 1; p2 <= 3 && !got_t2; ++p2) for (int s2 : {1, -1})
                for (int p3 = 1; p3 <= 3 && !got_t2; ++p3) for (int s3 : {1, -1})
                    for (int p4 = 1; p4 <= 3 && !got_t2; ++p4) for (int s4 : {1, -1}) {
                        Vec mvs = {s1 * p1, s2 * p2, s3 * p3, s4 * p4};
                        for (int cut = 0; cut <= 4 && !got_t2; ++cut) {
                            SeedTile cand{sig_2, 3, Vec(mvs.begin(), mvs.begin() + cut), Vec(mvs.begin() + cut, mvs.end())};
                            Vec st(6);
                            for (int i = 0; i < 6; ++i) st[i] = (cand.sigma[i] + 3) % 6;
                            apply_circle_word(st, physical_word(cand));
                            bool ok = true;
                            for (int i = 0; i < 6; ++i) if (st[i] != i) ok = false;
                            if (ok) { check_seed_tile(cand); tile_2 = cand; got_t2 = true; }
                        }
                    }
        assert(got_t2 && tile_2.front.size() + tile_2.back.size() == 4);
        Vec sig_9(27); std::iota(sig_9.begin(), sig_9.end(), 0);
        SeedTile tile_9{sig_9, 12, exchange_word(0, 15, 12, 27), {}};
        check_seed_tile(tile_9);
        assert(tile_9.front.size() == 60);

        SeedTile joined_33 = join_two(tile_2, tile_9);
        check_seed_tile(joined_33);
        Vec w91 = physical_word(joined_33);
        assert(w91.size() == 91);
        Vec test_state = x_star;
        apply_circle_word(test_state, w91);
        for (int i = 0; i < 33; ++i) assert(test_state[i] == i);

        // Also verify R_15 (u = all 0) is even with d_2 = 270 and sorts in 90 turns:
        Vec r15(33);
        for (int i = 0; i < 33; ++i) r15[i] = (i + 15) % 33;
        assert(circ_d2(r15) == 270 && perm_parity(r15) == 0);
        Vec w90 = exchange_word(0, 18, 15, 33);
        assert(w90.size() == 90);
        apply_circle_word(r15, w90);
        for (int i = 0; i < 33; ++i) assert(r15[i] == i);

        std::cout << "[4/6] Certified exact 91-turn lower witness x_* = R_15 o (0 1) in S_3 \\wr S_11: d_2(x_*) = 269 (odd),\n"
                  << "      d_4(x_*) = 91 (91-turn physical word replayed on 33 sites), establishing 91 <= max d_4 <= 92.\n";
    }

    // ==================== [5/6] General-m Full-Range (Delta(w) = m) Structural Identities ====================
    {
        auto aff_inv = [](const Vec& w) {
            int m = int(w.size()), inv = 0;
            for (int i = 0; i < m; ++i)
                for (int j = i + 1; j < m; ++j) {
                    if (w[i] > w[j]) inv += (w[i] - w[j] + m - 1) / m;
                    else if (w[j] > w[i] + m) inv += (w[j] - w[i] - 1) / m;
                }
            return inv;
        };
        uint64_t maps_checked = 0, kff_checked = 0;
        for (int m = 4; m <= 8; ++m) {
            Vec y(m); std::iota(y.begin(), y.end(), 0);
            do {
                int r[8], sum = 0;
                for (int i = 0; i < m; ++i) { r[i] = (y[i] + m - i) % m; sum += r[i]; }
                int q = sum / m;
                if (q == 0) continue;
                Vec sr(r, r + m); std::sort(sr.rbegin(), sr.rend());
                int cut = sr[q - 1], gt = 0, eq = 0;
                for (int i = 0; i < m; ++i) { if (r[i] > cut) ++gt; else if (r[i] == cut) ++eq; }
                int q_tie = q - gt;
                if (!(1 <= q_tie && q_tie < eq && 1 <= cut && cut <= m - 1)) continue;

                // Compute Q_0 = affine inversions among moving bins in v_c
                Vec mov;
                for (int i = 0; i < m; ++i) if (r[i] != cut) mov.push_back(i);
                Vec w_mov(mov.size());
                for (size_t a = 0; a < mov.size(); ++a) {
                    int i = mov[a];
                    w_mov[a] = i + r[i] - (r[i] > cut ? m : 0);
                }
                int Q0_mov_inv = 0;
                for (size_t a = 0; a < mov.size(); ++a)
                    for (size_t b = a + 1; b < mov.size(); ++b)
                        if (w_mov[a] > w_mov[b] || w_mov[b] > w_mov[a] + m) ++Q0_mov_inv;

                Vec F_tie;
                for (int i = 0; i < m; ++i) if (r[i] == cut) F_tie.push_back(i);
                Vec sel(F_tie.size(), 0);
                std::fill(sel.end() - q_tie, sel.end(), 1);
                int ref_t = -1;
                do {
                    Vec F_minus, F_plus, w(m);
                    int ti = 0, mn = 99, mx = -99;
                    for (int i = 0; i < m; ++i) {
                        int d = r[i];
                        if (d > cut) d -= m;
                        else if (d == cut) {
                            if (sel[ti++]) { d -= m; F_minus.push_back(i); }
                            else F_plus.push_back(i);
                        }
                        mn = std::min(mn, d); mx = std::max(mx, d);
                        w[i] = i + d;
                    }
                    assert(mx - mn == m);
                    int tw = aff_inv(w);
                    if (ref_t == -1) ref_t = tw;
                    assert(tw == ref_t);
                    assert(tw == Q0_mov_inv + int(F_minus.size()) * (m - cut) + int(F_plus.size()) * cut - int(F_minus.size() * F_plus.size()));

                    for (int i : F_minus) {
                        int deg = 0;
                        for (int j = 0; j < m; ++j) if (j != i) {
                            bool cr = (i < j) ? (w[i] > w[j] || w[j] > w[i] + m) : (w[j] > w[i] || w[i] > w[j] + m);
                            if (cr) ++deg;
                        }
                        assert(deg == m - cut);
                    }
                    for (int i : F_plus) {
                        int deg = 0;
                        for (int j = 0; j < m; ++j) if (j != i) {
                            bool cr = (i < j) ? (w[i] > w[j] || w[j] > w[i] + m) : (w[j] > w[i] || w[i] > w[j] + m);
                            if (cr) ++deg;
                        }
                        assert(deg == cut);
                    }
                    if (std::min(F_minus.size(), F_plus.size()) >= 2 && m >= 6) {
                        Vec keep;
                        for (int i = 0; i < m; ++i)
                            if (i != F_minus[0] && i != F_minus[1] && i != F_plus[0] && i != F_plus[1]) keep.push_back(i);
                        int inv_sub = 0;
                        for (size_t a = 0; a < keep.size(); ++a)
                            for (size_t b = a + 1; b < keep.size(); ++b)
                                if (w[keep[a]] > w[keep[b]] || w[keep[b]] > w[keep[a]] + m) ++inv_sub;
                        assert(inv_sub == tw - (2 * m - 4));
                        ++kff_checked;
                    }
                } while (std::next_permutation(sel.begin(), sel.end()));
                ++maps_checked;
            } while (std::next_permutation(y.begin(), y.end()));
        }
        // Verify exact cycle/path cover formula on K_{a, b}: 2b + 1 when a == b >= 2, and 3 max(a,b) - min(a,b) when a != b
        for (int a = 1; a <= 10; ++a)
            for (int b = 1; a + b <= 12; ++b) {
                std::array<int, 12> adj{};
                int m = a + b;
                for (int i = 0; i < a; ++i)
                    for (int j = a; j < m; ++j) { adj[i] |= (1 << j); adj[j] |= (1 << i); }
                int mx_ab = std::max(a, b), mn_ab = std::min(a, b);
                int expected_cov = (a == b) ? ((b == 1) ? 3 : (2 * b + 1)) : (3 * mx_ab - mn_ab);
                assert(min_cover_cost(adj, m, (1 << m) - 1) == expected_cov);
            }
        std::cout << "[5/6] Verified general-m full-range (Delta = m) tied-lift constancy, K_{f_+,f_-} degrees & exact cover,\n"
                  << "      and K_{f,f} deletion identity across " << maps_checked << " maps (4 <= m <= 8, "
                  << kff_checked << " balanced deletions).\n";
    }

    // ==================== [6/6] Odd-m Infinite Split-Triple Family (x_{2r+1}, r >= 5) ====================
    {
        auto make_sig = [&](const Vec& vp, const Vec& sh) {
            Vec sig(3 * int(vp.size()));
            for (size_t i = 0; i < vp.size(); ++i)
                for (int j = 0; j < 3; ++j) sig[3 * i + j] = 3 * vp[i] + UNITS[sh[i]][j];
            return sig;
        };
        SeedTile T5_45555{make_sig({0,3,2,1,4}, {4,5,5,5,5}), 6, {8,-9,8,5,-2,-10,7,4,3,-6}, {-7,-4,9,-10,9,-11,3}};
        SeedTile T4_5555{make_sig({0,3,2,1}, {5,5,5,5}), 6, {1,1,2,-3,4,-3}, {2,-4,-5,-1,3,-5,3}};
        SeedTile T4_5553{make_sig({0,3,2,1}, {5,5,5,3}), 6, {2,-4,2,-4,-5}, {-8,9,-3,4,-3}};
        Vec w_rev12 = w_rev6_global;
        for (int mv : shifted_w(w_rev6_global, 6, 12)) w_rev12.push_back(mv);
        for (int mv : exchange_word(0, 6, 6, 12)) w_rev12.push_back(mv);
        Vec front_T6 = w_rev12;
        for (int mv : shifted_w(w_rev6_global, 12, 18)) front_T6.push_back(mv);
        SeedTile T6_all5{make_sig({0,5,4,3,2,1}, {5,5,5,5,5,5}), 9, front_T6, {}};
        check_seed_tile(T5_45555);
        check_seed_tile(T4_5555);
        check_seed_tile(T4_5553);
        check_seed_tile(T6_all5);

        uint64_t total_odd_turns = 0;
        for (int r = 5; r <= 30; ++r) {
            int m = 2 * r + 1, n = 6 * r + 3, B = (n * n / 4 + 4) / 3;
            assert(B == 3 * r * (r + 1) + 2 && B % 2 == 0);
            std::vector<SeedTile> pieces = {T5_45555};
            int sum_I = 14;
            if (r % 3 == 2) {
                int a = (r - 2) / 3;
                for (int i = 0; i < a; ++i) { pieces.push_back(T6_all5); sum_I += 18; }
            } else if (r % 3 == 0) {
                int a = r / 3;
                pieces.push_back(T4_5553); pieces.push_back(T4_5555); sum_I += 11 + 12;
                for (int i = 0; i < a - 2; ++i) { pieces.push_back(T6_all5); sum_I += 18; }
            } else {
                int a = (r - 1) / 3;
                pieces.push_back(T4_5555); sum_I += 12;
                for (int i = 0; i < a - 1; ++i) { pieces.push_back(T6_all5); sum_I += 18; }
            }
            SeedTile joined = concatenate_tiles(pieces);
            check_seed_tile(joined);
            Vec pw = physical_word(joined);
            total_odd_turns += pw.size();

            Vec y_r(m);
            int chk_I = 0;
            for (int i = 0; i < m; ++i) {
                y_r[i] = ((joined.sigma[3 * i] / 3) + r) % m;
                Perm3 up = {joined.sigma[3 * i] % 3, joined.sigma[3 * i + 1] % 3, joined.sigma[3 * i + 2] % 3};
                chk_I += I_INV3[int(std::find(UNITS.begin(), UNITS.end(), up) - UNITS.begin())];
            }
            assert(chk_I == sum_I);
            // Compute min coarse lift t_coarse and verify full range Delta == m:
            Vec res_m(m), idx(m);
            int sum_r = 0;
            for (int i = 0; i < m; ++i) { res_m[i] = (y_r[i] + m - i) % m; sum_r += res_m[i]; idx[i] = i; }
            int q = sum_r / m;
            std::sort(idx.begin(), idx.end(), [&](int a, int b) { return res_m[a] > res_m[b]; });
            Vec w(m);
            for (int i = 0; i < m; ++i) w[i] = i + res_m[i];
            for (int i = 0; i < q; ++i) w[idx[i]] -= m;
            int mn = 999, mx = -999, t_coarse = 0;
            for (int i = 0; i < m; ++i) { mn = std::min(mn, w[i] - i); mx = std::max(mx, w[i] - i); }
            for (int i = 0; i < m; ++i)
                for (int j = i + 1; j < m; ++j) {
                    if (w[i] > w[j]) t_coarse += (w[i] - w[j] + m - 1) / m;
                    else if (w[j] > w[i] + m) t_coarse += (w[j] - w[i] - 1) / m;
                }
            assert(mx - mn == m);
            int unsplit_lb = (9 * t_coarse + sum_I + 2) / 3;
            if ((unsplit_lb % 2) != int(pw.size() % 2)) ++unsplit_lb;
            assert(int(pw.size()) <= B - 2 && unsplit_lb >= B + 1);
        }
        std::cout << "[6/6] Verified & physically replayed odd-m split-triple family x_{2r+1} for 5 <= r <= 30 (33 <= n <= 183,\n"
                  << "      " << total_odd_turns << " physical turns: split word <= B_{6r+3} - 2 < B_{6r+3} + 1 <= unsplit_lb).\n";
    }

    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "ALL TASK AGY-7 C++17 CERTIFICATIONS PASSED (" << secs << "s, EXIT 0).\n";
    return 0;
}
