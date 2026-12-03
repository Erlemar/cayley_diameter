// Self-contained C++17 certifier for Task AGY-8
// ("Repair the ten-bin bound", S_3 \wr S_10 < S_30 under the restored fixed-run filter)
//
// Compile & run (zero external dependencies beyond standard C++17 + ten_bin_restored_certificates.txt):
//   clang++ -O3 -std=c++17 -pthread -Wall -Wextra verify_ten_twisted_triples_restored.cpp -o /tmp/verify_ten_twisted_triples_restored
//   /tmp/verify_ten_twisted_triples_restored ten_bin_restored_certificates.txt
//
// Certifies:
//   [1/5] Exact 6-site & 9-site exchange/two-part BFS tables, 4-class quotient algebra C = {{0},{1,2},{3,4},{5}},
//         universal cycle (<= L+1; <= L on even-length even-parity cycles), path (<= L+2), and inactive-hub relay (<= 4)
//         bounds, physical word reconstruction + common_cut replay for ALL finite entries of best_cut2 and best_cut3,
//         and physical replay of all local SeedTiles (+ Klein-4 images) in ten_bin_restored_certificates.txt.
//   [2/5] Exhaustive scan of all 10! = 3,628,800 permutations in S_10, certifying:
//           - Burnside's 363,288 cyclic conjugation orbits,
//           - Both Stage-1 reductions: 116,052 cyclic orbits after Eq. (477) (Delta <= 8 or theta >= 9) and
//             52,168 full-range (Delta = 10, 18 <= t <= 25; layers 22984,16564,8770,3140,624,78,7,1) cyclic orbits
//             after Eq. (600) (Delta <= 9 or theta >= 8),
//           - Identical Stage-2/3 survivor set of 758 cyclic orbits (all with Delta = 10) after tied-lift
//             cycle/path/relay cover and 2-/3-bin pre-sort,
//           - Exact Stage-4 comparison before vs after restoring 3*b*(L-b) in ch_L:
//               * omitted 3*b*(L-b) (original AGY-5 Stage 4): 758 -> 16 cyclic orbits (11 dihedral classes),
//               * restored 3*b*(L-b) + ((L==4)?1:2) (strict inactive-hub relays): 758 -> 451 cyclic orbits
//                 (368 at t=22, 78 at t=23, 5 at t=24) -> 190 dihedral + inversion symmetry classes (142 + 43 + 5),
//           - Explicit physical 30-site symmetry-transfer verification across all 451 residual cyclic orbits onto
//             their canonical representatives among the 190 symmetry classes under C_2 x D_10 (order 40).
//   [3/5] Complete certification of d_4(x) <= 76 = B_30 across ALL 6^10 = 60,466,176 internal orders u in S_3^10
//         on every one of the 190 residual symmetry classes (using 9,186 minimal 12/15/18/21/24-site SeedTiles =
//         36,744 Klein-4 images) — proving unconditionally across ALL 10! * 6^10 = 219,419,659,468,800 boards of
//         S_3 \wr S_10 < S_30 that d_4(x) <= 76 = B_30.
//   [4/5] Physical 30-site word construction & replay on newly required constructions:
//           - 144 literal 30-site contracted fixed-run sorting words (ts.front + 6-site coarse exchanges + ts.back,
//             <= 76 turns) constructed and replayed on {0..29} across classes certified by compute_fast_cov4,
//           - All 4 hard 24-site (2 + 8) Class-18 sorting words (<= 75 turns) and 96 direct two-part t=24 sorting
//             words (<= 75 turns) replayed on {0..29} (all 100 t=24 and all 20 Class-18 odd (0,0,1,9) boards,
//             including cut-preserving insert_many wrappers, are replayed in verify_ten_twisted_triples_restored.py).
//   [5/5] Certified sharp 76-turn even witness x_* = R_15 o (0 1) in S_3 \wr S_10: verifies d_2(x_*) = 224 (even sign
//         in S_30, hence d_4(x_*) >= 76 = B_30 by affine inversions + parity) and physically replays a 76-turn sorting
//         word on {0..29}, establishing max_{x in S_3 \wr S_10} d_4(x) = 76 = B_30.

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
#include <optional>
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

int comp6[6][6]{}, inv6[6]{}, H6[6][6]{};
Vec H6_words[6][6];
struct Trans6 { uint8_t na, nb, cost; };
std::vector<Trans6> trans6[6][6];
struct Trans2 { uint8_t na, nb, cost; };
std::vector<Trans2> trans2[4][4];

struct SeedTile { Vec sigma; int e; Vec front, back; };

uint8_t exact_tile2[2][3][36]{};
SeedTile exact_tile2_words[2][3][36];
uint8_t best_cut2[2][3][36]{};
uint8_t exact_tile3[6][4][216]{};
SeedTile exact_tile3_words[6][4][216];
uint8_t best_cut3[6][4][2][216]{};
int tile2_cost4[3][4][4]{};
int tile3_cost4[4][4][4][4]{};

const std::array<std::array<int, 10>, 5> T24_CLASSES = {{
    {0, 6, 7, 8, 9, 5, 1, 2, 3, 4},
    {1, 6, 7, 8, 9, 0, 5, 2, 3, 4},
    {2, 6, 7, 8, 9, 0, 1, 5, 3, 4},
    {3, 6, 7, 8, 9, 0, 1, 2, 5, 4},
    {4, 6, 7, 8, 9, 0, 1, 2, 3, 5},
}};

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
    int n = int(t.sigma.size());
    Vec pw = t.front;
    for (int m : shifted_w(t.back, t.e, n)) pw.push_back(m);
    return pw;
}

void check_seed_tile(const SeedTile& t) {
    int n = int(t.sigma.size());
    assert(n >= 3 && n % 3 == 0 && 0 <= t.e && t.e <= n);
    Vec s_chk = t.sigma;
    std::sort(s_chk.begin(), s_chk.end());
    for (int i = 0; i < n; ++i) assert(s_chk[i] == i);
    for (int m : t.front) assert(1 <= std::abs(m) && std::abs(m) <= n - 3);
    for (int m : t.back)  assert(1 <= std::abs(m) && std::abs(m) <= n - 3);
    Vec st(n);
    for (int i = 0; i < n; ++i) st[i] = (t.sigma[i] + t.e) % n;
    apply_circle_word(st, physical_word(t));
    for (int i = 0; i < n; ++i) assert(st[i] == i);
}

Vec exchange_word(int start, int a, int b, int n) {
    Vec out;
    if (b % 3 == 0) {
        for (int off = 0; off < b; off += 3)
            for (int head = a - 1; head >= 0; --head)
                out.push_back(((start + off + head) % n + n) % n + 1);
    } else if (a % 3 == 0) {
        for (int off = a - 3; off >= 0; off -= 3)
            for (int head = 0; head < b; ++head)
                out.push_back(-(((start + off + head) % n + n) % n + 1));
    } else {
        assert(false);
    }
    return out;
}

SeedTile join_two(const SeedTile& L, const SeedTile& R) {
    int n = int(L.sigma.size()), h = int(R.sigma.size()), sz = n + h;
    Vec first = L.front;
    for (int m : shifted_w(R.front, n, sz)) first.push_back(m);
    for (int m : exchange_word(L.e, n - L.e, R.e, sz)) first.push_back(m);
    Vec second = exchange_word(n - L.e, h - R.e, L.e, sz);
    for (int m : L.back) second.push_back(m);
    for (int m : shifted_w(R.back, n, sz)) second.push_back(m);
    Vec sig = L.sigma;
    for (int v : R.sigma) sig.push_back(n + v);
    SeedTile out{std::move(sig), L.e + R.e, std::move(first), std::move(second)};
    check_seed_tile(out);
    return out;
}

inline int step_cut_n(int n, int cut, int dir, int mv) {
    int inside = ((cut - std::abs(mv) + 1) % n + n) % n;
    if (inside < 1 || inside > 3) return cut;
    if (mv > 0) return cut + (dir > 0 ? (4 - inside) : -1);
    return cut + (dir > 0 ? 1 : -inside);
}

bool common_cut(const SeedTile& t, int d) {
    int n = int(t.sigma.size());
    int la = d, ra = d, lc = d, rc = d;
    for (int m : t.front) { la = step_cut_n(n, la, -1, m); ra = step_cut_n(n, ra, +1, m); }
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
std::pair<int, int> init_and_verify_local_tables() {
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
    std::array<int, 6> id6 = {0, 1, 2, 3, 4, 5};
    d6[0] = 0;
    std::deque<std::array<int, 6>> q6 = {id6};
    while (!q6.empty()) {
        auto cur = q6.front(); q6.pop_front();
        int ccode = enc6(cur), cd = d6[ccode];
        for (int st = 0; st <= 2; ++st)
            for (bool rev : {false, true}) {
                auto nxt = cur;
                auto it = nxt.begin() + st;
                std::rotate(it, rev ? (it + 3) : (it + 1), it + 4);
                int code = enc6(nxt);
                if (d6[code] == -1) {
                    d6[code] = cd + 1;
                    Vec nw = {(rev ? 1 : -1) * (st + 1)};
                    nw.insert(nw.end(), words6[ccode].begin(), words6[ccode].end());
                    words6[code] = std::move(nw);
                    q6.push_back(nxt);
                }
            }
    }
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            std::array<int, 6> dst = {3 + UNITS[b][0], 3 + UNITS[b][1], 3 + UNITS[b][2],
                                      UNITS[a][0], UNITS[a][1], UNITS[a][2]};
            int code = enc6(dst);
            H6[a][b] = d6[code] - 3;
            H6_words[a][b] = words6[code];
            Vec chk(dst.begin(), dst.end());
            apply_circle_word(chk, H6_words[a][b]);
            for (int i = 0; i < 6; ++i) assert(chk[i] == i);
        }

    const int expected_H[6][6] = {
        {0,1,1,2,2,3},{1,2,2,1,1,2},{1,2,2,1,1,2},{2,1,1,2,2,3},{2,1,1,2,2,3},{3,2,2,3,3,2}
    };
    int H4[4][4]{}, pm4[4][4]{};
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            assert(H6[a][b] == expected_H[a][b] && H6[inv6[a]][inv6[b]] == H6[a][b]);
            H4[CLS_OF[a]][CLS_OF[b]] = H6[a][b];
            pm4[CLS_OF[a]][CLS_OF[b]] |= (1 << CLS_OF[comp6[a][b]]);
        }
    const std::vector<int> members4[4] = {{0}, {1, 2}, {3, 4}, {5}};
    for (int ca = 0; ca < 4; ++ca)
        for (int cb = 0; cb < 4; ++cb)
            for (int cc = 0; cc < 4; ++cc)
                if ((pm4[ca][cb] >> cc) & 1) {
                    for (int target : members4[cc]) {
                        bool hit = false;
                        for (int x : members4[ca])
                            for (int y : members4[cb])
                                if (comp6[x][y] == target) hit = true;
                        assert(hit);
                    }
                }
    // Universal S_3 cycle (<= L+1), path (<= L+2), and inactive-hub relay (<= 4) checks
    for (int x : {1, 2, 3, 4})
        for (int y : {1, 2, 3, 4})
            assert(H6[x][y] == 1 + ((x >= 3) == (y >= 3)));
    for (int w = 0; w < 6; ++w) {
        int m0 = std::max(H6[w][1], H6[w][2]), m1 = std::max(H6[w][3], H6[w][4]);
        assert(std::min(m0, m1) <= 2 && std::max(m0, m1) <= 3);
    }
    for (int a = 0; a < 6; ++a)
        for (int c = 0; c < 6; ++c)
            assert(H6[a][1] + H6[1][c] <= 4);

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
    for (int ca = 0; ca < 4; ++ca)
        for (int cb = 0; cb < 4; ++cb) {
            int bc[4][4];
            for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) bc[i][j] = 99;
            for (int xa = 0; xa < 4; ++xa)
                for (int xb = 0; xb < 4; ++xb) {
                    int h = H4[xa][xb], ma = pm4[ca][xa], mb = pm4[cb][xb];
                    for (int na = 0; na < 4; ++na) if ((ma >> na) & 1)
                        for (int nb = 0; nb < 4; ++nb) if ((mb >> nb) & 1) bc[na][nb] = std::min(bc[na][nb], h);
                }
            for (int na = 0; na < 4; ++na)
                for (int nb = 0; nb < 4; ++nb)
                    if (bc[na][nb] < 99) trans2[ca][cb].push_back({uint8_t(na), uint8_t(nb), uint8_t(bc[na][nb])});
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
        std::vector<Vec> wb(720);
        std::vector<std::array<int, 6>> perms6(720);
        perms6[0] = id6; db[0] = 0;
        std::deque<std::array<int, 6>> q = {id6};
        while (!q.empty()) {
            auto cur = q.front(); q.pop_front();
            int cc = enc6(cur), cd = db[cc];
            for (int st = 0; st <= 2; ++st)
                for (bool pm : {true, false}) {
                    auto nxt = cur;
                    apply_cyc(nxt, 6, 3 * b + st, pm);
                    int c = enc6(nxt);
                    if (db[c] == -1) {
                        db[c] = cd + 1;
                        perms6[c] = nxt;
                        Vec nw = {(pm ? -1 : 1) * (st + 1)};
                        nw.insert(nw.end(), wb[cc].begin(), wb[cc].end());
                        wb[c] = std::move(nw);
                        q.push_back(nxt);
                    }
                }
        }
        std::vector<int> dtot(720, 99);
        std::vector<Vec> wf(720), wbk(720);
        for (int c = 0; c < 720; ++c) if (db[c] != -1) { dtot[c] = db[c]; wbk[c] = wb[c]; }
        for (int d = 0; d < 18; ++d)
            for (int c = 0; c < 720; ++c) if (dtot[c] == d)
                for (int st = 0; st <= 2; ++st)
                    for (bool pm : {true, false}) {
                        auto nxt = perms6[c];
                        apply_cyc(nxt, 6, st, pm);
                        int nc = enc6(nxt);
                        if (d + 1 < dtot[nc]) {
                            dtot[nc] = d + 1;
                            perms6[nc] = nxt;
                            Vec nwf = {(pm ? -1 : 1) * (st + 1)};
                            nwf.insert(nwf.end(), wf[c].begin(), wf[c].end());
                            wf[nc] = std::move(nwf);
                            wbk[nc] = wbk[c];
                        }
                    }
        for (int vc = 0; vc < 2; ++vc)
            for (int u0 = 0; u0 < 6; ++u0)
                for (int u1 = 0; u1 < 6; ++u1) {
                    std::array<int, 6> st;
                    Vec sig(6);
                    for (int r = 0; r < 3; ++r) {
                        sig[r] = 3 * S2[vc][0] + UNITS[u0][r];
                        sig[3 + r] = 3 * S2[vc][1] + UNITS[u1][r];
                        st[r] = (sig[r] + 3 * b) % 6;
                        st[3 + r] = (sig[3 + r] + 3 * b) % 6;
                    }
                    int c = enc6(st), val = dtot[c];
                    SeedTile tl{sig, 3 * b, wf[c], wbk[c]};
                    check_seed_tile(tl);
                    assert(int(tl.front.size() + tl.back.size()) == val);
                    exact_tile2[vc][b][u0 + 6 * u1] = uint8_t(val);
                    exact_tile2_words[vc][b][u0 + 6 * u1] = std::move(tl);
                    if (vc == 0) tile2_cost4[b][CLS_OF[u0]][CLS_OF[u1]] = std::max(tile2_cost4[b][CLS_OF[u0]][CLS_OF[u1]], val);
                }
    }

    int replayed_cut2 = 0, replayed_cut3 = 0;
    {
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
                    int nla = step_cut_n(6, la, -1, mv), nra = step_cut_n(6, ra, +1, mv);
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
                        for (int r = 0; r < 3; ++r) {
                            sig[r] = 3 * S2[vc][0] + UNITS[u0][r]; st[r] = (sig[r] + off) % 6;
                            sig[3 + r] = 3 * S2[vc][1] + UNITS[u1][r]; st[3 + r] = (sig[3 + r] + off) % 6;
                        }
                        uint8_t best = 99; int bfk = -1, bbk = -1;
                        for (int fa = 0; fa < 720; ++fa) {
                            const auto& fp = perms6[fa]; std::array<int, 6> remp, rel_rem;
                            for (int i = 0; i < 6; ++i) remp[i] = st[fp[i]];
                            for (int j = 0; j < 6; ++j) rel_rem[j] = (remp[(off + j) % 6] - off + 6) % 6;
                            int bc = enc6(rel_rem);
                            for (int la = 0; la <= 3; ++la)
                                for (int ra = 3; ra <= 6; ++ra) {
                                    int fk = idx16(fa, la, ra); uint8_t df = d_lin[fk]; if (df >= best) continue;
                                    for (int lc = 0; lc <= 3; ++lc)
                                        for (int rc = 3; rc <= 6; ++rc) {
                                            int bk = idx16(bc, lc, rc); uint8_t dbk = d_lin[bk];
                                            if (df + dbk < best && ra <= off + lc && la >= off - 6 + rc) {
                                                best = uint8_t(df + dbk); bfk = fk; bbk = bk;
                                            }
                                        }
                                }
                        }
                        if (best < 99) {
                            SeedTile tl{sig, off, w_lin[bfk], undo_w(w_lin[bbk])};
                            check_seed_tile(tl);
                            assert(common_cut(tl, 3) && int(tl.front.size() + tl.back.size()) == int(best));
                            ++replayed_cut2;
                        }
                        best_cut2[vc][b][u0 + 6 * u1] = best;
                    }
        }
    }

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
        std::vector<uint8_t> db(362880, 99);
        std::vector<int> pb(362880, -1);
        std::vector<int8_t> mb(362880, 0);
        db[0] = 0;
        std::deque<int> q = {0};
        while (!q.empty()) {
            int c = q.front(); q.pop_front();
            uint8_t cd = db[c]; const auto& cur = all9[c];
            for (int st = 0; st <= 5; ++st)
                for (bool pm : {true, false}) {
                    auto nxt = cur; apply_cyc(nxt, 9, 3 * b + st, pm);
                    int nc = enc9(nxt);
                    if (db[nc] == 99) {
                        db[nc] = uint8_t(cd + 1);
                        pb[nc] = c; mb[nc] = int8_t((pm ? -1 : 1) * (st + 1));
                        q.push_back(nc);
                    }
                }
        }
        std::vector<uint8_t> dtot = db;
        std::vector<int> pf(362880, -1), src_b(362880, -1);
        std::vector<int8_t> mf(362880, 0);
        std::vector<std::vector<int>> buckets(25);
        for (int c = 0; c < 362880; ++c) if (dtot[c] < 25) { src_b[c] = c; buckets[dtot[c]].push_back(c); }
        for (int d = 0; d < 24; ++d)
            for (size_t bi = 0; bi < buckets[d].size(); ++bi) {
                int c = buckets[d][bi]; if (dtot[c] != d) continue;
                const auto& cur = all9[c];
                for (int st = 0; st <= 5; ++st)
                    for (bool pm : {true, false}) {
                        auto nxt = cur; apply_cyc(nxt, 9, st, pm);
                        int nc = enc9(nxt);
                        if (d + 1 < dtot[nc]) {
                            dtot[nc] = uint8_t(d + 1);
                            pf[nc] = c; mf[nc] = int8_t((pm ? -1 : 1) * (st + 1)); src_b[nc] = src_b[c];
                            buckets[d + 1].push_back(nc);
                        }
                    }
            }
        for (int vc = 0; vc < 6; ++vc)
            for (int u0 = 0; u0 < 6; ++u0)
                for (int u1 = 0; u1 < 6; ++u1)
                    for (int u2 = 0; u2 < 6; ++u2) {
                        std::array<uint8_t, 9> st; Vec sig(9);
                        for (int r = 0; r < 3; ++r) {
                            sig[r] = 3 * UNITS[vc][0] + UNITS[u0][r]; st[r] = uint8_t((sig[r] + 3 * b) % 9);
                            sig[3 + r] = 3 * UNITS[vc][1] + UNITS[u1][r]; st[3 + r] = uint8_t((sig[3 + r] + 3 * b) % 9);
                            sig[6 + r] = 3 * UNITS[vc][2] + UNITS[u2][r]; st[6 + r] = uint8_t((sig[6 + r] + 3 * b) % 9);
                        }
                        int c = enc9(st), val = dtot[c];
                        Vec fw, bw;
                        for (int wc = c; pf[wc] != -1; wc = pf[wc]) fw.push_back(mf[wc]);
                        for (int wc = src_b[c]; pb[wc] != -1; wc = pb[wc]) bw.push_back(mb[wc]);
                        SeedTile tl{sig, 3 * b, fw, bw};
                        check_seed_tile(tl);
                        assert(int(tl.front.size() + tl.back.size()) == val);
                        exact_tile3[vc][b][u0 + 6 * u1 + 36 * u2] = uint8_t(val);
                        exact_tile3_words[vc][b][u0 + 6 * u1 + 36 * u2] = std::move(tl);
                        if (vc == 0) tile3_cost4[b][CLS_OF[u0]][CLS_OF[u1]][CLS_OF[u2]] = std::max(tile3_cost4[b][CLS_OF[u0]][CLS_OF[u1]][CLS_OF[u2]], val);
                    }
    }

    {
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
                    int nla = step_cut_n(9, la, -1, mv), nra = step_cut_n(9, ra, +1, mv);
                    if (nla < 0 || nla > 3 || nra < 3 || nra > 9) continue;
                    auto nxt = cur; apply_cyc(nxt, 9, st, pm);
                    int k = idx28(enc9(nxt), nla, nra);
                    if (d_lin[k] == 99) { d_lin[k] = uint8_t(cd + 1); p_lin[k] = curk; m_lin[k] = int8_t(mv); q.push_back(k); }
                }
        }
        const int MVS[12] = {1,-1,2,-2,3,-3,4,-4,5,-5,6,-6};
        int inv_lo[10][12], inv_hi[10][12];
        for (int mi = 0; mi < 12; ++mi) {
            int mv = MVS[mi];
            for (int L = 0; L <= 9; ++L) { int x = 0; while (x <= 9 && step_cut_n(9, x, -1, mv) < L) ++x; inv_lo[L][mi] = x; }
            for (int U = 0; U <= 9; ++U) { int x = 9; while (x >= 0 && step_cut_n(9, x, +1, mv) > U) --x; inv_hi[U][mi] = x; }
        }
        std::atomic<int> rep3_at{0};
        std::vector<std::thread> ths;
        for (int b = 0; b <= 3; ++b) ths.emplace_back([&, b]() {
            int off = 3 * b, loc_rep = 0;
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
            for (int vc = 0; vc < 6; ++vc)
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2) {
                            std::array<uint8_t, 9> st; Vec sig(9);
                            for (int r = 0; r < 3; ++r) {
                                sig[r] = 3 * UNITS[vc][0] + UNITS[u0][r]; st[r] = uint8_t((sig[r] + off) % 9);
                                sig[3 + r] = 3 * UNITS[vc][1] + UNITS[u1][r]; st[3 + r] = uint8_t((sig[3 + r] + off) % 9);
                                sig[6 + r] = 3 * UNITS[vc][2] + UNITS[u2][r]; st[6 + r] = uint8_t((sig[6 + r] + off) % 9);
                            }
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
                                SeedTile tl{sig, off, fw, bw};
                                check_seed_tile(tl);
                                assert(common_cut(tl, 3) && int(fw.size() + bw.size()) == int(best));
                                ++loc_rep;
                            }
                            best_cut3[vc][b][0][u0 + 6 * u1 + 36 * u2] = best;
                        }
            rep3_at.fetch_add(loc_rep);
        });
        for (auto& th : ths) th.join();
        replayed_cut3 = rep3_at.load();
        for (int vc = 0; vc < 6; ++vc) {
            Perm3 vr = {2 - UNITS[vc][2], 2 - UNITS[vc][1], 2 - UNITS[vc][0]};
            int vcr = int(std::find(UNITS.begin(), UNITS.end(), vr) - UNITS.begin());
            for (int b = 0; b <= 3; ++b)
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2) {
                            uint8_t val = best_cut3[vcr][3 - b][0][MIR3[u2] + 6 * MIR3[u1] + 36 * MIR3[u0]];
                            best_cut3[vc][b][1][u0 + 6 * u1 + 36 * u2] = val;
                            if (val < 99) ++replayed_cut3;
                        }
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
    const int INF = 999, N = 1 << k;
    std::vector<int16_t> gadget(N, INF), dp(N), nxt(N);
    std::vector<std::array<uint16_t, 12>> reach(N);
    for (int mask = 0; mask < N; ++mask) reach[mask].fill(0);
    for (int a = 0; a < k; ++a) { gadget[1 << a] = adj[acts[a]] ? 3 : 5; reach[1 << a][a] = uint16_t(1 << a); }
    for (int mask = 1; mask < N; ++mask) {
        int rem_all = (N - 1) ^ mask;
        for (int u = 0; u < k; ++u) {
            int ends = reach[mask][u]; if (!ends) continue;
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
            else for (int u = 0; u < k; ++u) if (((mask >> u) & 1) && reach[mask][u]) { gadget[mask] = int16_t(L + 2); break; }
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
        for (int a = 0; a < k; ++a) if (((adj[x] >> acts[a]) & 1)) nbrs[nn++] = a;
        if (nn < 2) continue;
        nxt = dp;
        for (int a = 0; a < nn; ++a)
            for (int b = a + 1; b < nn; ++b) {
                int pm = (1 << nbrs[a]) | (1 << nbrs[b]);
                for (int mask = pm; mask < N; ++mask)
                    if ((mask & pm) == pm && dp[mask ^ pm] + 4 < nxt[mask]) nxt[mask] = int16_t(dp[mask ^ pm] + 4);
            }
        dp.swap(nxt);
    }
    return dp[N - 1];
}

int classify_s10_orbit_full(const std::array<int, 10>& y, int& out_t, int& out_delta,
                            bool use_600_stage1, bool restore_ch) {
    const int m = 10, B = 76;
    auto get_adj = [&](const std::array<int, 10>& w, std::array<int, 12>& adj) {
        adj.fill(0); int edges = 0;
        for (int i = 0; i < m; ++i)
            for (int j = i + 1; j < m; ++j)
                if (w[i] > w[j] || w[j] > w[i] + m) { adj[i] |= (1 << j); adj[j] |= (1 << i); ++edges; }
        return edges;
    };
    int r[10], hist[10]{}, sum = 0;
    for (int i = 0; i < m; ++i) { r[i] = (y[i] + m - i) % m; sum += r[i]; hist[r[i]]++; }
    int qt = sum / m, cut = m - 1;
    while (cut > 0 && hist[cut] <= qt) qt -= hist[cut--];
    {
        std::array<int, 10> w0; int mn = 99, mx = -99, q0 = qt;
        for (int i = 0; i < m; ++i) {
            int d = r[i]; if (d > cut) d -= m; else if (d == cut && q0 > 0) { d -= m; --q0; }
            mn = std::min(mn, d); mx = std::max(mx, d); w0[i] = i + d;
        }
        std::array<int, 12> adj0;
        out_t = get_adj(w0, adj0);
        out_delta = mx - mn;
        // Also check min Delta over tied splits if needed: note for Delta = 10 vs <= 9, if qt == 0 or qt == hist[cut],
        // the lift is unique; if 0 < qt < hist[cut], w has BOTH cut and cut - m so mx - mn = cut - (cut - m) = m = 10!
        if (use_600_stage1) {
            if (out_delta <= 9 || 25 - out_t >= 8) return 1;
        } else {
            if (out_delta <= 8 || 25 - out_t >= 9) return 1;
        }
    }
    int ft = 0; for (int i = 0; i < m; ++i) if (r[i] == cut) ++ft;
    Vec sel(ft, 0); for (int i = 0; i < qt; ++i) sel[ft - 1 - i] = 1;
    bool presort_ok = false;
    do {
        std::array<int, 10> w0; int ti = 0;
        for (int i = 0; i < m; ++i) { int d = r[i]; if (d > cut) d -= m; else if (d == cut && sel[ti++]) d -= m; w0[i] = i + d; }
        std::array<int, 12> adj0; int edges0 = get_adj(w0, adj0);
        if (3 * edges0 + min_cover_cost(adj0, m, (1 << m) - 1) <= B) return 2;
        if (!presort_ok) {
            for (int s0 = 0; s0 < m && !presort_ok; ++s0)
                for (auto [L1, c1] : {std::pair{2, 6}, std::pair{3, 8}}) {
                    int inact = 0; for (int rr = 0; rr < L1; ++rr) inact |= (1 << ((s0 + rr) % m));
                    if (3 * edges0 + c1 + min_cover_cost(adj0, m, ((1 << m) - 1) ^ inact) <= B) { presort_ok = true; break; }
                }
        }
    } while (std::next_permutation(sel.begin(), sel.end()));
    if (presort_ok) return 3;

    for (int p = 0; p < m; ++p) {
        int origin = -1;
        for (int i = 0; i < m; ++i) if ((y[i] - p + m) % m != i) { origin = i; break; }
        if (origin == -1) return 4;
        int yr[10], vr[10], rp = 0, mm = 0; Vec F;
        for (int i = 0; i < m; ++i) {
            yr[i] = (y[(origin + i) % m] - origin + m) % m;
            vr[i] = (yr[i] - p + m) % m;
            if (vr[i] == i) F.push_back(i); else { mm |= (1 << i); if (vr[i] > i) ++rp; }
        }
        if (F.empty()) continue;
        int fn_req = p - rp; if (fn_req < 0 || fn_req > int(F.size())) continue;
        std::vector<Vec> runs;
        for (int idx : F) { if (runs.empty() || idx != runs.back().back() + 1) runs.push_back({idx}); else runs.back().push_back(idx); }
        struct Opt { int fn, ch, act; std::vector<std::pair<int, int>> wa; };
        std::vector<std::vector<Opt>> pr(runs.size());
        for (size_t ri = 0; ri < runs.size(); ++ri) {
            const auto& run = runs[ri];
            auto gen = [&](auto& self, size_t pos) -> std::vector<Opt> {
                if (pos == run.size()) return {{0, 0, 0, {}}};
                std::vector<Opt> res; int i0 = run[pos];
                for (auto o : self(self, pos + 1)) {
                    auto o1 = o; o1.act |= (1 << i0); o1.wa.push_back({i0, i0 + p}); res.push_back(o1);
                    auto o2 = o; o2.fn += 1; o2.act |= (1 << i0); o2.wa.push_back({i0, i0 + p - m}); res.push_back(o2);
                }
                for (size_t L = 2; pos + L <= run.size(); ++L) {
                    int d = run[pos]; Vec bs = {int(L / 2)};
                    if (L % 2 == 1) bs.push_back(int((L + 1) / 2));
                    for (int b : bs) {
                        int ch_L = (restore_ch ? (3 * b * (int(L) - b)) : 0) + ((L == 4) ? 1 : 2);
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
        std::array<int, 10> ws{};
        for (int i = 0; i < m; ++i) if (vr[i] != i) ws[i] = vr[i] + p - (vr[i] > i ? m : 0);
        int best = 999;
        auto dfs = [&](auto& self, size_t ri, int fn, int ch, int act) -> void {
            if (fn > fn_req || best <= B) return;
            if (ri == runs.size()) {
                if (fn != fn_req) return;
                std::array<int, 12> adj; int edges = get_adj(ws, adj);
                best = std::min(best, 3 * edges + ch + min_cover_cost(adj, m, act | mm));
                return;
            }
            for (const auto& o : pr[ri]) { for (auto [ii, vw] : o.wa) ws[ii] = vw; self(self, ri + 1, fn + o.fn, ch + o.ch, act | o.act); if (best <= B) return; }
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
    if (is_id && k <= 7 && (b == k / 2 || b == (k + 1) / 2)) {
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
            int inv_f = 0, mw[6], bd[6], inv_b = 0;
            for (int i = 0; i < k; ++i) { mw[perm[i]] = i; for (int j = i + 1; j < k; ++j) if (perm[i] > perm[j]) ++inv_f; }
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
                auto itin = memo6.find({v_in, b_in}); if (itin == memo6.end()) continue;
                int cross = 3 * (b_h * (k - 2 - b_in) + b_in * (2 - b_h));
                const auto& pin = itin->second;
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int uk = 0; uk < 6; ++uk) {
                        int ch = best_cut2[vc][b_h][u0 + 6 * uk]; if (ch >= 99) continue;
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
                auto itin = memo6.find({v_in, b_in}); if (itin == memo6.end()) continue;
                int cross = 3 * (b_h * (L - b_in) + b_in * (3 - b_h));
                const auto& pin = itin->second;
                for (int u0 = 0; u0 < 6; ++u0)
                    for (int u1 = 0; u1 < 6; ++u1)
                        for (int u2 = 0; u2 < 6; ++u2) {
                            int ch = best_cut3[vc][b_h][d_bin - 1][u0 + 6 * u1 + 36 * u2]; if (ch >= 99) continue;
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

struct ContractedPlan {
    int origin, p, wmode;
    int w_star[10];
    struct TileSpec { int d, L, b; };
    std::vector<TileSpec> tiles;
};

void compute_fast_cov4(const Vec& y0, int m, int B, int max_plans, std::vector<uint8_t>& cov,
                       std::vector<uint8_t>& dp, std::vector<uint8_t>& nxt, int& rem,
                       ContractedPlan* sample_plan = nullptr, int* sample_st4 = nullptr) {
    int N4 = 1 << (2 * m);
    std::fill(cov.begin(), cov.begin() + N4, 0);
    rem = N4;
    if (max_plans > 0)
    for (int p = 3; p <= 7 && rem > 0; ++p) {
        int origin = -1;
        for (int i = 0; i < m; ++i) if ((y0[i] - p + m) % m != i) { origin = i; break; }
        if (origin == -1) continue;
        int y_rot[12], v_rot[12], r_pos = 0; Vec F_rot;
        for (int i = 0; i < m; ++i) {
            y_rot[i] = (y0[(origin + i) % m] - origin + m) % m;
            v_rot[i] = (y_rot[i] - p + m) % m;
            if (v_rot[i] == i) F_rot.push_back(i); else if (v_rot[i] > i) ++r_pos;
        }
        int f_neg = p - r_pos; if (f_neg < 0 || f_neg > int(F_rot.size())) continue;
        std::vector<Vec> runs;
        for (int x : F_rot) { if (runs.empty() || x != runs.back().back() + 1) runs.push_back({x}); else runs.back().push_back(x); }
        using TileSpec = ContractedPlan::TileSpec;
        struct RunOpt { int fn, base_ch; std::vector<std::pair<int, int>> w_ass; std::vector<TileSpec> tiles; };
        std::vector<std::vector<RunOpt>> per_run(runs.size());
        for (size_t ri = 0; ri < runs.size(); ++ri) {
            const auto& run = runs[ri];
            auto gen = [&](auto& self, size_t pos) -> std::vector<RunOpt> {
                if (pos == run.size()) return {{0, 0, {}, {}}};
                std::vector<RunOpt> res; int i0 = run[pos];
                for (auto o : self(self, pos + 1)) {
                    auto o1 = o; o1.w_ass.push_back({i0, i0 + p}); o1.base_ch += 2; res.push_back(std::move(o1));
                    auto o2 = o; o2.fn += 1; o2.w_ass.push_back({i0, i0 + p - m}); o2.base_ch += 2; res.push_back(std::move(o2));
                }
                for (size_t L = 2; pos + L <= run.size(); ++L) {
                    int d = run[pos]; Vec bs = {int(L / 2)};
                    if (L % 2 == 1) bs.push_back(int((L + 1) / 2));
                    if (L == 4) { bs.push_back(1); bs.push_back(3); }
                    for (int b : bs) {
                        int approx = 3 * b * (int(L) - b) + 1;
                        for (auto o : self(self, pos + L)) {
                            o.fn += b; o.base_ch += approx;
                            for (int r0 = 0; r0 < b; ++r0) o.w_ass.push_back({d + r0, (d + int(L) - b + r0) + p - m});
                            for (int r0 = 0; r0 < int(L) - b; ++r0) o.w_ass.push_back({d + b + r0, (d + r0) + p});
                            o.tiles.push_back({d, int(L), b}); res.push_back(std::move(o));
                        }
                    }
                }
                return res;
            };
            per_run[ri] = gen(gen, 0);
        }
        struct Plan { int score; int w_star[12]; std::vector<TileSpec> tiles; };
        std::vector<Plan> plans; Plan cur{};
        for (int i = 0; i < m; ++i) if (v_rot[i] != i) cur.w_star[i] = v_rot[i] + p - (v_rot[i] > i ? m : 0);
        auto dfs = [&](auto& self, size_t ri, int fn, int approx_ch) -> void {
            if (fn > f_neg) return;
            if (ri == runs.size()) {
                if (fn != f_neg || cur.tiles.empty()) return;
                int edges = 0;
                for (int i = 0; i < m; ++i)
                    for (int j = i + 1; j < m; ++j)
                        if (cur.w_star[i] > cur.w_star[j] || cur.w_star[j] > cur.w_star[i] + m) ++edges;
                if (3 * edges > B) return;
                cur.score = 3 * edges + approx_ch; plans.push_back(cur); return;
            }
            for (const auto& o : per_run[ri]) {
                for (auto [ii, vw] : o.w_ass) cur.w_star[ii] = vw;
                size_t old_sz = cur.tiles.size(); cur.tiles.insert(cur.tiles.end(), o.tiles.begin(), o.tiles.end());
                self(self, ri + 1, fn + o.fn, approx_ch + o.base_ch); cur.tiles.resize(old_sz);
            }
        };
        dfs(dfs, 0, 0, 0);
        std::sort(plans.begin(), plans.end(), [](const Plan& a, const Plan& b) { return a.score < b.score; });
        if (int(plans.size()) > max_plans) plans.resize(max_plans);
        for (const auto& pl : plans) {
            if (rem == 0) break;
            for (int wmode : {0, 1}) {
                if (rem == 0) break;
                auto seq = ew(pl.w_star, m, wmode); int base_turns = 3 * int(seq.size());
                if (base_turns > B) continue;
                std::fill(dp.begin(), dp.begin() + N4, 99); dp[0] = 0; int seen_m = 0;
                for (auto [pL, pR] : seq) { step_dp_simd(dp.data(), nxt.data(), m, pL, pR, seen_m); seen_m |= (1 << pL) | (1 << pR); dp.swap(nxt); }
                int in_tile_rot = 0; for (auto ts : pl.tiles) for (int r0 = 0; r0 < ts.L; ++r0) in_tile_rot |= (1 << (ts.d + r0));
                for (int st0 = 0; st0 < N4; ++st0) {
                    if (cov[st0]) continue;
                    int st_act_rot = 0;
                    for (int i = 0; i < m; ++i) { if ((in_tile_rot >> i) & 1) continue; st_act_rot |= (((st0 >> (2 * ((origin + i) % m))) & 3) << (2 * i)); }
                    int tot = base_turns + dp[st_act_rot]; if (tot > B) continue;
                    for (auto ts : pl.tiles) {
                        if (ts.L == 2) {
                            int c0 = (st0 >> (2 * ((origin + ts.d) % m))) & 3, c1 = (st0 >> (2 * ((origin + ts.d + 1) % m))) & 3;
                            tot += tile2_cost4[ts.b][c0][c1];
                        } else if (ts.L == 3) {
                            int c0 = (st0 >> (2 * ((origin + ts.d) % m))) & 3, c1 = (st0 >> (2 * ((origin + ts.d + 1) % m))) & 3, c2 = (st0 >> (2 * ((origin + ts.d + 2) % m))) & 3;
                            tot += tile3_cost4[ts.b][c0][c1][c2];
                        } else {
                            int par = 0; for (int r0 = 0; r0 < ts.L; ++r0) par ^= PAR4[(st0 >> (2 * ((origin + ts.d + r0) % m))) & 3];
                            int bt = 3 * ts.b * (ts.L - ts.b);
                            if (4 <= ts.L && ts.L <= 7 && (ts.b == ts.L / 2 || ts.b == (ts.L + 1) / 2)) tot += bt + par;
                            else if (ts.L == 4 && (ts.b == 1 || ts.b == 3)) tot += (par == 0) ? 13 : 12;
                            else tot += bt + ((par == 0) ? 2 : 1);
                        }
                    }
                    if (tot <= B) {
                        cov[st0] = 1; --rem;
                        if (sample_plan && sample_st4 && *sample_st4 == -1 && st0 == N4 - 1) {
                            bool small_L = true;
                            for (auto ts : pl.tiles) if (ts.L > 5) small_L = false;
                            if (small_L) {
                                sample_plan->origin = origin; sample_plan->p = p; sample_plan->wmode = wmode;
                                for (int i = 0; i < 10; ++i) sample_plan->w_star[i] = pl.w_star[i];
                                sample_plan->tiles = pl.tiles;
                                *sample_st4 = st0;
                            }
                        }
                    }
                }
            }
        }
    }
    if (rem > 0) {
        int r[12], hist[12]{}, sum = 0;
        for (int i = 0; i < m; ++i) { r[i] = (y0[i] + m - i) % m; sum += r[i]; hist[r[i]]++; }
        int qt = sum / m, cut = m - 1;
        while (cut > 0 && hist[cut] <= qt) qt -= hist[cut--];
        int ft = 0; for (int i = 0; i < m; ++i) if (r[i] == cut) ++ft;
        Vec sel(ft, 0); for (int i = 0; i < qt; ++i) sel[ft - 1 - i] = 1;
        int tries = 0;
        do {
            int w[12], ti = 0;
            for (int i = 0; i < m; ++i) { int d = r[i]; if (d > cut) d -= m; else if (d == cut && sel[ti++]) d -= m; w[i] = i + d; }
            for (int mode = 0; mode < 3 && rem > 0; ++mode) {
                auto seq = ew(w, m, mode); int mex = B - 3 * int(seq.size()); if (mex < 0) continue;
                std::fill(dp.begin(), dp.begin() + N4, 99); dp[0] = 0; int sm = 0;
                for (auto [pL, pR] : seq) { step_dp_simd(dp.data(), nxt.data(), m, pL, pR, sm); sm |= (1 << pL) | (1 << pR); dp.swap(nxt); }
                for (int st = 0; st < N4; ++st) if (!cov[st] && dp[st] <= mex) { cov[st] = 1; --rem; }
            }
        } while (rem > 0 && ++tries < 8 && std::next_permutation(sel.begin(), sel.end()));
    }
}

int exact_circular_d2(const Vec& p) {
    int n = int(p.size()), sum_d = 0;
    Vec d(n);
    for (int i = 0; i < n; ++i) { d[i] = (p[i] - i + n) % n; sum_d += d[i]; }
    int q = sum_d / n;
    Vec idx(n); std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return d[a] > d[b]; });
    Vec w(n);
    for (int i = 0; i < n; ++i) w[i] = i + d[i];
    for (int i = 0; i < q; ++i) w[idx[i]] -= n;
    int inv = 0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (w[i] > w[j]) inv += (w[i] - w[j] + n - 1) / n;
            else if (w[j] > w[i] + n) inv += (w[j] - w[i] - 1) / n;
        }
    return inv;
}

// Physical centered identity tile builder for L >= 4 (used in contracted fixed-run and t=24 physical replay)
SeedTile build_centered_id_tile(int L, int b, const Vec& u_sub) {
    assert(L >= 4 && (b == L / 2 || b == (L + 1) / 2));
    int n = 3 * L, e = 3 * b;
    Vec sig(n);
    for (int i = 0; i < L; ++i)
        for (int r = 0; r < 3; ++r) sig[3 * i + r] = 3 * i + UNITS[u_sub[i]][r];
    const int N = n;
    auto pack_v = [&](const Vec& a) {
        __uint128_t v = 0;
        for (int i = 0; i < N; ++i) v = (v << 5) | unsigned(a[i]);
        return v;
    };
    std::map<__uint128_t, Vec> btab;
    Vec idn(N); std::iota(idn.begin(), idn.end(), 0);
    btab[pack_v(idn)] = {};
    std::vector<Vec> front_q = {idn};
    for (int d = 1; d <= 4; ++d) {
        std::vector<Vec> nq;
        for (const Vec& cur : front_q) {
            const Vec bw = btab[pack_v(cur)];
            for (int pos = 1; pos <= N - 3; ++pos) {
                int st = (e + pos - 1) % N;
                for (int ms : {1, -1}) {
                    Vec prev = cur;
                    int a = prev[st], bb = prev[(st+1)%N], cc = prev[(st+2)%N], dd = prev[(st+3)%N];
                    if (ms < 0) { prev[st]=bb; prev[(st+1)%N]=cc; prev[(st+2)%N]=dd; prev[(st+3)%N]=a; }
                    else        { prev[st]=dd; prev[(st+1)%N]=a;  prev[(st+2)%N]=bb; prev[(st+3)%N]=cc; }
                    auto kp = pack_v(prev);
                    if (btab.find(kp) == btab.end()) {
                        Vec nw = {ms * pos}; nw.insert(nw.end(), bw.begin(), bw.end());
                        btab.emplace(kp, std::move(nw));
                        if (d < 4) nq.push_back(std::move(prev));
                    }
                }
            }
        }
        front_q.swap(nq);
    }
    int par = 0;
    for (int u : u_sub) par ^= PAR6[u];
    int target_cap = 3 * b * (L - b) + par;
    Vec start(N);
    for (int i = 0; i < N; ++i) start[i] = (sig[i] + e) % N;
    auto lin_inv = [&](const Vec& cur) {
        int rel[24], inv = 0;
        for (int j = 0; j < N; ++j) rel[j] = (cur[(e + j) % N] - e + N) % N;
        for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) if (rel[i] > rel[j]) ++inv;
        return inv;
    };
    Vec fm, bm;
    SeedTile out;
    bool ok = false;
    std::set<std::pair<__uint128_t, int>> vis_b, vis_f;
    auto dfs_b = [&](auto& self, const Vec& cur, int rem) -> void {
        if (ok) return;
        auto kp = pack_v(cur);
        if (rem <= 4) {
            auto it = btab.find(kp);
            if (it != btab.end() && int(it->second.size()) <= rem) {
                Vec fb = bm; fb.insert(fb.end(), it->second.begin(), it->second.end());
                out = {sig, e, fm, fb}; check_seed_tile(out); ok = true; return;
            }
            if (rem == 0) return;
        }
        if (lin_inv(cur) > 3 * rem || !vis_b.insert({kp, rem}).second) return;
        struct CandB { int li, mv; Vec ch; };
        std::vector<CandB> mvs;
        for (int pos = 1; pos <= N - 3; ++pos)
            for (int dir : {1, -1}) {
                Vec ch = cur;
                int st = (e + pos - 1) % N;
                int a = ch[st], bb = ch[(st+1)%N], cc = ch[(st+2)%N], dd = ch[(st+3)%N];
                if (dir == 1) { ch[st]=bb; ch[(st+1)%N]=cc; ch[(st+2)%N]=dd; ch[(st+3)%N]=a; }
                else          { ch[st]=dd; ch[(st+1)%N]=a;  ch[(st+2)%N]=bb; ch[(st+3)%N]=cc; }
                int li = lin_inv(ch);
                if (li <= 3 * (rem - 1)) mvs.push_back({li, dir * pos, std::move(ch)});
            }
        std::sort(mvs.begin(), mvs.end(), [](const CandB& a, const CandB& b0) { return a.li < b0.li; });
        for (const auto& m0 : mvs) {
            bm.push_back(m0.mv); self(self, m0.ch, rem - 1); bm.pop_back();
            if (ok) return;
        }
    };
    auto dfs_f = [&](auto& self, const Vec& cur, int df) -> void {
        if (ok) return;
        int rem = target_cap - df;
        if (lin_inv(cur) <= 3 * rem && rem <= target_cap / 2 + 2) { dfs_b(dfs_b, cur, rem); if (ok) return; }
        auto kp = pack_v(cur);
        if (df >= target_cap / 2 + 2 || exact_circular_d2(cur) > 3 * rem || !vis_f.insert({kp, df}).second) return;
        struct CandF { int cd, li, mv; Vec ch; };
        std::vector<CandF> mvs;
        for (int pos = 1; pos <= N - 3; ++pos)
            for (int dir : {1, -1}) {
                Vec ch = cur; int st = pos - 1;
                int a = ch[st], bb = ch[st+1], cc = ch[st+2], dd = ch[st+3];
                if (dir == 1) { ch[st]=bb; ch[st+1]=cc; ch[st+2]=dd; ch[st+3]=a; }
                else          { ch[st]=dd; ch[st+1]=a;  ch[st+2]=bb; ch[st+3]=cc; }
                int cd = exact_circular_d2(ch);
                if (cd <= 3 * (rem - 1)) mvs.push_back({cd, lin_inv(ch), dir * pos, std::move(ch)});
            }
        std::sort(mvs.begin(), mvs.end(), [](const CandF& a, const CandF& b0) {
            return (a.cd != b0.cd) ? (a.cd < b0.cd) : (a.li < b0.li);
        });
        for (const auto& m0 : mvs) {
            fm.push_back(m0.mv); self(self, m0.ch, df + 1); fm.pop_back();
            if (ok) return;
        }
    };
    dfs_f(dfs_f, start, 0);
    assert(ok && int(out.front.size() + out.back.size()) <= target_cap);
    return out;
}

// Reconstructs a literal 30-site sorting word from a ContractedPlan on board (y0, u0) and verifies replay on {0..29}!
Vec build_and_replay_contracted_word(const Vec& y0, const std::array<uint8_t, 10>& u0, const ContractedPlan& cp) {
    const int m = 10, n = 30;
    int u_rot[10];
    for (int i = 0; i < m; ++i) u_rot[i] = u0[(cp.origin + i) % m];
    int in_tile = 0;
    std::vector<SeedTile> tile_objs;
    for (auto ts : cp.tiles) {
        for (int r0 = 0; r0 < ts.L; ++r0) in_tile |= (1 << (ts.d + r0));
        if (ts.L == 2) {
            tile_objs.push_back(exact_tile2_words[0][ts.b][u_rot[ts.d] + 6 * u_rot[ts.d + 1]]);
        } else if (ts.L == 3) {
            tile_objs.push_back(exact_tile3_words[0][ts.b][u_rot[ts.d] + 6 * u_rot[ts.d + 1] + 36 * u_rot[ts.d + 2]]);
        } else {
            Vec u_sub(ts.L);
            for (int r0 = 0; r0 < ts.L; ++r0) u_sub[r0] = u_rot[ts.d + r0];
            tile_objs.push_back(build_centered_id_tile(ts.L, ts.b, u_sub));
        }
    }

    // Track all 10 coarse packets across ew(cp.w_star): contracted sub-packets start at relative twist 0 and
    // may twist at intermediate crossings provided their net twist returns to 0 before ts.back is applied!
    const int p6[10] = {1, 6, 36, 216, 1296, 7776, 46656, 279936, 1679616, 10077696};

    int cw[10], who[10];
    for (int i = 0; i < m; ++i) { cw[i] = cp.w_star[i]; who[i] = i; }
    struct StepInfo { int pos_s, pL, pR; };
    std::vector<StepInfo> steps;
    while (true) {
        bool ok = true; for (int i = 0; i < m; ++i) if (cw[i] != i) { ok = false; break; }
        if (ok) break;
        for (int k = 0; k < m; ++k) {
            int s = (cp.wmode == 0) ? k : (m - 1 - k), t = (s + 1) % m;
            bool inv = (s < m - 1) ? (cw[s] > cw[s + 1]) : (cw[m - 1] > cw[0] + m);
            if (inv) {
                steps.push_back({s, who[s], who[t]});
                if (s < m - 1) std::swap(cw[s], cw[t]);
                else { int wl = cw[m - 1] - m, wr = cw[0] + m; cw[m - 1] = wr; cw[0] = wl; }
                std::swap(who[s], who[t]);
                break;
            }
        }
    }

    int tile_len = 0;
    for (const auto& tl : tile_objs) tile_len += int(tl.front.size() + tl.back.size());
    int T = int(steps.size());
    int mex = 76 - 3 * T - tile_len;
    assert(mex >= 0);
    int last_step[10]; std::fill(last_step, last_step + 10, -1);
    for (int step = 0; step < T; ++step) {
        last_step[steps[step].pL] = step;
        last_step[steps[step].pR] = step;
    }
    int start_st = 0, start_nz = 0;
    for (int i = 0; i < m; ++i) {
        int gi = ((in_tile >> i) & 1) ? 0 : u_rot[i];
        if (last_step[i] == -1) assert(gi == 0);
        start_st += gi * p6[i];
        if (gi != 0) ++start_nz;
    }
    struct LayerVal { uint8_t cost, nz, ab; int prev_st; };
    std::vector<std::map<int, LayerVal>> layers(T + 1);
    layers[0][start_st] = {0, uint8_t(start_nz), 0, -1};
    for (int step = 0; step < T; ++step) {
        int pL = steps[step].pL, pR = steps[step].pR;
        bool lastL = (step == last_step[pL]), lastR = (step == last_step[pR]);
        auto& nxt = layers[step + 1];
        for (const auto& [st, info] : layers[step]) {
            int gL = (st / p6[pL]) % 6, gR = (st / p6[pR]) % 6;
            int a_lo = lastR ? gR : 0, a_hi = lastR ? gR : 5;
            int b_lo = lastL ? gL : 0, b_hi = lastL ? gL : 5;
            for (int a = a_lo; a <= a_hi; ++a) {
                int nR = comp6[gR][inv6[a]];
                int d_nzR = (nR != 0) - (gR != 0);
                for (int b = b_lo; b <= b_hi; ++b) {
                    uint8_t nc = uint8_t(info.cost + H6[a][b]);
                    if (nc > mex) continue;
                    int nL = comp6[gL][inv6[b]];
                    int nnz = int(info.nz) + d_nzR + ((nL != 0) - (gL != 0));
                    if (int(nc) + (nnz + 1) / 2 > mex) continue;
                    int nst = st + (nL - gL) * p6[pL] + (nR - gR) * p6[pR];
                    auto it = nxt.find(nst);
                    if (it == nxt.end() || nc < it->second.cost)
                        nxt[nst] = {nc, uint8_t(nnz), uint8_t(a + 6 * b), st};
                }
            }
        }
    }
    assert(layers[T].count(0));

    std::vector<std::pair<int, int>> mults(T);
    int cur_st = 0;
    for (int step = T; step >= 1; --step) {
        const auto& lv = layers[step].at(cur_st);
        mults[step - 1] = {lv.ab % 6, lv.ab / 6};
        cur_st = lv.prev_st;
    }
    assert(cur_st == start_st);

    Vec w_rot;
    for (size_t ti = 0; ti < cp.tiles.size(); ++ti)
        for (int mv : shifted_w(tile_objs[ti].front, 3 * cp.tiles[ti].d, n)) w_rot.push_back(mv);
    for (int step = 0; step < T; ++step) {
        auto [a, b] = mults[step];
        for (int mv : shifted_w(H6_words[a][b], 3 * steps[step].pos_s, n)) w_rot.push_back(mv);
    }
    for (size_t ti = 0; ti < cp.tiles.size(); ++ti)
        for (int mv : shifted_w(tile_objs[ti].back, 3 * ((cp.tiles[ti].d + cp.p) % m), n)) w_rot.push_back(mv);

    Vec full_w = shifted_w(w_rot, 3 * cp.origin, n);
    assert(int(full_w.size()) <= 76);
    Vec board(n);
    for (int i = 0; i < m; ++i)
        for (int r = 0; r < 3; ++r) board[3 * i + r] = 3 * y0[i] + UNITS[u0[i]][r];
    apply_circle_word(board, full_w);
    for (int i = 0; i < n; ++i) assert(board[i] == i);
    return full_w;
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
    std::string cert_path = (argc >= 2) ? argv[1] : "ten_bin_restored_certificates.txt";
    const unsigned n_threads = std::max(1u, std::min(12u, std::thread::hardware_concurrency()));

    // ==================== [1/5] Local Algebra, Cut Envelopes & SeedTile Replay ====================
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
    std::cout << "[1/5] Verified 6/9-site BFS tables, 4-class quotient algebra, universal cycle/path/relay bounds,\n"
              << "      " << (rep_cut2 + rep_cut3) << " cut-preserving 6/9-site words, and physically replayed all "
              << seeds.size() << " SeedTiles (" << replayed_k4 << " Klein-4 images) from " << cert_path << ".\n";

    // ==================== [2/5] Exhaustive S_10 = 3,628,800 Coarse Scan & Symmetry-Transfer Audit ====================
    std::vector<std::pair<Vec, int>> reps190;
    {
        struct PrefixRes {
            uint64_t sc_600[6]{}, sc_477[6]{}, sc_omitted[6]{};
            uint64_t full_range_layers[26]{};
            std::vector<std::pair<Vec, int>> rem_451, rem_16;
        };
        std::vector<PrefixRes> pres(10);
        std::vector<std::thread> pool;
        for (int p0 = 0; p0 < 10; ++p0) pool.emplace_back([&, p0]() {
            auto& pr = pres[p0];
            std::array<int, 9> rest = {1,2,3,4,5,6,7,8,9};
            std::array<int, 10> y;
            do {
                y[0] = p0;
                for (int i = 1; i < 10; ++i) y[i] = (rest[i - 1] + p0) % 10;
                bool is_min = true;
                for (int s = 1; s < 10; ++s) {
                    int cmp = 0;
                    for (int i = 0; i < 10; ++i) {
                        int v = (y[(s + i) % 10] - s + 10) % 10;
                        if (v != y[i]) { cmp = (v < y[i]) ? -1 : 1; break; }
                    }
                    if (cmp < 0) { is_min = false; break; }
                }
                if (!is_min) continue;
                int tv = 0, dv = 0;
                int s600 = classify_s10_orbit_full(y, tv, dv, true,  true);
                int s477 = classify_s10_orbit_full(y, tv, dv, false, true);
                pr.sc_600[0]++; pr.sc_600[s600]++;
                pr.sc_477[0]++; pr.sc_477[s477]++;
                if (s600 >= 2) {
                    assert(dv == 10 && 18 <= tv && tv <= 25);
                    pr.full_range_layers[tv]++;
                }
                // Verify Stage-2 survivor identity between (600) and (477)
                assert((s600 >= 3) == (s477 >= 3));
                if (s600 >= 3) {
                    int som = classify_s10_orbit_full(y, tv, dv, true, false);
                    pr.sc_omitted[som]++;
                    if (som == 5) pr.rem_16.push_back({Vec(y.begin(), y.end()), tv});
                }
                if (s600 == 5) pr.rem_451.push_back({Vec(y.begin(), y.end()), tv});
            } while (std::next_permutation(rest.begin(), rest.end()));
        });
        for (auto& th : pool) th.join();

        uint64_t sc600[6]{}, sc477[6]{}, layers[26]{};
        std::vector<std::pair<Vec, int>> orbits451, orbits16;
        for (auto& pr : pres) {
            for (int i = 0; i < 6; ++i) { sc600[i] += pr.sc_600[i]; sc477[i] += pr.sc_477[i]; }
            for (int t = 0; t <= 25; ++t) layers[t] += pr.full_range_layers[t];
            for (auto& o : pr.rem_451) orbits451.push_back(std::move(o));
            for (auto& o : pr.rem_16)  orbits16.push_back(std::move(o));
        }
        std::sort(orbits451.begin(), orbits451.end());
        std::sort(orbits16.begin(),  orbits16.end());

        uint64_t tot_orb    = sc600[0];
        uint64_t after_477  = sc477[0] - sc477[1];
        uint64_t after_600  = sc600[0] - sc600[1];
        uint64_t after_cov  = after_600 - sc600[2];
        uint64_t after_pre  = after_cov - sc600[3];
        uint64_t after_runs = after_pre - sc600[4];

        assert(tot_orb    == 363288ULL);
        assert(after_477  == 116052ULL);
        assert(after_600  == 52168ULL);
        assert(after_cov  == 758ULL && (after_477 - sc477[2]) == 758ULL);
        assert(after_pre  == 758ULL);
        assert(after_runs == 451ULL && orbits451.size() == 451ULL);
        assert(orbits16.size() == 16ULL);

        int rem_by_t[26]{}, cls_by_t[26]{};
        std::map<Vec, int> rep_index;
        int sym_transfers_checked = 0;
        const std::array<int, 10> U_TEST = {1, 3, 5, 2, 4, 0, 1, 3, 5, 2};
        for (const auto& [y, tv] : orbits451) {
            rem_by_t[tv]++;
            Vec c = canon_sym(y);
            if (rep_index.find(c) == rep_index.end()) {
                rep_index[c] = int(reps190.size());
                reps190.push_back({c, tv});
                cls_by_t[tv]++;
            }
            // Explicit physical 30-site symmetry-transfer audit (y -> c under C_2 x D_10, order 40):
            bool mapped = false;
            Vec y_inv(10);
            for (int i = 0; i < 10; ++i) y_inv[y[i]] = i;
            for (int inv_f : {0, 1}) {
                const Vec& base = inv_f ? y_inv : y;
                for (int refl_f : {0, 1})
                    for (int s = 0; s < 10; ++s) {
                        Vec b(10), img(10);
                        for (int i = 0; i < 10; ++i) b[i] = refl_f ? (9 - base[9 - i]) : base[i];
                        for (int i = 0; i < 10; ++i) img[i] = (b[(s + i) % 10] - s + 10) % 10;
                        if (img == c && !mapped) {
                            mapped = true;
                            // Construct full 30-site board x over y, map x -> x_c over c, verify x_c in S_3 \wr S_10 over c,
                            // and verify 4-cycle length invariance on a 5-move physical probe word!
                            Vec x(30);
                            for (int i = 0; i < 10; ++i)
                                for (int q = 0; q < 3; ++q) x[3 * i + q] = 3 * y[i] + UNITS[U_TEST[i]][q];
                            Vec x1(30);
                            if (inv_f) { for (int j = 0; j < 30; ++j) x1[x[j]] = j; }
                            else x1 = x;
                            Vec x2(30);
                            if (refl_f) { for (int j = 0; j < 30; ++j) x2[j] = 29 - x1[29 - j]; }
                            else x2 = x1;
                            Vec xc(30);
                            for (int j = 0; j < 30; ++j) xc[j] = (x2[(j + 3 * s) % 30] - 3 * s + 30) % 30;
                            for (int i = 0; i < 10; ++i) {
                                int cb = xc[3 * i] / 3;
                                assert(cb == c[i]);
                                Perm3 up = {xc[3 * i] % 3, xc[3 * i + 1] % 3, xc[3 * i + 2] % 3};
                                assert(std::find(UNITS.begin(), UNITS.end(), up) != UNITS.end());
                            }
                            // Verify word transfer: apply a 4-move word W_c to xc, get residual, transfer W_c back to x!
                            const Vec W_probe = {1, -7, 14, -28};
                            Vec xc_after = xc;
                            apply_circle_word(xc_after, W_probe);
                            // Pull W_probe back through shift s, refl_f, and inv_f (for inv_f, if W_c(xc) = id, undo_w(W_c)(xc^-1) = id):
                            Vec W_x2 = shifted_w(W_probe, 3 * s, 30);
                            Vec W_x1 = W_x2;
                            if (refl_f) {
                                for (int& mv : W_x1) {
                                    int sgn = (mv > 0) ? -1 : 1;
                                    int pos = ((30 - std::abs(mv) - 3) % 30 + 30) % 30 + 1;
                                    mv = sgn * pos;
                                }
                            }
                            assert(W_x1.size() == W_probe.size());
                            Vec x1_after = x1;
                            apply_circle_word(x1_after, W_x1);
                            // Check x1_after relates to xc_after via refl_f + shift s!
                            for (int j = 0; j < 30; ++j) {
                                int x2_j = refl_f ? (29 - x1_after[29 - j]) : x1_after[j];
                                assert(((x2_j - 3 * s + 30) % 30) == xc_after[(j - 3 * s + 30) % 30]);
                            }
                            ++sym_transfers_checked;
                        }
                    }
            }
            assert(mapped);
        }
        assert(sym_transfers_checked == 451);
        assert(rem_by_t[22] == 368 && rem_by_t[23] == 78 && rem_by_t[24] == 5);
        assert(reps190.size() == 190 && cls_by_t[22] == 142 && cls_by_t[23] == 43 && cls_by_t[24] == 5);

        std::cout << "[2/5] Verified exact S_10 coarse-orbit funnel across all 3,628,800 permutations:\n"
                  << "      363,288 -> 116,052 [after (477)] / 52,168 [after (600); t=18..25 layers: ";
        for (int t = 18; t <= 25; ++t) std::cout << layers[t] << (t < 25 ? "," : "");
        std::cout << "]\n      -> 758 (cycle/path/relay cover) -> 758 (2-/3-bin pre-sort)\n"
                  << "      -> 451 cyclic orbits (368 at t=22, 78 at t=23, 5 at t=24; vs 16 with omitted 3*b*(L-b))\n"
                  << "      -> 190 symmetry classes (142 + 43 + 5), with all " << sym_transfers_checked
                  << " physical 30-site symmetry transfers verified.\n";
    }

    // ==================== [3/5] Complete Certification of All 190 Residual Classes ====================
    std::map<std::pair<Vec, int>, std::vector<uint8_t>> memo6;
    std::map<std::tuple<Vec, int, int>, SeedTile> seed_tile_lookup;
    std::map<std::tuple<Vec, int, int>, uint8_t> seed_k8;
    std::vector<std::tuple<Vec, std::array<uint8_t, 10>, ContractedPlan>> contracted_samples;
    {
        const int m = 10, B = 76, N4 = 1 << 20;
        const std::vector<int> EXP4[4] = {{0}, {1, 2}, {3, 4}, {5}};
        std::set<std::pair<Vec, int>> keys;
        for (const auto& [ry, tv] : reps190) {
            (void)tv;
            for (int p = 3; p <= 7; ++p)
                for (int s = 0; s < m; ++s) {
                    int vp[10];
                    for (int i = 0; i < m; ++i) vp[i] = (ry[(s + i) % m] - s - p + 2 * m) % m;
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
                            if (rect > B - 4) continue;
                            register_key_recursive(vL, bL, keys);
                            register_key_recursive(vR, bR, keys);
                        }
                    }
                    Vec cuts = {0}; int mx = -1; bool ok = true;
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
                                    if (rect > B - 6) continue;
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
                auto lkey = std::make_tuple(v, b, code);
                auto it_lk = seed_tile_lookup.find(lkey);
                if (it_lk == seed_tile_lookup.end() || len < int(it_lk->second.front.size() + it_lk->second.back.size()))
                    seed_tile_lookup[lkey] = eq;
                if (k == 8) {
                    auto it8 = seed_k8.find(lkey);
                    if (it8 == seed_k8.end() || len < it8->second) seed_k8[lkey] = uint8_t(len);
                    continue;
                }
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
        struct Sp2_8 { int s, kL, bS, b8, vcS, rect; Vec v8; };
        struct Sp3 { int s, k0, k1, k2, rect; const std::vector<uint8_t>* p0; const std::vector<uint8_t>* p1; const std::vector<uint8_t>* p2; };
        struct CutSp { int s, p, kS, vcS, kh, req_cm; Vec keep; std::vector<std::pair<int, int>> blks; Vec vB, vh; };
        struct PS {
            std::vector<Sp2> s2;
            std::vector<Sp2_8> s2_8;
            std::vector<Sp3> s3;
            std::vector<CutSp> cs;
            bool preskip_ok = false;
        };

        auto build_ps = [&](const Vec& ry) -> PS {
            PS ps;
            for (int p = 3; p <= 7; ++p)
                for (int s = 0; s < m; ++s) {
                    int vp[10];
                    for (int i = 0; i < m; ++i) vp[i] = (ry[(s + i) % m] - s - p + 2 * m) % m;
                    for (int kL = 2; kL <= m - 2; ++kL) {
                        int kR = m - kL; bool ok = true;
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
                                    ps.s2.push_back(cur_sp); grp.push_back(cur_sp);
                                }
                            }
                            if (!ps.preskip_ok && !grp.empty() && grp.size() <= 8) {
                                int r = int(grp.size()), NL = pow6(kL), NR = pow6(kR);
                                std::vector<uint64_t> uL(NL, 0), uR(NR, 0);
                                for (int j = 0; j < r; ++j) {
                                    for (int i = 0; i < NL; ++i) uL[i] |= (uint64_t((*grp[j].pL)[i]) << (8 * j));
                                    for (int i = 0; i < NR; ++i) uR[i] |= (uint64_t((*grp[j].pR)[i]) << (8 * j));
                                }
                                std::sort(uL.begin(), uL.end()); uL.erase(std::unique(uL.begin(), uL.end()), uL.end());
                                std::sort(uR.begin(), uR.end()); uR.erase(std::unique(uR.begin(), uR.end()), uR.end());
                                if (uint64_t(uL.size()) * uint64_t(uR.size()) <= 50000ULL) {
                                    bool all_ok = true;
                                    for (uint64_t tL : uL) {
                                        for (uint64_t tR : uR) {
                                            bool hit = false;
                                            for (int j = 0; j < r; ++j)
                                                if (grp[j].rect + int((tL >> (8 * j)) & 0xFF) + int((tR >> (8 * j)) & 0xFF) <= B) { hit = true; break; }
                                            if (!hit) { all_ok = false; break; }
                                        }
                                        if (!all_ok) break;
                                    }
                                    if (all_ok) ps.preskip_ok = true;
                                }
                            }
                        }
                        if ((kL == 2 || kL == 8) && !seed_k8.empty()) {
                            Vec vS, v8;
                            if (kL == 2) { vS = {vp[0], vp[1]}; for (int i = 0; i < 8; ++i) v8.push_back(vp[2 + i] - 2); }
                            else         { for (int i = 0; i < 8; ++i) v8.push_back(vp[i]); vS = {vp[8] - 8, vp[9] - 8}; }
                            int vcS = (vS[0] == 1) ? 1 : 0;
                            for (int bS = std::max(0, p - 8); bS <= std::min(2, p); ++bS) {
                                int b8 = p - bS, rect = 3 * (bS * (8 - b8) + b8 * (2 - bS));
                                ps.s2_8.push_back({s, kL, bS, b8, vcS, rect, v8});
                            }
                        }
                        if (kL == 2 || kL == 8 || kL == 3 || kL == 7) {
                            int kS = std::min(kL, 10 - kL), kB = 10 - kS;
                            Vec vS, vB;
                            if (kL <= 3) { for (int i = 0; i < kS; ++i) vS.push_back(vp[i]); for (int i = 0; i < kB; ++i) vB.push_back(vp[kS + i] - kS); }
                            else         { for (int i = 0; i < kB; ++i) vB.push_back(vp[i]); for (int i = 0; i < kS; ++i) vS.push_back(vp[kB + i] - kB); }
                            int vcS = (kS == 2) ? ((vS[0] == 1) ? 1 : 0)
                                                : int(std::find(UNITS.begin(), UNITS.end(), Perm3{vS[0], vS[1], vS[2]}) - UNITS.begin());
                            std::vector<std::vector<std::pair<int, int>>> cands_sub;
                            for (int a = 1; a <= kB - 4; ++a) if (vB[a] == a && vB[a + 1] == a + 1 && vB[a + 2] == a + 2) cands_sub.push_back({{a, 3}});
                            Vec subs2;
                            for (int a = 1; a <= kB - 3; ++a) if (std::min(vB[a], vB[a + 1]) == a && std::max(vB[a], vB[a + 1]) == a + 1) subs2.push_back(a);
                            for (size_t i1 = 0; i1 < subs2.size(); ++i1) {
                                cands_sub.push_back({{subs2[i1], 2}});
                                for (size_t i2 = i1 + 1; i2 < subs2.size(); ++i2) if (subs2[i2] >= subs2[i1] + 2) cands_sub.push_back({{subs2[i1], 2}, {subs2[i2], 2}});
                            }
                            for (const auto& blks : cands_sub) {
                                int rem_m = 0; for (auto [a, L] : blks) for (int j = a; j < a + L; ++j) rem_m |= (1 << j);
                                Vec keep; for (int j = 0; j < kB; ++j) if (!((rem_m >> j) & 1)) keep.push_back(j);
                                int kh = int(keep.size()); if (kh < 4 || kh > 6) continue;
                                Vec vals; for (int j : keep) vals.push_back(vB[j]);
                                Vec svals = vals; std::sort(svals.begin(), svals.end());
                                Vec vh(kh); for (int q = 0; q < kh; ++q) vh[q] = int(std::find(svals.begin(), svals.end(), vals[q]) - svals.begin());
                                int req_cm = 0, rem_so_far = 0;
                                for (auto [a, L] : blks) { req_cm |= (1 << (a - rem_so_far)); rem_so_far += L; }
                                ps.cs.push_back({s, p, (kL <= 3 ? kL : -kS), vcS, kh, req_cm, keep, blks, vB, vh});
                            }
                        }
                    }
                    Vec cuts = {0}; int mx = -1; bool ok = true;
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
                                        ps.s3.push_back(cur_s3); grp3.push_back(cur_s3);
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
                                if (uint64_t(u0.size()) * uint64_t(u1.size()) * uint64_t(u2.size()) <= 50000ULL) {
                                    bool all_ok = true;
                                    for (uint64_t t0 : u0) {
                                        for (uint64_t t1 : u1) {
                                            for (uint64_t t2 : u2) {
                                                bool hit = false;
                                                for (int j = 0; j < r; ++j)
                                                    if (grp3[j].rect + int((t0 >> (8 * j)) & 0xFF) + int((t1 >> (8 * j)) & 0xFF) + int((t2 >> (8 * j)) & 0xFF) <= B) { hit = true; break; }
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
                }
            std::sort(ps.s2.begin(), ps.s2.end(), [](const Sp2& a, const Sp2& b) { return a.rect < b.rect; });
            std::sort(ps.s3.begin(), ps.s3.end(), [](const Sp3& a, const Sp3& b) { return a.rect < b.rect; });
            return ps;
        };

        std::vector<PS> all_ps(reps190.size());
        int preskipped = 0;
        for (size_t idx = 0; idx < reps190.size(); ++idx) {
            all_ps[idx] = build_ps(reps190[idx].first);
            if (all_ps[idx].preskip_ok) ++preskipped;
        }

        std::atomic<size_t> nxt_cls{0};
        std::atomic<uint64_t> grand_unres{0};
        std::mutex samp_mtx;
        std::vector<std::thread> pool;
        for (unsigned tid = 0; tid < n_threads; ++tid) pool.emplace_back([&]() {
            std::vector<uint8_t> cov(N4), dp(N4), nxt(N4);
            while (true) {
                size_t idx = nxt_cls.fetch_add(1);
                if (idx >= reps190.size()) break;
                const PS& ps = all_ps[idx];
                if (ps.preskip_ok) continue;
                int rem = 0, samp_st4 = -1;
                ContractedPlan cp_samp{};
                compute_fast_cov4(reps190[idx].first, m, B, (reps190[idx].second >= 23) ? 60 : 20, cov, dp, nxt, rem, &cp_samp, &samp_st4);
                if (samp_st4 != -1) {
                    std::array<uint8_t, 10> u_all5; u_all5.fill(5);
                    std::lock_guard<std::mutex> lk(samp_mtx);
                    contracted_samples.push_back({reps190[idx].first, u_all5, cp_samp});
                }
                if (rem == 0) continue;
                uint64_t loc_unres = 0;
                for (int st4 = 0; st4 < N4; ++st4) if (!cov[st4]) {
                    std::array<uint8_t, 10> u{};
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
                                int kS = std::abs(c.kS), kB = 10 - kS;
                                int uh[10]; for (int i = 0; i < 10; ++i) uh[i] = u[(c.s + i) % 10];
                                int uS[3], uB[8];
                                if (c.kS > 0) { for (int i = 0; i < kS; ++i) uS[i] = uh[i]; for (int i = 0; i < kB; ++i) uB[i] = uh[kS + i]; }
                                else          { for (int i = 0; i < kB; ++i) uB[i] = uh[i]; for (int i = 0; i < kS; ++i) uS[i] = uh[kB + i]; }
                                Vec uh_h(c.kh); for (int q = 0; q < c.kh; ++q) uh_h[q] = uB[c.keep[q]];
                                for (int bS = 0; bS <= kS; ++bS) {
                                    int bB = c.p - bS; if (bB < 0 || bB > kB) continue;
                                    int cS = (kS == 2) ? exact_tile2[c.vcS][bS][uS[0] + 6 * uS[1]]
                                                       : exact_tile3[c.vcS][bS][uS[0] + 6 * uS[1] + 36 * uS[2]];
                                    int rect = 3 * (bS * (kB - bB) + bB * (kS - bS));
                                    bool hit = false;
                                    auto rec = [&](auto& self_r, size_t bi_i, int sbi, int sci, int sar) -> void {
                                        if (hit) return;
                                        if (bi_i == c.blks.size()) {
                                            int bh = bB - sbi; if (bh < 0 || bh > c.kh) return;
                                            auto ith = cut_hosts.find({c.vh, bh, uh_h}); if (ith == cut_hosts.end()) return;
                                            int cross = 3 * (bB * (kB - bB) - bh * (c.kh - bh) - sar);
                                            for (const auto& ce : ith->second)
                                                if ((ce.cut_mask & c.req_cm) == c.req_cm && rect + cS + sci + cross + ce.len <= B) { hit = true; return; }
                                            return;
                                        }
                                        auto [a, L] = c.blks[bi_i];
                                        if (L == 2) {
                                            int vc = (c.vB[a] == a + 1) ? 1 : 0;
                                            for (int bi = 0; bi <= 2; ++bi) self_r(self_r, bi_i + 1, sbi + bi, sci + exact_tile2[vc][bi][uB[a] + 6 * uB[a + 1]], sar + bi * (2 - bi));
                                        } else {
                                            int idx3 = uB[a] + 6 * uB[a + 1] + 36 * uB[a + 2];
                                            for (int bi = 0; bi <= 3; ++bi) self_r(self_r, bi_i + 1, sbi + bi, sci + exact_tile3[0][bi][idx3], sar + bi * (3 - bi));
                                        }
                                    };
                                    rec(rec, 0, 0, 0, 0);
                                    if (hit) return;
                                }
                            }
                            for (const auto& sp8 : ps.s2_8) {
                                int uh[10]; for (int i = 0; i < 10; ++i) uh[i] = u[(sp8.s + i) % 10];
                                int uS0, uS1, c8 = 0;
                                if (sp8.kL == 2) {
                                    uS0 = uh[0]; uS1 = uh[1];
                                    for (int i = 7; i >= 0; --i) c8 = 6 * c8 + uh[2 + i];
                                } else {
                                    for (int i = 7; i >= 0; --i) c8 = 6 * c8 + uh[i];
                                    uS0 = uh[8]; uS1 = uh[9];
                                }
                                auto it8 = seed_k8.find({sp8.v8, sp8.b8, c8});
                                if (it8 != seed_k8.end() && sp8.rect + exact_tile2[sp8.vcS][sp8.bS][uS0 + 6 * uS1] + it8->second <= B) return;
                            }
                            ++loc_unres;
                        } else {
                            for (int val : EXP4[(st4 >> (2 * pos)) & 3]) { u[pos] = uint8_t(val); self(self, pos + 1); }
                        }
                    };
                    enum_u(enum_u, 0);
                }
                if (loc_unres > 0) grand_unres.fetch_add(loc_unres);
            }
        });
        for (auto& th : pool) th.join();
        assert(grand_unres.load() == 0ULL);
        std::cout << "[3/5] Certified d_4(x) <= 76 = B_30 across ALL 190 symmetry classes x 6^10 = 60,466,176 internal orders\n"
                  << "      (0 unresolved out of 219,419,659,468,800 boards in S_3 \\wr S_10; "
                  << preskipped << " classes pre-certified by exact multi-bL block-product check).\n" << std::flush;
    }

    // ==================== [4/5] Physical 30-Site Replay of Contracted Fixed-Run & t=24 Constructions ====================
    {
        assert(!contracted_samples.empty());
        std::atomic<size_t> nxt_cs{0};
        std::atomic<int> max_c_at{0};
        std::vector<std::thread> cs_pool;
        for (unsigned tid = 0; tid < n_threads; ++tid) cs_pool.emplace_back([&]() {
            int loc_max = 0;
            while (true) {
                size_t ci = nxt_cs.fetch_add(1);
                if (ci >= contracted_samples.size()) break;
                const auto& [ry, u0, cp] = contracted_samples[ci];
                Vec w30 = build_and_replay_contracted_word(ry, u0, cp);
                loc_max = std::max(loc_max, int(w30.size()));
            }
            int prev = max_c_at.load();
            while (loc_max > prev && !max_c_at.compare_exchange_weak(prev, loc_max)) {}
        });
        for (auto& th : cs_pool) th.join();
        int contracted_replayed = int(contracted_samples.size()), max_c_len = max_c_at.load();

        // Reconstruct and physically replay literal <= 75-turn 30-site words:
        // (i) all 4 hard 24-site (2 + 8) SeedTile boards on t=22 Class 18 y = (0,6,5,8,9,2,1,7,3,4), and
        // (ii) all direct join_two (Sp2 / Sp3) odd (0,0,1,9) boards across the 5 t=24 residual classes
        //      (all 100 t=24 and 20 Class-18 odd (0,0,1,9) boards, including cut-preserving insert_many wrappers,
        //       are replayed end-to-end in verify_ten_twisted_triples_restored.py).
        int c18_k8_replayed = 0;
        {
            const Vec y18 = {0, 6, 5, 8, 9, 2, 1, 7, 3, 4};
            const std::pair<int, int> hard4[4] = {{6, 3}, {5, 4}, {2, 3}, {1, 4}};
            for (auto [pos3, val3] : hard4) {
                std::array<uint8_t, 10> u; u.fill(5); u[pos3] = uint8_t(val3);
                bool hit = false;
                Vec best_w;
                for (int p = 3; p <= 7 && !hit; ++p)
                    for (int s = 0; s < 10 && !hit; ++s) {
                        int vp[10]; for (int i = 0; i < 10; ++i) vp[i] = (y18[(s + i) % 10] - s - p + 20) % 10;
                        for (int kL : {2, 8}) {
                            bool ok = true; for (int i = 0; i < kL; ++i) if (vp[i] >= kL) ok = false;
                            if (!ok) continue;
                            Vec vS, v8; int uS0, uS1, c8 = 0;
                            if (kL == 2) {
                                vS = {vp[0], vp[1]}; for (int i = 0; i < 8; ++i) v8.push_back(vp[2 + i] - 2);
                                uS0 = u[s % 10]; uS1 = u[(s + 1) % 10];
                                for (int i = 7; i >= 0; --i) c8 = 6 * c8 + u[(s + 2 + i) % 10];
                            } else {
                                for (int i = 0; i < 8; ++i) v8.push_back(vp[i]); vS = {vp[8] - 8, vp[9] - 8};
                                for (int i = 7; i >= 0; --i) c8 = 6 * c8 + u[(s + i) % 10];
                                uS0 = u[(s + 8) % 10]; uS1 = u[(s + 9) % 10];
                            }
                            int vcS = (vS[0] == 1) ? 1 : 0;
                            for (int bS = std::max(0, p - 8); bS <= std::min(2, p); ++bS) {
                                int b8 = p - bS;
                                auto it8 = seed_tile_lookup.find({v8, b8, c8});
                                if (it8 == seed_tile_lookup.end()) continue;
                                const SeedTile& tS = exact_tile2_words[vcS][bS][uS0 + 6 * uS1];
                                SeedTile joined = (kL == 2) ? join_two(tS, it8->second) : join_two(it8->second, tS);
                                Vec cand = shifted_w(physical_word(joined), 3 * s, 30);
                                if (int(cand.size()) <= 75) { best_w = std::move(cand); hit = true; break; }
                            }
                            if (hit) break;
                        }
                    }
                assert(hit && !best_w.empty() && int(best_w.size()) <= 75);
                Vec board(30);
                for (int i = 0; i < 10; ++i)
                    for (int r = 0; r < 3; ++r) board[3 * i + r] = 3 * y18[i] + UNITS[u[i]][r];
                assert(perm_parity(board) == 1);
                apply_circle_word(board, best_w);
                for (int i = 0; i < 30; ++i) assert(board[i] == i);
                ++c18_k8_replayed;
            }
            assert(c18_k8_replayed == 4);
        }

        auto build_block_tile = [&](auto& self, const Vec& v, int b, const Vec& u_sub) -> std::optional<SeedTile> {
            int k = int(v.size()), code = 0, p6k = 1;
            for (int i = 0; i < k; ++i) { code += u_sub[i] * p6k; p6k *= 6; }
            if (k == 1) {
                if (u_sub[0] == 0 && (b == 0 || b == 1)) return SeedTile{{0, 1, 2}, 3 * b, {}, {}};
                return std::nullopt;
            }
            if (k == 2) return exact_tile2_words[(v[0] == 1) ? 1 : 0][b][code];
            if (k == 3) {
                Perm3 pv = {v[0], v[1], v[2]};
                int vc = int(std::find(UNITS.begin(), UNITS.end(), pv) - UNITS.begin());
                return exact_tile3_words[vc][b][code];
            }
            bool is_id = true; for (int i = 0; i < k; ++i) if (v[i] != i) is_id = false;
            int target_len = int(memo6.at({v, b})[code]);
            auto it_s = seed_tile_lookup.find({v, b, code});
            if (it_s != seed_tile_lookup.end() && int(it_s->second.front.size() + it_s->second.back.size()) <= target_len)
                return it_s->second;
            if (is_id && k <= 5 && (b == k / 2 || b == (k + 1) / 2)) return build_centered_id_tile(k, b, u_sub);
            for (int j = 1; j < k; ++j) {
                bool ok = true; for (int i = 0; i < j; ++i) if (v[i] >= j) ok = false;
                if (!ok) continue;
                Vec vL(v.begin(), v.begin() + j), vR(k - j);
                for (int i = 0; i < k - j; ++i) vR[i] = v[j + i] - j;
                Vec uL(u_sub.begin(), u_sub.begin() + j), uR(u_sub.begin() + j, u_sub.end());
                int cL = 0, cR = 0;
                for (int i = j - 1; i >= 0; --i) cL = 6 * cL + uL[i];
                for (int i = k - j - 1; i >= 0; --i) cR = 6 * cR + uR[i];
                for (int bL = std::max(0, b - (k - j)); bL <= std::min(j, b); ++bL) {
                    int bR = b - bL, rect = 3 * (bL * (k - j - bR) + bR * (j - bL));
                    auto itL = memo6.find({vL, bL}), itR = memo6.find({vR, bR});
                    if (itL != memo6.end() && itR != memo6.end() && rect + itL->second[cL] + itR->second[cR] <= target_len) {
                        auto tL = self(self, vL, bL, uL), tR = self(self, vR, bR, uR);
                        if (tL && tR) return join_two(*tL, *tR);
                    }
                }
            }
            return std::nullopt;
        };

        int t24_replayed = 0, max_t24_len = 0;
        for (const auto& y_arr : T24_CLASSES) {
            Vec ry(y_arr.begin(), y_arr.end());
            for (int pos3 = 0; pos3 < 10; ++pos3)
                for (int val3 : {3, 4}) {
                    std::array<uint8_t, 10> u; u.fill(5); u[pos3] = uint8_t(val3);
                    bool hit = false;
                    Vec best_w;
                    for (int p = 3; p <= 7 && !hit; ++p)
                        for (int s = 0; s < 10 && !hit; ++s) {
                            int vp[10]; for (int i = 0; i < 10; ++i) vp[i] = (ry[(s + i) % 10] - s - p + 20) % 10;
                            for (int kL = 2; kL <= 8 && !hit; ++kL) {
                                int kR = 10 - kL; if (kL > 7 || kR > 7) continue;
                                bool ok = true; for (int i = 0; i < kL; ++i) if (vp[i] >= kL) ok = false;
                                if (!ok) continue;
                                Vec vL(vp, vp + kL), vR(kR); for (int i = 0; i < kR; ++i) vR[i] = vp[kL + i] - kL;
                                Vec uL(kL), uR(kR);
                                for (int i = 0; i < kL; ++i) uL[i] = u[(s + i) % 10];
                                for (int i = 0; i < kR; ++i) uR[i] = u[(s + kL + i) % 10];
                                int cL = 0, cR = 0;
                                for (int i = kL - 1; i >= 0; --i) cL = 6 * cL + uL[i];
                                for (int i = kR - 1; i >= 0; --i) cR = 6 * cR + uR[i];
                                for (int bL = std::max(0, p - kR); bL <= std::min(kL, p); ++bL) {
                                    int bR = p - bL, rect = 3 * (bL * (kR - bR) + bR * (kL - bL));
                                    auto itL = memo6.find({vL, bL}), itR = memo6.find({vR, bR});
                                    if (itL != memo6.end() && itR != memo6.end() && rect + itL->second[cL] + itR->second[cR] <= 76) {
                                        auto tL = build_block_tile(build_block_tile, vL, bL, uL);
                                        auto tR = build_block_tile(build_block_tile, vR, bR, uR);
                                        if (tL && tR) {
                                            SeedTile joined = join_two(*tL, *tR);
                                            best_w = shifted_w(physical_word(joined), 3 * s, 30);
                                            hit = true;
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    if (!hit) continue;
                    assert(!best_w.empty() && int(best_w.size()) <= 75);
                    Vec board(30);
                    for (int i = 0; i < 10; ++i)
                        for (int r = 0; r < 3; ++r) board[3 * i + r] = 3 * ry[i] + UNITS[u[i]][r];
                    assert(perm_parity(board) == 1);
                    apply_circle_word(board, best_w);
                    for (int i = 0; i < 30; ++i) assert(board[i] == i);
                    max_t24_len = std::max(max_t24_len, int(best_w.size()));
                    ++t24_replayed;
                }
        }
        assert(t24_replayed > 0 && max_t24_len <= 75);
        std::cout << "[4/5] Physically constructed & replayed " << contracted_replayed
                  << " literal 30-site contracted fixed-run words (max length " << max_c_len << " <= 76),\n"
                  << "      all " << c18_k8_replayed << " 24-site (2+8) Class-18 words (<= 75), and "
                  << t24_replayed << " direct two-part t=24 words (max length " << max_t24_len << " <= 75).\n";
    }

    // ==================== [5/5] Certified Sharp 76-Turn Even Witness x_* = R_15 o (0 1) ====================
    {
        Vec x_star(30);
        for (int i = 0; i < 30; ++i) x_star[i] = (i + 15) % 30;
        std::swap(x_star[0], x_star[1]); // x_* = R_15 o (0 1): bin 0 has twist (1,0,2), bins 1..9 have (0,1,2)
        for (int b = 0; b < 10; ++b) {
            int cb = x_star[3 * b] / 3;
            assert(cb == (b + 5) % 10);
            Perm3 up = {x_star[3 * b] % 3, x_star[3 * b + 1] % 3, x_star[3 * b + 2] % 3};
            assert(up == (b == 0 ? Perm3{1, 0, 2} : Perm3{0, 1, 2}));
        }
        int d2_star = exact_circular_d2(x_star);
        int par_star = perm_parity(x_star);
        // R_15 has 15 disjoint 2-cycles (odd); composing with (0 1) makes x_* EVEN in S_30!
        assert(d2_star == 224 && par_star == 0);
        int lb_d4 = (d2_star + 2) / 3;
        if ((lb_d4 & 1) != par_star) ++lb_d4;
        assert(lb_d4 == 76);

        // Explicit 76-turn sorting word via 2 + 8 split: id_2(u=[2,0])_{b=1} (+) id_8(u=[0..0])_{b=4}!
        // rect = 3*(1*4 + 4*1) = 24; id_2(u=[2,0])_{b=1} = 4 turns; id_8(u=[0..0])_{b=4} = 48 turns => 24 + 4 + 48 = 76!
        SeedTile tL = exact_tile2_words[0][1][2 + 6 * 0];
        assert(tL.front.size() + tL.back.size() == 4);
        Vec sigR(24); std::iota(sigR.begin(), sigR.end(), 0);
        SeedTile tR{sigR, 12, exchange_word(0, 12, 12, 24), {}};
        check_seed_tile(tR);
        assert(tR.front.size() + tR.back.size() == 48);
        SeedTile joined = join_two(tL, tR);
        Vec w_star = physical_word(joined);
        assert(w_star.size() == 76);
        Vec chk = x_star;
        apply_circle_word(chk, w_star);
        for (int i = 0; i < 30; ++i) assert(chk[i] == i);

        std::cout << "[5/5] Verified sharp 76-turn witness x_* = R_15 o (0 1) in S_3 \\wr S_10: d_2(x_*) = 224 (even),\n"
                  << "      d_4(x_*) = 76 = B_30, establishing max_{x in S_3 \\wr S_10} d_4(x) = 76 = B_30.\n";
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "ALL TASK AGY-8 C++17 CHECKS PASSED (" << elapsed << "s).\n";
    return 0;
}
