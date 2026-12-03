// Exact Stage-1 circular transition table builder avoiding the six proved unconditional
// all-height waste-6 motifs: (0,0), (1,0), (0,2), (1,2), (0,3), (3,0), and (0,1,1).
// Usage:
//   clang++ -O3 -std=c++17 new_diameter_results/build_strong_stage_table.cpp -o /tmp/build_strong_stage_table
//   /tmp/build_strong_stage_table <v_pos_tiles4_txt> <out_strong_stage_table4_txt>

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

struct Tile {
    int v, l, r, L, R, H, p_int;
    std::vector<int> ig;
};

inline bool bad_pair(int a, int b) {
    return (a == 0 && (b == 0 || b == 2 || b == 3))
        || (a == 1 && (b == 0 || b == 2))
        || (a == 3 && b == 0);
}

inline bool append_gap(int& len, int& g0, int& g1, int g) {
    if (len >= 1) {
        int prev = (len == 1) ? g0 : g1;
        if (bad_pair(prev, g)) return false;
    }
    if (len >= 2) {
        if (g0 == 0 && g1 == 1 && g == 1) return false;
        g0 = g1; g1 = g;
    } else if (len == 1) {
        g1 = g; len = 2;
    } else {
        g0 = g; len = 1;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: build_strong_stage_table <tiles_in> <table_out>\n";
        return 1;
    }
    std::ifstream in(argv[1]);
    if (!in) return 1;
    std::vector<Tile> tiles;
    int v, l, r, L, R, H, k;
    while (in >> v >> l >> r >> L >> R >> H >> k) {
        Tile t{v, l, r, L, R, H, 0, std::vector<int>(k)};
        for (int i = 0; i < k; ++i) { in >> t.ig[i]; t.p_int += (t.ig[i] == 0); }
        tiles.push_back(std::move(t));
    }

    constexpr int LIMIT_N = 56, MAX_X = 38;
    static uint8_t best_closed[MAX_X + 1][MAX_X + 1][LIMIT_N + 1][MAX_X + 1];
    std::fill(&best_closed[0][0][0][0], &best_closed[0][0][0][0] + sizeof(best_closed), 99);

    auto enc2 = [](int len, int a, int b) -> int {
        if (len == 0) return 0;
        if (len == 1) return 1 + a;
        return 6 + 5 * a + b;
    };
    auto dec2 = [](int code, int& len, int& a, int& b) {
        if (code == 0) { len = 0; a = b = 0; }
        else if (code <= 5) { len = 1; a = code - 1; b = 0; }
        else { len = 2; a = (code - 6) / 5; b = (code - 6) % 5; }
    };

    struct Entry { uint64_t key; uint8_t sz; };
    constexpr size_t HT_SIZE = 1ULL << 25;
    std::vector<uint64_t> ht_keys(HT_SIZE, ~0ULL);
    std::vector<uint8_t> ht_vals(HT_SIZE, 99);
    std::vector<size_t> touched;
    touched.reserve(4000000);

    auto pack_st = [](int x, int po, int pn, int cR, int pend, int f2, int l2) -> uint64_t {
        return uint64_t(x) | (uint64_t(po) << 6) | (uint64_t(pn) << 11) | (uint64_t(cR) << 17)
             | (uint64_t(pend) << 18) | (uint64_t(f2) << 21) | (uint64_t(l2) << 26);
    };
    auto insert_min = [&](uint64_t key, uint8_t sz) {
        size_t idx = (key * 11400714819323198485ULL) & (HT_SIZE - 1);
        while (ht_keys[idx] != ~0ULL && ht_keys[idx] != key) idx = (idx + 1) & (HT_SIZE - 1);
        if (ht_keys[idx] == ~0ULL) {
            ht_keys[idx] = key; ht_vals[idx] = sz; touched.push_back(idx);
        } else if (sz < ht_vals[idx]) {
            ht_vals[idx] = sz;
        }
    };

    for (int l0 = 0; l0 <= 4; ++l0) {
        for (int L0 = 0; L0 <= 1; ++L0) {
            for (size_t idx : touched) { ht_keys[idx] = ~0ULL; ht_vals[idx] = 99; }
            touched.clear();
            for (const auto& t : tiles) {
                if (t.l != l0 || t.L != L0) continue;
                int sz0 = 1 + t.v + t.H;
                if (sz0 > LIMIT_N || t.v > MAX_X) continue;
                int fl = std::min<int>(2, t.ig.size());
                int f0 = fl >= 1 ? t.ig[0] : 0, f1 = fl >= 2 ? t.ig[1] : 0;
                int ll = fl;
                int l_0 = ll == 1 ? t.ig.back() : (ll == 2 ? t.ig[t.ig.size() - 2] : 0);
                int l_1 = ll == 2 ? t.ig.back() : 0;
                insert_min(pack_st(t.v, t.p_int, t.L + t.R, t.R, std::min(4, t.r + 1),
                                   enc2(fl, f0, f1), enc2(ll, l_0, l_1)), uint8_t(sz0));
            }
            std::vector<Entry> cur;
            for (size_t idx : touched) {
                cur.push_back({ht_keys[idx], ht_vals[idx]});
                ht_keys[idx] = ~0ULL; ht_vals[idx] = 99;
            }
            touched.clear();

            for (int d = 1; d <= LIMIT_N && !cur.empty(); ++d) {
                for (const auto& e : cur) {
                    uint64_t key = e.key;
                    int sz = e.sz;
                    int x = key & 63, po = (key >> 6) & 31, pn = (key >> 11) & 63;
                    int cR = (key >> 17) & 1, pend = (key >> 18) & 7;
                    int f2c = (key >> 21) & 31, l2c = (key >> 26) & 31;

                    if (x >= 3 && !(cR && L0)) {
                        int fl, f0, f1, ll, la, lb;
                        dec2(f2c, fl, f0, f1); dec2(l2c, ll, la, lb);
                        int mg = std::min(4, pend + l0), tl = ll, ta = la, tb = lb;
                        if (append_gap(tl, ta, tb, mg) && append_gap(tl, ta, tb, f0) && append_gap(tl, ta, tb, f1))
                            best_closed[x][po][d][pn] = std::min(best_closed[x][po][d][pn], uint8_t(sz));
                    }
                    if (d == LIMIT_N) continue;
                    if (!cR && sz + 1 <= LIMIT_N && pn + 1 <= MAX_X)
                        insert_min(pack_st(x, po, pn + 1, 1, std::min(4, pend + 1), f2c, l2c), uint8_t(sz + 1));
                    if (sz + 2 <= LIMIT_N)
                        insert_min(pack_st(x, po, pn, 0, std::min(4, pend + 2), f2c, l2c), uint8_t(sz + 2));
                    if (sz + 3 <= LIMIT_N)
                        insert_min(pack_st(x, po, pn, 0, 4, f2c, l2c), uint8_t(sz + 3));

                    int fl_orig, f0_orig, f1_orig, ll_orig, la_orig, lb_orig;
                    dec2(f2c, fl_orig, f0_orig, f1_orig); dec2(l2c, ll_orig, la_orig, lb_orig);
                    for (const auto& t : tiles) {
                        int nsz = sz + 1 + t.v + t.H, nx = x + t.v;
                        if (nsz > LIMIT_N || nx > MAX_X || (cR && t.L)) continue;
                        int npo = po + t.p_int, npn = pn + t.L + t.R;
                        if (npo > 20 || npn > MAX_X) continue;
                        int mg = std::min(4, pend + t.l), ll = ll_orig, la = la_orig, lb = lb_orig;
                        if (!append_gap(ll, la, lb, mg)) continue;
                        int fl = fl_orig, f0 = f0_orig, f1 = f1_orig;
                        if (fl == 0) { fl = 1; f0 = mg; }
                        else if (fl == 1) { fl = 2; f1 = mg; }
                        bool ok = true;
                        for (int gi : t.ig) {
                            if (!append_gap(ll, la, lb, gi)) { ok = false; break; }
                            if (fl == 1) { fl = 2; f1 = gi; }
                        }
                        if (!ok) continue;
                        insert_min(pack_st(nx, npo, npn, t.R, std::min(4, t.r + 1),
                                           enc2(fl, f0, f1), enc2(ll, la, lb)), uint8_t(nsz));
                    }
                }
                cur.clear();
                cur.reserve(touched.size());
                for (size_t idx : touched) {
                    cur.push_back({ht_keys[idx], ht_vals[idx]});
                    ht_keys[idx] = ~0ULL; ht_vals[idx] = 99;
                }
                touched.clear();
            }
        }
    }

    std::ofstream out(argv[2]);
    int count = 0;
    for (int x = 3; x <= MAX_X; ++x)
        for (int po = 0; po <= 20; ++po)
            for (int d = 1; d <= LIMIT_N; ++d)
                for (int pn = 0; pn <= MAX_X; ++pn)
                    if (best_closed[x][po][d][pn] <= LIMIT_N) {
                        out << x << ' ' << po << ' ' << d << ' ' << (po + pn) << ' ' << int(best_closed[x][po][d][pn]) << '\n';
                        ++count;
                    }
    std::cout << "Wrote " << count << " transitions to " << argv[2] << "\n";
    return 0;
}
