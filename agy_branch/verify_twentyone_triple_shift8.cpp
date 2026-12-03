// Certify d_4(P) <= 38 for every even 21-site permutation with a 3-run at shift +-8.
// Modes:
//   --census                                 Exact parity-aware union & overlap census + literal 7!/9! controls
//   --windows <PRIORITY_GRAPH_DIR>           Exact 8-window (9,9)-split survivor matrix + 8! control
//   --search  <GRAPH_FILE> <WORKERS>         Multi-threaded RunMaskDomains physical search (reads jobs on stdin)
//   --legacy-triple7 <GRAPH_FILE> <WORKERS>  Exact CL-21-3-7 calibration mode reproducing Codex's triple7_worker
// Define WRAPPED4_TRIPLE_SHIFT8_STANDALONE to build --census and --windows with zero external headers.

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#ifndef WRAPPED4_TRIPLE_SHIFT8_STANDALONE
#define WRAPPED4_NINE_LIBRARY
#include "signed-hall-nine.cpp"
#endif

namespace triple_shift8_census_windows {
using Int128 = __int128_t;

constexpr int N21 = 21, H10 = 10, ALL21 = (1 << N21) - 1;
inline int popc(int x) { return __builtin_popcount(unsigned(x)); }
inline int next_b(int& s) { int x = __builtin_ctz(unsigned(s)); s &= s - 1; return x; }
inline int mod21(int x) { return (x + 42) % 21; }
inline int rel_shift(int mask, int off) {
    return (mask >> off) | ((mask & ((1 << off) - 1)) << (N21 - off));
}

std::string dec128(Int128 v) {
    if (v == 0) return "0";
    if (v < 0) return "-" + dec128(-v);
    std::string s;
    while (v > 0) { s.push_back(char('0' + int(v % 10))); v /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

unsigned rot_l(unsigned m, int k, int sz) {
    k = ((k % sz) + sz) % sz;
    if (!k) return m;
    unsigned mask = (1u << sz) - 1;
    return ((m << k) & mask) | (m >> (sz - k));
}

struct SignedCount { Int128 even = 0, odd = 0; };

int perm_parity_vec(const std::vector<int>& p) {
    int parity = 0;
    unsigned seen = 0;
    for (int x : p) {
        parity ^= __builtin_popcount(seen >> (x + 1)) & 1;
        seen |= 1u << x;
    }
    return parity;
}

SignedCount count_single_shift_union(int sz, int w, int d) {
    unsigned mask_all = (1u << sz) - 1;
    std::vector<Int128> fact(sz + 1, 1);
    for (int i = 2; i <= sz; ++i) fact[i] = fact[i - 1] * i;

    std::vector<int> mu(1u << sz, 0);
    for (unsigned starts = 0; starts <= mask_all; ++starts) {
        unsigned cov = 0;
        for (int j = 0; j < w; ++j) cov |= rot_l(starts, j, sz);
        mu[cov] += (__builtin_popcount(starts) & 1) ? -1 : 1;
    }

    Int128 comp_even = 0, comp_odd = 0;
    for (unsigned sp = 0; sp <= mask_all; ++sp) {
        int mp = mu[sp];
        if (!mp) continue;
        int k = __builtin_popcount(sp);
        if (sz - k >= 2) {
            Int128 half = fact[sz - k] / 2;
            comp_even += Int128(mp) * half;
            comp_odd += Int128(mp) * half;
        } else {
            std::vector<int> p(sz, -1);
            unsigned used = 0;
            for (int i = 0; i < sz; ++i)
                if ((sp >> i) & 1) { p[i] = (i + d) % sz; used |= 1u << p[i]; }
            if (sz - k == 1) {
                p[__builtin_ctz(mask_all ^ sp)] = __builtin_ctz(mask_all ^ used);
            }
            if (perm_parity_vec(p) == 0) comp_even += mp;
            else comp_odd += mp;
        }
    }
    return {fact[sz] / 2 - comp_even, fact[sz] / 2 - comp_odd};
}

// SOS-accelerated exact parity-aware union over all starts and both shifts +d and -d:
SignedCount count_pm_shift_union(int sz, int w, int d) {
    unsigned mask_all = (1u << sz) - 1;
    std::vector<Int128> fact(sz + 1, 1);
    for (int i = 2; i <= sz; ++i) fact[i] = fact[i - 1] * i;

    std::vector<int> mu(1u << sz, 0);
    for (unsigned starts = 0; starts <= mask_all; ++starts) {
        unsigned cov = 0;
        for (int j = 0; j < w; ++j) cov |= rot_l(starts, j, sz);
        mu[cov] += (__builtin_popcount(starts) & 1) ? -1 : 1;
    }

    // sos[c][mask] = sum of mu[sm] over submasks sm of `mask` with popcount(sm) == c
    std::vector<std::vector<std::int64_t>> sos(sz + 1, std::vector<std::int64_t>(1u << sz, 0));
    for (unsigned sm = 0; sm <= mask_all; ++sm)
        if (mu[sm] != 0) sos[__builtin_popcount(sm)][sm] = mu[sm];
    for (int c = 0; c <= sz; ++c) {
        auto& arr = sos[c];
        for (int bit = 0; bit < sz; ++bit) {
            unsigned step = 1u << bit;
            for (unsigned block = 0; block <= mask_all; block += 2 * step)
                for (unsigned j = 0; j < step; ++j)
                    arr[block + step + j] += arr[block + j];
        }
    }

    int gap = (2 * d) % sz;
    Int128 comp_even = 0, comp_odd = 0;
    for (unsigned sp = 0; sp <= mask_all; ++sp) {
        int mp = mu[sp];
        if (!mp) continue;
        int kp = __builtin_popcount(sp);
        unsigned free_sm = mask_all ^ (sp | rot_l(sp, gap, sz));
        int max_km = __builtin_popcount(free_sm);

        // Bulk terms with kp + km <= sz - 2 (free sign-reversing transposition exists):
        int bulk_limit = std::min(max_km, sz - 2 - kp);
        for (int km = 0; km <= bulk_limit; ++km) {
            std::int64_t sum_mm = sos[km][free_sm];
            if (!sum_mm) continue;
            Int128 term = Int128(mp) * Int128(sum_mm) * (fact[sz - kp - km] / 2);
            comp_even += term;
            comp_odd += term;
        }

        // Boundary terms with kp + km >= sz - 1 (at most 1 free rank, so free_sm has <= km + 1 bits;
        // in fact km >= sz - 1 - kp >= max_km - 1, so free_sm has very small slack or we enumerate submasks):
        if (kp + max_km >= sz - 1) {
            for (unsigned sm = free_sm;; sm = (sm - 1) & free_sm) {
                int km = __builtin_popcount(sm);
                if (kp + km >= sz - 1 && mu[sm] != 0) {
                    Int128 coeff = Int128(mp) * Int128(mu[sm]);
                    std::vector<int> p(sz, -1);
                    unsigned used_sites = 0;
                    for (int i = 0; i < sz; ++i) {
                        if ((sp >> i) & 1) { p[i] = (i + d) % sz; used_sites |= 1u << p[i]; }
                        else if ((sm >> i) & 1) { p[i] = (i + sz - d) % sz; used_sites |= 1u << p[i]; }
                    }
                    if (sz - kp - km == 1) {
                        int rem_r = __builtin_ctz(mask_all ^ (sp | sm));
                        int rem_x = __builtin_ctz(mask_all ^ used_sites);
                        p[rem_r] = rem_x;
                    }
                    if (perm_parity_vec(p) == 0) comp_even += coeff;
                    else comp_odd += coeff;
                }
                if (!sm) break;
            }
        }
    }
    return {fact[sz] / 2 - comp_even, fact[sz] / 2 - comp_odd};
}

void check_literal_shift(int sz, int w, int d) {
    std::vector<int> p(sz);
    std::iota(p.begin(), p.end(), 0);
    Int128 plus_e = 0, plus_o = 0, minus_e = 0, minus_o = 0, pm_e = 0, pm_o = 0, both_e = 0, both_o = 0;
    do {
        bool hit_p = false, hit_m = false;
        for (int r = 0; r < sz; ++r) {
            bool ok_p = true, ok_m = true;
            for (int j = 0; j < w; ++j) {
                if (p[(r + j) % sz] != (r + d + j) % sz) ok_p = false;
                if (p[(r + j) % sz] != (r + sz - d + j) % sz) ok_m = false;
            }
            if (ok_p) hit_p = true;
            if (ok_m) hit_m = true;
        }
        int par = perm_parity_vec(p);
        if (hit_p) { if (par == 0) ++plus_e; else ++plus_o; }
        if (hit_m) { if (par == 0) ++minus_e; else ++minus_o; }
        if (hit_p || hit_m) { if (par == 0) ++pm_e; else ++pm_o; }
        if (hit_p && hit_m) { if (par == 0) ++both_e; else ++both_o; }
    } while (std::next_permutation(p.begin(), p.end()));

    auto got_single = count_single_shift_union(sz, w, d);
    auto got_pm = count_pm_shift_union(sz, w, d);
    if (plus_e != minus_e || plus_o != minus_o ||
        got_single.even != plus_e || got_single.odd != plus_o ||
        got_pm.even != pm_e || got_pm.odd != pm_o ||
        (2 * got_single.even - got_pm.even) != both_e ||
        (2 * got_single.odd - got_pm.odd) != both_o)
        throw std::runtime_error("Literal shift-union/overlap control failed");
    std::cout << "Shift control n=" << sz << " w=" << w << " d=+-" << d
              << " single_even " << dec128(plus_e) << " single_odd " << dec128(plus_o)
              << " union_even " << dec128(pm_e) << " union_odd " << dec128(pm_o)
              << " overlap_even " << dec128(both_e) << " overlap_odd " << dec128(both_o) << '\n';
}

int run_census() {
    check_literal_shift(7, 3, 2);
    check_literal_shift(7, 3, 3);
    check_literal_shift(9, 3, 2);
    check_literal_shift(9, 3, 3);
    check_literal_shift(9, 3, 4);

    std::vector<Int128> fact(22, 1);
    for (int i = 2; i <= 21; ++i) fact[i] = fact[i - 1] * i;

    Int128 f18_half = fact[18] / 2;
    Int128 f16_half = fact[16] / 2;
    std::cout << "Normalized P(0..2)=8..10 even " << dec128(f18_half)
              << " four-run " << dec128(33 * f16_half)
              << " corner " << dec128(17 * f16_half)
              << " generic " << dec128(256 * f16_half)
              << " non-extending " << dec128(273 * f16_half) << '\n';

    // Placement overlap totals across the 21 starts at fixed shift +8:
    // For each nonempty mask `starts` of 3-run starting ranks, `cov` has k = popcount(cov) pinned ranks.
    std::array<Int128, 22> start_tuple_even{}, start_tuple_odd{};
    unsigned mask21 = (1u << 21) - 1;
    for (unsigned starts = 1; starts <= mask21; ++starts) {
        int m = __builtin_popcount(starts);
        unsigned cov = starts | rot_l(starts, 1, 21) | rot_l(starts, 2, 21);
        int k = __builtin_popcount(cov);
        if (21 - k >= 2) {
            Int128 half = fact[21 - k] / 2;
            start_tuple_even[m] += half;
            start_tuple_odd[m] += half;
        } else {
            // k == 20 cannot occur for union of 3-runs on 21 sites? Wait: 7 disjoint 3-runs give k=21 (R_8, even)!
            // Wait: 6 triples + 2 overlapping give k=20 too! Compute exact parity when 21 - k <= 1:
            std::vector<int> p(21, -1);
            unsigned used = 0;
            for (int i = 0; i < 21; ++i)
                if ((cov >> i) & 1) { p[i] = (i + 8) % 21; used |= 1u << p[i]; }
            if (21 - k == 1) p[__builtin_ctz(mask21 ^ cov)] = __builtin_ctz(mask21 ^ used);
            if (perm_parity_vec(p) == 0) start_tuple_even[m] += 1;
            else start_tuple_odd[m] += 1;
        }
    }
    Int128 ie_even = 0, ie_odd = 0;
    for (int m = 1; m <= 21; ++m) {
        Int128 sgn = (m % 2 == 1) ? 1 : -1;
        ie_even += sgn * start_tuple_even[m];
        ie_odd += sgn * start_tuple_odd[m];
        if (m <= 4 || m == 21)
            std::cout << "Single-shift placement k=" << m
                      << " tuple_sum_even " << dec128(start_tuple_even[m])
                      << " tuple_sum_odd " << dec128(start_tuple_odd[m]) << '\n';
    }

    auto single8 = count_single_shift_union(21, 3, 8);
    if (single8.even != ie_even || single8.odd != ie_odd)
        throw std::logic_error("Single-shift inclusion-exclusion mismatch");

    auto pm8 = count_pm_shift_union(21, 3, 8);
    Int128 overlap_even = 2 * single8.even - pm8.even;
    Int128 overlap_odd = 2 * single8.odd - pm8.odd;

    std::cout << "Single shift +8 (or -8) over 21 starts even " << dec128(single8.even)
              << " odd " << dec128(single8.odd) << '\n';
    std::cout << "Overlap (+8 and -8 both present) even " << dec128(overlap_even)
              << " odd " << dec128(overlap_odd) << '\n';
    std::cout << "Union over 21 starts and shifts +-8 even " << dec128(pm8.even)
              << " odd " << dec128(pm8.odd) << std::endl;
    return 0;
}

struct StandaloneWindowScreen {
    struct WinNode {
        int mask = 0, mirror = -1, offset = -1;
        int out_sites = 0, in_sites = 0;
        std::array<unsigned char, 21> ordinal{};
        std::array<int, 21> ends{}, forbidden{};
    };
    std::vector<int> id = std::vector<int>(1 << N21, -1);
    std::vector<WinNode> nodes;
    std::vector<std::uint16_t> prices;

    StandaloneWindowScreen(const std::string& dir, int cap) {
        std::string gpath = dir + "/priority-projected" + std::to_string(cap);
        std::string mpath = gpath + ".bin";
        std::string epath = dir + "/priority-edges" + std::to_string(cap);

        std::vector<int> steps(1 << N21, 0);
        std::vector<std::array<int, 21>> raw_ends(1 << N21);
        {
            std::ifstream in(gpath);
            if (!in) throw std::runtime_error("Cannot open " + gpath);
            int m, mir, lnk;
            while (in >> m >> mir >> lnk) {
                if (m < 0 || m > ALL21 || popc(m) != H10 || (lnk & m)) throw std::runtime_error("Invalid mask");
                steps[m] = lnk;
                for (int b = m; b;) {
                    int a = next_b(b), pair = 0;
                    if (!(in >> pair)) throw std::runtime_error("Missing ends");
                    raw_ends[m][a] = pair;
                }
            }
            if (!in.eof() || raw_ends.empty()) throw std::runtime_error("Incomplete graph file");
        }
        std::vector<int> refl10(1 << N21, 0), refl11(1 << N21, 0);
        for (int m = 1; m <= ALL21; ++m) {
            int b = __builtin_ctz(unsigned(m));
            refl10[m] = refl10[m & (m - 1)] | (1 << mod21(H10 - 1 - b));
            refl11[m] = refl11[m & (m - 1)] | (1 << mod21(H10 - b));
        }
        for (int m = 0; m <= ALL21; ++m) if (steps[m] && steps[refl10[m]]) {
            id[m] = int(nodes.size());
            WinNode nd;
            nd.mask = m;
            nd.ends = raw_ends[m];
            int red = 0, blue = 0;
            for (int x = 0; x < N21; ++x) nd.ordinal[x] = (m & (1 << x)) ? red++ : blue++;
            nodes.push_back(nd);
        }
        std::vector<std::array<int, 21>> out_dest(nodes.size());
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            nodes[i].mirror = id.at(refl10[nodes[i].mask]);
            int m = nodes[i].mask;
            for (int bs = steps[m]; bs;) {
                int z = next_b(bs), other = ALL21 ^ m ^ (1 << z), j = id[rel_shift(other, H10)];
                if (j < 0) continue;
                int rz = mod21(N21 - 2 - z);
                if (!(steps[refl10[nodes[j].mask]] & (1 << rz))) continue;
                nodes[i].out_sites |= 1 << z;
                out_dest[i][z] = j;
                nodes[j].in_sites |= 1 << mod21(z + N21 - H10);
            }
        }
        {
            std::ifstream in(mpath, std::ios::binary);
            std::uint32_t hdr[2], m;
            if (!in.read(reinterpret_cast<char*>(hdr), 8) || hdr[0] != 0x57344d4b || hdr[1] != N21)
                throw std::runtime_error("Invalid four-mark header");
            constexpr int stride = H10 * H10 * (H10 + 1);
            prices.reserve(nodes.size() * stride);
            std::vector<std::uint16_t> buf(stride);
            while (in.read(reinterpret_cast<char*>(&m), 4)) {
                if (!in.read(reinterpret_cast<char*>(buf.data()), stride * 2))
                    throw std::runtime_error("Incomplete four-mark row");
                int i = id.at(m);
                if (i < 0) continue;
                nodes[i].offset = int(prices.size());
                prices.insert(prices.end(), buf.begin(), buf.end());
            }
            if (!in.eof()) throw std::runtime_error("Trailing four-mark data");
            for (const auto& nd : nodes) if (nd.offset < 0) throw std::runtime_error("Missing four-mark row");
        }
        {
            std::vector<std::array<int, 21>> slide(nodes.size());
            std::ifstream in(epath);
            if (!in) throw std::runtime_error("Cannot open " + epath);
            int m;
            while (in >> m) {
                int i = id.at(m);
                for (int s = m; s;) {
                    int a = next_b(s), cs = 0;
                    if (!(in >> cs)) throw std::runtime_error("Invalid slide");
                    if (i >= 0) slide[i][a] = cs;
                }
            }
            if (!in.eof()) throw std::runtime_error("Trailing slide data");
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                for (int zs = nodes[i].out_sites; zs;) {
                    int z = next_b(zs), j = out_dest[i][z], enter = mod21(z - H10);
                    for (int cs = nodes[i].in_sites & ~(1 << z); cs;) {
                        int c = next_b(cs), leave = mod21(c - H10);
                        int mirrored = id[refl11[nodes[j].mask ^ (1 << leave) ^ (1 << enter)]];
                        if (mirrored >= 0 && (slide[j][leave] & (1 << enter)) &&
                            (slide[mirrored][mod21(H10 - enter)] & (1 << mod21(H10 - leave))))
                            continue;
                        nodes[i].forbidden[z] |= 1 << c;
                    }
                }
            }
        }
    }

    bool single_mark(int i, int a, int b, int c, int z) const {
        const auto& r = nodes[i];
        if (!(r.ends[a] & (1 << b))) return false;
        int off = (r.ordinal[a] * H10 + r.ordinal[b]) * (H10 + 1) + r.ordinal[z];
        return (prices[r.offset + off] & (1 << r.ordinal[c])) != 0;
    }

    bool pass(int o, int mask, int a, int b, int c, int z) const {
        int i = id[rel_shift(mask, o)];
        if (i < 0) return false;
        int ra = mod21(a - o), rb = mod21(b - o), front = mod21(c - o), back = mod21(z - o);
        const auto& nd = nodes[i];
        if (!(nd.in_sites & (1 << front)) || !(nd.out_sites & (1 << back))) return false;
        if (nd.forbidden[back] & (1 << front)) return false;
        auto mir = [](int x) { return mod21(H10 - 1 - x); };
        return single_mark(i, ra, rb, front, back) &&
               single_mark(nd.mirror, mir(rb), mir(ra), mir(back), mir(front));
    }
};

using MarkList4 = std::array<int, 4>;
using Counts = std::array<std::uint64_t, 21>;
using Matrix = std::array<Counts, 21>;
using Table = std::unordered_map<unsigned, Counts>;

struct Key4 {
    int overlap = 0, inside = 0, low_images = 0;
    unsigned pairs = 0;
    unsigned pack() const { return overlap | (inside << 4) | (low_images << 8) | (pairs << 12); }
    static Key4 read(unsigned u) { return {int(u & 15), int((u >> 4) & 15), int((u >> 8) & 15), u >> 12}; }
};

unsigned signature4(int target_half, int count, const MarkList4& targets,
                    int u, const MarkList4& images, bool inverse) {
    Key4 key;
    key.overlap = popc(u & ((1 << target_half) - 1));
    for (int j = 0; j < count; ++j) {
        if (u & (1 << targets[j])) key.inside |= 1 << j;
        if (images[j] < target_half) key.low_images |= 1 << j;
        for (int k = 0; k < count; ++k) if (images[j] == targets[k]) {
            int row = inverse ? k : j, column = inverse ? j : k;
            key.pairs |= unsigned(column + 1) << (3 * row);
        }
    }
    if (inverse) std::swap(key.inside, key.low_images);
    return key.pack();
}

std::uint64_t completions4(unsigned code, int length, int src_half, int dst_half, int count,
                           const MarkList4& src, const MarkList4& dst) {
    Key4 k = Key4::read(code);
    int a = k.overlap, remaining[] = {a, src_half - a, dst_half - a, length - src_half - dst_half + a}, fixed_columns = 0;
    for (int j = 0; j < count; ++j) {
        int column = (k.pairs >> (3 * j)) & 7;
        if (column) fixed_columns |= 1 << (column - 1);
        --remaining[2 * (src[j] >= src_half) + !(k.low_images & (1 << j))];
    }
    for (int j = 0; j < count; ++j) if (!(fixed_columns & (1 << j)))
        --remaining[2 * !(k.inside & (1 << j)) + (dst[j] >= dst_half)];
    std::uint64_t ways = 1;
    for (int size : remaining) {
        if (size < 0 || size > length) throw std::logic_error("Inconsistent marked cell");
        for (int j = 2; j <= size; ++j) ways *= j;
    }
    return ways;
}

struct Enumerator3 {
    const StandaloneWindowScreen& graph;
    int start, dest, d, width, length, full_ext, half, target_half;
    bool inverse;
    MarkList4 sources, targets;
    std::array<int, 18> locations{}, actual_site{};
    std::vector<int> expanded;
    Table rows;
    std::uint64_t central_marks = 0;

    Enumerator3(const StandaloneWindowScreen& g, int shift, bool reverse)
        : graph(g),
          start(reverse ? shift : 0),
          dest(reverse ? 0 : shift),
          d(shift),
          width(3),
          length(18),
          full_ext((1 << 18) - 1),
          half(9),
          target_half(9),
          inverse(reverse),
          sources(reverse ? MarkList4{8, 9, 7, 17} : MarkList4{8, 9, 10, 0}),
          targets(reverse ? MarkList4{8, 9, 10, 0} : MarkList4{8, 9, 7, 17}),
          expanded(1 << 18) {
        for (int j = 0; j < length; ++j) actual_site[j] = mod21(dest + width + j);
        for (int s = 1; s <= full_ext; ++s)
            expanded[s] = expanded[s & (s - 1)] | (1 << actual_site[__builtin_ctz(unsigned(s))]);
    }

    int image(int relative_rank) const {
        return relative_rank < width ? mod21(dest + relative_rank) : actual_site[locations[relative_rank - width]];
    }

    bool windows(int i, int inside) const {
        int u = expanded[inside], v = expanded[full_ext ^ inside];
        for (int j = 0; j < width; ++j) {
            if (j > i) u |= 1 << image(j);
            if (j < i) v |= 1 << image(j);
        }
        int a = i + 1, b = i + 11;
        return graph.pass(mod21(start + a), u, image(a), image(a + 9), image(a + 10), image(i)) &&
               graph.pass(mod21(start + b), v, image(b), image((b + 9) % 21), image(i), image(b - 1));
    }

    void visit(int depth, int u, int free) {
        if (depth == 2) {
            if (!windows(1, u)) return;
            ++central_marks;
        }
        if (depth == 4) {
            int inside = inverse ? (u ^ (1 << locations[8])) : (u | (1 << locations[9]));
            if (!windows(inverse ? 0 : 2, inside)) return;
            MarkList4 images;
            for (int j = 0; j < 4; ++j) images[j] = locations[sources[j]];
            // Coordinate u_coord = P(3) = (d + 3 + images[3]) mod 21 on forward;
            // v_coord = (d + 2 - P^{-1}(d - 1)) mod 21 = (d - 1 - images[3]) mod 21 on inverse:
            int endpoint = inverse ? mod21(d - 1 - images[3]) : mod21(d + 3 + images[3]);
            unsigned key = signature4(target_half, 4, targets, u, images, inverse);
            ++rows[key][endpoint];
            return;
        }
        int r = sources[depth], available = free & (r < half ? u : full_ext ^ u);
        for (int bits = available; bits; bits &= bits - 1) {
            int x = __builtin_ctz(unsigned(bits));
            locations[r] = x;
            visit(depth + 1, u, free ^ (1 << x));
        }
    }

    void run() {
        for (int u = 0; u <= full_ext; ++u)
            if (popc(u) == half) visit(0, u, full_ext);
    }
};

void check_small_8_four_marks() {
    const MarkList4 src{0, 2, 4, 7}, dst{1, 3, 5, 6};
    Table forward, backward;
    std::uint64_t literal = 0;
    std::array<int, 8> p;
    std::iota(p.begin(), p.end(), 0);
    std::array<std::map<std::pair<int, MarkList4>, bool>, 2> emitted;
    do {
        int par = 0;
        for (int i = 0; i < 8; ++i)
            for (int j = i + 1; j < 8; ++j)
                par ^= (p[i] > p[j]);
        std::array<int, 8> inv{};
        for (int i = 0; i < 8; ++i) inv[p[i]] = i;
        bool passes = true;
        for (int side : {0, 1}) {
            const auto& v = side ? inv : p;
            const auto& source = side ? dst : src;
            const auto& target = side ? src : dst;
            int u = 0;
            for (int i = 0; i < 4; ++i) u |= 1 << v[i];
            MarkList4 images{};
            for (int j = 0; j < 4; ++j) images[j] = v[source[j]];
            bool keep = (u + 3 * images[0] + images[2] + side) % 5 != 0;
            passes = passes && keep;
            if (keep && emitted[side].emplace(std::make_pair(u, images), true).second)
                ++(side ? backward : forward)[signature4(4, 4, target, u, images, side)][0];
        }
        (void)par;
        literal += passes;
    } while (std::next_permutation(p.begin(), p.end()));
    std::uint64_t grouped = 0;
    for (auto const& [key, f] : forward)
        if (auto it = backward.find(key); it != backward.end())
            grouped += f[0] * it->second[0] * completions4(key, 8, 4, 4, 4, src, dst);
    if (grouped != literal || literal == 0)
        throw std::logic_error("Eight-label 4-mark projection control failed");
    std::cout << "Eight-label (4,4) 4-mark joint control " << literal << " of 40320\n";
}

int run_windows(const std::string& dir) {
    check_small_8_four_marks();
    StandaloneWindowScreen graph(dir, 38);
    int d = 8;
    Enumerator3 f(graph, d, false), b(graph, d, true);
    f.run();
    b.run();
    if (f.central_marks != b.central_marks)
        throw std::logic_error("Central mark symmetry failed");
    std::cout << "Central marks " << f.central_marks << '\n';
    Matrix cells{};
    for (auto const& [key, left] : f.rows) {
        auto hit = b.rows.find(key);
        if (hit == b.rows.end()) continue;
        auto ways = completions4(key, f.length, f.half, b.half, 4, f.sources, b.sources);
        if (ways % 2) throw std::logic_error("Expected a free sign-reversing transposition");
        for (int u = 0; u < 21; ++u) if (left[u])
            for (int v = 0; v < 21; ++v) cells[u][v] += left[u] * hit->second[v] * (ways / 2);
    }
    std::uint64_t total = 0, nonext = 0, corner = cells[d - 1][d - 1], generic_sum = 0;
    int nz = 0;
    for (int u = 0; u < 21; ++u) for (int v = 0; v < 21; ++v) if (cells[u][v]) {
        if (cells[u][v] != cells[v][u]) throw std::logic_error("Reflection-inverse symmetry failed");
        std::cout << "Cell " << d << ' ' << u << ' ' << v << ' ' << cells[u][v] << '\n';
        ++nz;
        total += cells[u][v];
        if (u != d + 3 && v != d + 3) {
            nonext += cells[u][v];
            if (u != d - 1 && v != d - 1) generic_sum += cells[u][v];
        }
    }
    std::cout << "Displacement " << d << " nonzero_cells " << nz
              << " even_window_survivors " << total
              << " non_extending " << nonext
              << " corner_7_7 " << corner
              << " generic " << generic_sum << std::endl;
    return 0;
}
} // namespace triple_shift8_census_windows

#ifndef WRAPPED4_TRIPLE_SHIFT8_STANDALONE
namespace triple_shift8_physical {
using Placement = std::array<int, n>;
#include "twentyone_partial_window_marks.hpp"

// One site or rank turn from a proved odd straight run at budget 37:
// - legacy=false (AGY-14): (684) h=3 |e|<=5, (671) h=4 |e|<=6, (985) h=5 |e|<=10,
//   AGY-13/(940) h=6 |e|<=10, (671) h=7 |e|<=10.
// - legacy=true (CL-21-3-7 calibration): exact Nov-27 bounds {0,0,0,5,6,8,9,10}.
struct EvenRunNeighbors {
    struct TrieNode {
        std::array<int, n> next{};
        bool sorted = false;
    };
    std::vector<TrieNode> tree{1};

    explicit EvenRunNeighbors(bool legacy) {
        const int bound_cur[6] = {0, 0, 0, 5, 6, 10};
        const int exp_cur[6]   = {0, 0, 0, 103, 159, 315};
        const int bound_leg[8] = {0, 0, 0, 5, 6, 8, 9, 10};
        const int exp_leg[8]   = {0, 0, 0, 103, 159, 257, 343, 441};
        const int* bound = legacy ? bound_leg : bound_cur;
        const int* expected = legacy ? exp_leg : exp_cur;
        const int max_h = legacy ? 7 : 5;

        for (int h = 3; h <= max_h; ++h) {
            int patterns = 0;
            for (int e = -bound[h]; e <= bound[h]; ++e) {
                for (int s = 0; s < n; ++s) {
                    for (int dir : {-1, 1}) {
                        int node = 0;
                        for (int i = 0; i < h; ++i) {
                            int x = norm(e + i), local = norm(x - s);
                            int site = local < 4 ? norm(s + (local + dir + 4) % 4) : x;
                            int child = tree[node].next[site];
                            if (!child) {
                                child = int(tree.size());
                                tree[node].next[site] = child;
                                tree.emplace_back();
                            }
                            node = child;
                        }
                        if (!tree[node].sorted) {
                            tree[node].sorted = true;
                            ++patterns;
                        }
                    }
                }
            }
            if (patterns != expected[h])
                throw std::logic_error("Unexpected one-turn odd run pattern count");
        }
    }

    bool contains(const Placement& p, int changed) const {
        for (int off = 0; off < 7; ++off) {
            int start = norm(changed - off), node = 0;
            for (int i = 0; i < 7; ++i) {
                int x = p[norm(start + i)];
                if (x < 0) break;
                node = tree[node].next[norm(x - start)];
                if (!node) break;
                if (i >= off && tree[node].sorted) return true;
            }
        }
        return false;
    }
};

struct SharedTables {
    int cap;
    bool legacy;
    JointChart nine_chart;
    AlternatingTest nine_prefixes;
    NeighborCuts neighbors;
    JointChart ten_chart;
    AlternatingTest ten_prefixes;
    PartialMarks partial_marks;
    EvenRunNeighbors run_neighbors;
    std::vector<int> index = std::vector<int>(N, -1);
    std::vector<Node> graph;
    std::vector<unsigned char> sorted_runs;
    std::vector<unsigned char> odd_sorted;
    std::array<int, n> arc4{}, five_bonds{};

    SharedTables(int budget, const std::string& graph_file, bool legacy_mode)
        : cap(budget),
          legacy(legacy_mode),
          nine_chart(9, budget),
          nine_prefixes(nine_chart),
          neighbors(budget - 1, "."),
          ten_chart(10, budget),
          ten_prefixes(ten_chart),
          run_neighbors(legacy_mode) {
        for (int s = 0; s < n; ++s) {
            arc4[s] = left(15, s);
            five_bonds[s] = left(31, norm(s - 1));
        }

        for (int l = 0; l < nine_chart.w; ++l)
            for (int r = 0; r < nine_chart.w; ++r)
                if (l != r)
                    for (int f = 0; f < nine_chart.b; ++f)
                        for (int z = 0; z < nine_chart.b; ++z)
                            if (f != z) {
                                const auto& full_price = nine_chart.H[nine_chart.group(l, r, f, z)];
                                for (int known = 0; known < 15; ++known) {
                                    auto& price = nine_chart.H[nine_chart.group(
                                        known & 1 ? l : nine_chart.w, known & 2 ? r : nine_chart.w,
                                        known & 4 ? f : nine_chart.b, known & 8 ? z : nine_chart.b)];
                                    for (std::size_t i = 0; i < price.size(); ++i)
                                        price[i] = std::max(price[i], full_price[i]);
                                }
                            }
        nine_chart.alternatives(2);
        ten_chart.alternatives(2);

        std::ifstream input(graph_file);
        int m, reflection, step;
        while (input >> m >> reflection >> step) {
            if (m <= 0 || m >= N || pc(m) != 10 || index[m] >= 0)
                throw std::runtime_error("Invalid signed mask");
            Node row;
            row.next = step;
            for (int& ends : row.ends)
                if (!(input >> ends)) throw std::runtime_error("Missing endpoint data");
            index[m] = int(graph.size());
            graph.push_back(row);
        }
        if (!input.eof() || graph.empty()) throw std::runtime_error("Invalid graph file");
        partial_marks.load((graph_file + ".bin").c_str());

        auto build_upward = [&](std::vector<unsigned char>& table, std::initializer_list<std::vector<int>> seeds,
                                bool close_four_everywhere, bool close_nine_bonds) {
            table.assign(1 << n, 0);
            auto seed = [&](const std::vector<int>& widths) {
                auto place = [&](auto&& self, int i, int occupied, int joins) -> void {
                    if (i == int(widths.size())) { table[joins] = 1; return; }
                    int w = widths[i];
                    for (int j = 0; j < n; ++j) {
                        int positions = left((1 << w) - 1, j);
                        if (!(occupied & positions))
                            self(self, i + 1, occupied | positions, joins | left((1 << (w - 1)) - 1, j));
                    }
                };
                place(place, 0, 0, 0);
            };
            for (const auto& w : seeds) seed(w);
            for (int mask = 0; mask <= full; ++mask) {
                if (pc(mask) >= 10) table[mask] = 1; // (681)
                if (close_nine_bonds && pc(mask) >= 9) table[mask] = 1; // (813) at even sign
                if (!close_nine_bonds && pc(mask) == 9) {
                    int starts = mask & ~left(mask, 1);
                    if (pc(starts) <= 3 || pc(starts & right(mask, 1)) <= 1) table[mask] = 1; // (747), (730)
                }
                if (close_four_everywhere && (mask & left(mask, 1) & left(mask, 2)))
                    table[mask] = 1; // (888) + CL-21-10: every even 4-run sorts in <= 38
            }
            for (int w = 1; w <= full; w <<= 1)
                for (int block = w; block <= full; block += 2 * w)
                    for (int j = 0; j < w; ++j)
                        table[block + j] |= table[block - w + j];
        };

        // Even-board preserved-bond closures at budget 38:
        // (888) + CL-21-10: any 4-run; (809): 3+3+3; (813): >= 9 preserved bonds (<= 12 runs).
        build_upward(sorted_runs, {{3, 3, 3}}, true, true);

        // Odd-board preserved-bond closures at budget 37 (used for 1-turn neighbors of even boards):
        // (985): any odd 5-run; (959): any two disjoint odd 4-runs; (979): any odd 4+3+3;
        // (681), (730), (747): odd <= 11 runs and certified 12-run profiles.
        build_upward(odd_sorted, {{5}, {4, 4}, {4, 3, 3}}, false, false);

        verify_incremental_turn_bonds();
    }

    void verify_incremental_turn_bonds() const {
        Placement p{};
        std::uint64_t rng = 0x20261128ULL;
        for (int iter = 0; iter < 200; ++iter) {
            p.fill(-1);
            int assigned_m = 0, used_m = 0;
            for (int step = 0; step < 14; ++step) {
                rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
                int r = int((rng >> 32) % 21);
                int x = int((rng >> 16) % 21);
                if ((assigned_m & bit(r)) || (used_m & bit(x))) continue;
                p[r] = x;
                assigned_m |= bit(r);
                used_m |= bit(x);
            }
            int cur_links = 0;
            for (int i = 0; i < n; ++i)
                if (p[i] >= 0 && p[norm(i + 1)] == norm(p[i] + 1)) cur_links |= bit(i);

            for (int s = 0; s < n; ++s) {
                if ((assigned_m & arc4[s]) != arc4[s]) continue;
                int a0 = p[s], a1 = p[norm(s + 1)], a2 = p[norm(s + 2)], a3 = p[norm(s + 3)];
                int prev = p[norm(s - 1)], aft = p[norm(s + 4)];
                int base = cur_links & ~five_bonds[s];
                for (int dir : {1, -1}) {
                    int b0 = dir == 1 ? a1 : a3;
                    int b1 = dir == 1 ? a2 : a0;
                    int b2 = dir == 1 ? a3 : a1;
                    int b3 = dir == 1 ? a0 : a2;
                    int fast_l = base
                        | ((prev >= 0 && b0 == norm(prev + 1)) ? bit(norm(s - 1)) : 0)
                        | ((b1 == norm(b0 + 1)) ? bit(s) : 0)
                        | ((b2 == norm(b1 + 1)) ? bit(norm(s + 1)) : 0)
                        | ((b3 == norm(b2 + 1)) ? bit(norm(s + 2)) : 0)
                        | ((aft >= 0 && aft == norm(b3 + 1)) ? bit(norm(s + 3)) : 0);

                    Placement q = p;
                    q[s] = b0; q[norm(s + 1)] = b1; q[norm(s + 2)] = b2; q[norm(s + 3)] = b3;
                    int slow_l = 0;
                    for (int i = 0; i < n; ++i)
                        if (q[i] >= 0 && q[norm(i + 1)] == norm(q[i] + 1)) slow_l |= bit(i);
                    if (fast_l != slow_l)
                        throw std::logic_error("Incremental 4-turn bond mask mismatch");
                }
            }
        }
    }
};

struct Worker {
    const SharedTables& T;
    Placement pos{}, labels{};
    std::array<int, n> arcs{};
    std::vector<int> order;
    int origin = 0;
    bool inverted_cell = false;
    std::uint64_t nodes = 0, terminals = 0, open_count = 0;
    std::vector<std::array<int, n>> term_boards;
    std::vector<std::array<int, n>> open_boards;

    struct RayEntry {
        int mask = -1;
        std::array<signed char, 28> rays{};
        bool answer = false;
    };
    mutable std::vector<std::uint64_t> four_cache = std::vector<std::uint64_t>(1 << 18);
    mutable std::vector<RayEntry> nine_cache = std::vector<RayEntry>(1 << 18);
    mutable std::vector<RayEntry> ten_cache = std::vector<RayEntry>(1 << 18);

    // RunMaskDomains state (exact port of twentyone_run_mask_domains.hpp):
    struct Entry { int sites, relative; };
    struct Scope { int arc = 0, origin = 0; bool inverse = false; std::vector<Entry> initial; };
    struct Active { std::vector<Entry> values; int any_in = 0, any_out = 0; };
    std::array<Scope, 2 * n> scopes;
    std::array<std::array<Active, 2 * n>, n + 1> layers;
    std::array<int, 2 * n> priority{};
    std::array<int, n> allowed{}, incoming{};

    // Fixed-schedule RootProjection + ForwardMasks + InversePrefixes state:
    struct Costs { unsigned char minimum = 0, maximum = 0; };
    std::array<std::vector<Costs>, 2> tails;
    std::vector<unsigned> small_map = std::vector<unsigned>(1 << n);
    std::vector<std::vector<std::pair<int, int>>> nine_checks;
    int rp_total_known = 0;

    std::array<std::vector<std::uint16_t>, n> inv_by_origin;
    std::array<std::array<int, n>, n + 1> inv_code{};
    std::array<int, n> inv_counts{};

    std::vector<unsigned> fwd_feasible;
    std::array<int, n> fwd_digit{};
    std::array<std::array<int, n>, n + 1> fwd_state{}, fwd_priority{};
    std::array<int, n> fwd_rank_order{};

    struct RootProjSide {
        std::array<int, n> digits{};
        std::vector<int> full_m, ternary;
        std::vector<unsigned> allowed;
        std::array<std::array<int, n>, n + 1> state{};
        void reset(int sites, const std::array<int, n>& dense) {
            int binary = 1, base = 1;
            digits.fill(0);
            std::vector<int> flags;
            for (int bits = sites; bits;) {
                int x = next(bits);
                digits[x] = base;
                flags.push_back(bit(dense[x]));
                binary *= 2;
                base *= 3;
            }
            full_m.resize(binary);
            ternary.resize(binary);
            full_m[0] = 0;
            ternary[0] = base - 1;
            for (int s = 1; s < binary; ++s) {
                int b = __builtin_ctz(unsigned(s)), p = s & (s - 1);
                full_m[s] = full_m[p] | flags[b];
            }
            int stride = 1;
            for (int b = 0; b < int(flags.size()); ++b) {
                for (int s = 0; s < (1 << b); ++s) ternary[s | (1 << b)] = ternary[s] - stride;
                stride *= 3;
            }
            allowed.assign(base, 0);
            state[0].fill(0);
        }
        void expand() {
            int sz = int(allowed.size());
            for (int stride = 1; stride < sz; stride *= 3)
                for (int block = 0; block < sz; block += 3 * stride)
                    for (int j = block; j < block + stride; ++j)
                        allowed[j] = allowed[j + stride] | allowed[j + 2 * stride];
        }
    };
    RootProjSide rp_inside, rp_outside;
    std::array<unsigned, 18> rp_need{};
    std::array<int, n> rp_dense{};
    std::vector<unsigned> rp_possible;
    int rp_free_sites = 0;

    explicit Worker(const SharedTables& tables) : T(tables) {
        for (int o = 0; o < n; ++o) arcs[o] = left(1023, o);
    }

    static int distance(int i, int j) {
        int d = std::abs(i - j);
        return std::min(d, n - d);
    }

    bool four_escapes(int m, int a, int b, int c, int d) const {
        std::uint64_t key = m;
        for (int v : {a, b, c, d}) key = (key << 5) | v;
        auto& cell = four_cache[(key * 11400714819323198485ull) >> (64 - 18)];
        if ((cell >> 1) == key) return cell & 1;
        bool keep = T.ten_chart.escapes(m, a, b, c, d);
        cell = (key << 1) | keep;
        return keep;
    }

    bool nine_possible(int mask9, const Placement& p, int orig) const {
        for (int i = 0; i < n; ++i) {
            int site = p[norm(orig + i)];
            if (site >= 0 && bool(mask9 & bit(norm(site - orig))) != (i < 9)) return false;
        }
        std::array<signed char, 28> rays;
        rays.fill(-1);
        std::uint64_t h = unsigned(mask9) * 0x9e3779b97f4a7c15ull;
        const int starts[4] = {0, 8, 9, 20};
        const int dirs[4] = {1, -1, 1, -1};
        for (int t = 0; t < 4; ++t) {
            for (int i = 0; i < 7; ++i) {
                int site = p[norm(orig + starts[t] + dirs[t] * i)];
                if (site < 0) break;
                signed char rel = static_cast<signed char>(norm(site - orig));
                rays[t * 7 + i] = rel;
                h = (h ^ std::uint64_t(t * 8 + i + 1) * std::uint64_t(rel + 2)) * 1099511628211ull;
            }
        }
        auto& e = nine_cache[(h ^ (h >> 32)) & (nine_cache.size() - 1)];
        if (e.mask == mask9 && e.rays == rays) return e.answer;
        int a = rays[0], b = rays[7], c = rays[14], d = rays[21];
        bool keep = T.nine_chart.escapes(mask9, a < 0 ? n : a, b < 0 ? n : b, c < 0 ? n : c, d < 0 ? n : d) &&
                    T.nine_prefixes.escapes(mask9, p, orig);
        e.mask = mask9; e.rays = rays; e.answer = keep;
        return keep;
    }

    bool ten_prefix_possible(int mask10, const Placement& p, int orig) const {
        std::array<signed char, 28> rays;
        rays.fill(-1);
        std::uint64_t h = unsigned(mask10) * 0xbf58476d1ce4e5b9ull;
        const int starts[4] = {0, 9, 10, 20};
        const int dirs[4] = {1, -1, 1, -1};
        for (int t = 0; t < 4; ++t) {
            bool in_left = t < 2;
            for (int i = 0; i < 7; ++i) {
                int site = p[norm(orig + starts[t] + dirs[t] * i)];
                if (site < 0) break;
                int rel = norm(site - orig);
                if (bool(mask10 & bit(rel)) != in_left) return false;
                rays[t * 7 + i] = static_cast<signed char>(rel);
                h = (h ^ std::uint64_t(t * 8 + i + 1) * std::uint64_t(rel + 2)) * 1099511628211ull;
            }
        }
        auto& e = ten_cache[(h ^ (h >> 32)) & (ten_cache.size() - 1)];
        if (e.mask == mask10 && e.rays == rays) return e.answer;
        bool ans = T.ten_prefixes.escapes(mask10, p, orig);
        e.mask = mask10; e.rays = rays; e.answer = ans;
        return ans;
    }

    bool possible_fast(int m, int orig, const Placement& p) const {
        int idx = T.index[m];
        if (idx < 0) return false;
        const Node& row = T.graph[idx];
        auto rel = [&](int rank) {
            int site = p[norm(orig + rank)];
            return site < 0 ? -1 : norm(site - orig);
        };
        int first = rel(0), last = rel(9), before = rel(-1), after = rel(10);
        if (!T.partial_marks.permits(m, first, last, after, before)) return false;
        if (first >= 0 && last >= 0 &&
            (!(m & bit(first)) || !(row.ends[pc(m & (bit(first) - 1))] & bit(last))))
            return false;
        if (before >= 0 && !(row.next & bit(before))) return false;
        if (after >= 0 && ((m & bit(after)) || T.index[left(full ^ m ^ bit(after), 10)] < 0))
            return false;
        if (!T.neighbors.possible(m, p, orig)) return false;
        if (first >= 0 && last >= 0 && before >= 0 && after >= 0 &&
            !four_escapes(m, first, last, after, before))
            return false;
        return true;
    }

    bool possible_slow(int m, int orig, const Placement& p) const {
        auto rel = [&](int rank) {
            int site = p[norm(orig + rank)];
            return site < 0 ? -1 : norm(site - orig);
        };
        int first = rel(0), last = rel(9);
        if (last >= 0 && !nine_possible(m ^ bit(last), p, orig)) return false;
        if (first >= 0 && !nine_possible(right(m ^ bit(first), 1), p, norm(orig + 1))) return false;
        return ten_prefix_possible(m, p, orig);
    }

    bool possible_full(int m, int orig, const Placement& p) const {
        return possible_fast(m, orig, p) && possible_slow(m, orig, p);
    }

    static int complete_windows(int assigned) {
        int two = assigned & right(assigned, 1);
        int four = two & right(two, 2);
        int eight = four & right(four, 4);
        return eight & right(two, 8);
    }

    bool passes_fast(const Placement& p, int assigned) const {
        for (int origins = complete_windows(assigned); origins;) {
            int o = next(origins), mask = 0;
            for (int j = 0; j < 10; ++j) mask |= bit(norm(p[norm(o + j)] - o));
            if (!possible_fast(mask, o, p)) return false;
        }
        return true;
    }

    bool passes_slow(const Placement& p, int assigned) const {
        for (int origins = complete_windows(assigned); origins;) {
            int o = next(origins), mask = 0;
            for (int j = 0; j < 10; ++j) mask |= bit(norm(p[norm(o + j)] - o));
            if (!possible_slow(mask, o, p)) return false;
        }
        return true;
    }

    bool slides_fast(int root) const {
        for (int direction : {-1, 1}) {
            int mask = root;
            for (int i = 1; i <= 10; ++i) {
                int o = norm(origin + i * direction);
                int leave = pos[norm(o + (direction == 1 ? -1 : 10))], enter = pos[norm(o + (direction == 1 ? 9 : 0))];
                if (leave < 0 || enter < 0) break;
                if (!(mask & bit(leave)) || (mask & bit(enter))) return false;
                mask ^= bit(leave) | bit(enter);
                if (!possible_fast(right(mask, o), o, pos)) return false;
            }
        }
        return true;
    }

    bool slides_slow(int root) const {
        for (int direction : {-1, 1}) {
            int mask = root;
            for (int i = 1; i <= 10; ++i) {
                int o = norm(origin + i * direction);
                int leave = pos[norm(o + (direction == 1 ? -1 : 10))], enter = pos[norm(o + (direction == 1 ? 9 : 0))];
                if (leave < 0 || enter < 0) break;
                mask ^= bit(leave) | bit(enter);
                if (!possible_slow(right(mask, o), o, pos)) return false;
            }
        }
        return true;
    }

    bool nine_completes(int root, int used, int depth) {
        for (auto [o, r] : nine_checks[depth]) {
            int fixed = 0;
            for (int ranks = arcs[o] ^ bit(r); ranks;) fixed |= bit(pos[next(ranks)]);
            int domain = (arcs[origin] & bit(r)) ? root : full ^ root;
            bool found = false;
            for (int sites = domain & ~used; sites && !found;) {
                int x = next(sites);
                pos[r] = x;
                found = possible_full(right(fixed | bit(x), o), o, pos);
            }
            pos[r] = -1;
            if (!found) return false;
        }
        return true;
    }

    bool travel_ok(int free, int root, int paid) const {
        auto a = tails[0][small_map[free & ~root]], b = tails[1][small_map[free & root]];
        return paid + a.minimum + b.minimum <= 179 && paid + a.maximum + b.maximum >= 135;
    }

    void build_restrictions(int used, int assigned) {
        std::vector<int> sites, ranks[2];
        rp_total_known = 0;
        for (int i = 0; i < n; ++i) {
            if (!(used & bit(i))) sites.push_back(i);
            if (assigned & bit(i)) rp_total_known += distance(i, pos[i]);
        }
        for (int r : order) ranks[bool(arcs[origin] & bit(r))].push_back(r);
        int count = 1 << sites.size();
        std::vector<int> physical(count, 0);
        for (int s = 1; s < count; ++s) {
            int j = __builtin_ctz(unsigned(s));
            physical[s] = physical[s & (s - 1)] | bit(sites[j]);
            small_map[physical[s]] = s;
        }
        small_map[0] = 0;
        for (int side : {0, 1}) {
            tails[side].assign(count, {});
            for (int s = 1; s < count; ++s) {
                int remaining = pc(s), offset = int(ranks[side].size()) - remaining;
                if (offset < 0) continue;
                int low = 255, high = 0;
                for (int bits = s; bits; bits &= bits - 1) {
                    int j = __builtin_ctz(unsigned(bits)), d = distance(ranks[side][offset], sites[j]);
                    auto tail = tails[side][s ^ bit(j)];
                    low = std::min(low, d + tail.minimum);
                    high = std::max(high, d + tail.maximum);
                }
                tails[side][s] = {static_cast<unsigned char>(low), static_cast<unsigned char>(high)};
            }
        }
        nine_checks.assign(order.size() + 1, {});
        for (int depth = 0; depth <= int(order.size()); ++depth) {
            if (depth) assigned |= bit(order[depth - 1]);
            for (int o = 0; o < n; ++o) {
                int missing = arcs[o] & ~assigned;
                if (pc(missing) == 1 && (!depth || (arcs[o] & bit(order[depth - 1]))))
                    nine_checks[depth].emplace_back(o, __builtin_ctz(unsigned(missing)));
            }
        }
    }

    void build_inverse_prefixes(int fixed) {
        int base = bit(order.size());
        std::array<int, n> digit{};
        for (int i = 0; i < int(order.size()); ++i) digit[order[i]] = bit(int(order.size()) - 1 - i);
        std::vector<int> encode(N, 0);
        for (int m = 1; m < N; ++m) encode[m] = encode[m & (m - 1)] | digit[__builtin_ctz(unsigned(m))];
        for (int o = 0; o < n; ++o) {
            int forced = 0;
            for (int ranks = fixed; ranks;) {
                int r = next(ranks);
                if (arcs[o] & bit(pos[r])) forced |= bit(r);
            }
            auto& row = inv_by_origin[o];
            row.assign(2 * base, 0);
            for (int m = 0; m < N; ++m) {
                if (T.index[m] < 0 || !T.graph[T.index[m]].next) continue;
                int mask = left(m, o);
                if ((mask & fixed) == forced && possible_full(m, o, labels))
                    row[base + encode[mask]] |= bit(pc(mask & arcs[origin]));
            }
            for (int j = base - 1; j > 0; --j) row[j] = row[2 * j] | row[2 * j + 1];
        }
        inv_code[0].fill(1);
    }

    bool inv_start(int root) {
        for (int o = 0; o < n; ++o) {
            inv_counts[o] = bit(pc(root & arcs[o]));
            if (!(inv_by_origin[o][1] & inv_counts[o])) return false;
        }
        return true;
    }

    bool inv_step(int depth, int site) {
        for (int o = 0; o < n; ++o) {
            int c = 2 * inv_code[depth][o] + bool(arcs[o] & bit(site));
            if (!(inv_by_origin[o][c] & inv_counts[o])) return false;
            inv_code[depth + 1][o] = c;
        }
        return true;
    }

    void build_forward_masks(int fixed, int used) {
        int length = int(order.size()), size = 1;
        fwd_digit.fill(0);
        std::vector<int> free_sites;
        for (int s = 0; s < n; ++s) if (!(used & bit(s))) {
            fwd_digit[s] = size; size *= 3; free_sites.push_back(s);
        }
        fwd_feasible.assign(size, 0);
        int binary = 1 << length;
        std::vector<int> pattern(binary, 0), mask(binary, 0);
        pattern[0] = size - 1;
        for (int z = 1; z < binary; ++z) {
            int b = __builtin_ctz(unsigned(z)), s = free_sites[b], p = z & (z - 1);
            pattern[z] = pattern[p] - fwd_digit[s];
            mask[z] = mask[p] | bit(s);
        }
        for (int o = 0; o < n; ++o) {
            int force = 0;
            for (int ranks = fixed & arcs[o]; ranks;) force |= bit(pos[next(ranks)]);
            int need_sz = 10 - pc(force);
            if (need_sz < 0 || need_sz > length) continue;
            for (int z = 0; z < binary; ++z) {
                if (pc(z) != need_sz) continue;
                int relative = right(force | mask[z], o);
                int ix = T.index[relative];
                if (ix >= 0 && T.graph[ix].next && possible_full(relative, o, pos))
                    fwd_feasible[pattern[z]] |= bit(o);
            }
        }
        for (int stride = 1; stride < size; stride *= 3)
            for (int block = 0; block < size; block += 3 * stride)
                for (int j = block; j < block + stride; ++j)
                    fwd_feasible[j] = fwd_feasible[j + stride] | fwd_feasible[j + 2 * stride];
        fwd_state[0].fill(0);
        int assigned = fixed;
        for (int i = 0; i < length; ++i) {
            fwd_rank_order[i] = order[i];
            assigned |= bit(order[i]);
            auto& q = fwd_priority[i];
            std::iota(q.begin(), q.end(), 0);
            std::stable_sort(q.begin(), q.end(), [&](int a, int b) {
                return std::abs(2 * pc(arcs[a] & assigned) - pc(assigned)) >
                       std::abs(2 * pc(arcs[b] & assigned) - pc(assigned));
            });
        }
    }

    bool fwd_step(int d, int site) {
        int key = fwd_digit[site], r = fwd_rank_order[d];
        for (int o : fwd_priority[d]) {
            int v = fwd_state[d][o] + ((arcs[o] & bit(r)) ? key : 2 * key);
            if (!(fwd_feasible[v] & bit(o))) return false;
            fwd_state[d + 1][o] = v;
        }
        return true;
    }

    void build_root_projection(int assigned, int used) {
        rp_free_sites = full ^ used;
        rp_need.fill(0);
        for (int o = 0; o < n; ++o) rp_need[pc(arcs[o] & arcs[origin] & ~assigned)] |= bit(o);
        int size = 1, ternary = 1;
        std::vector<int> keys;
        for (int sites = rp_free_sites; sites;) {
            int s = next(sites);
            rp_dense[s] = int(keys.size());
            keys.push_back(ternary);
            size *= 2;
            ternary *= 3;
        }
        std::vector<int> indexes(size);
        indexes[0] = ternary - 1;
        rp_possible.resize(size);
        for (int s = 0; s < size; ++s) {
            if (s) indexes[s] = indexes[s & (s - 1)] - keys[__builtin_ctz(unsigned(s))];
            rp_possible[s] = fwd_feasible[indexes[s]];
        }
    }

    bool rp_start(int root) {
        rp_inside.reset(rp_free_sites & root, rp_dense);
        rp_outside.reset(rp_free_sites & ~root, rp_dense);
        int in_sz = int(rp_inside.full_m.size()), out_sz = int(rp_outside.full_m.size());
        for (int a = 0; a < in_sz; ++a) {
            unsigned accept = rp_need[pc(a)], left_m = 0;
            int fm_a = rp_inside.full_m[a];
            for (int b = 0; b < out_sz; ++b) {
                unsigned kept = rp_possible[fm_a | rp_outside.full_m[b]] & accept;
                left_m |= kept;
                rp_outside.allowed[rp_outside.ternary[b]] |= kept;
            }
            rp_inside.allowed[rp_inside.ternary[a]] = left_m;
        }
        rp_inside.expand();
        rp_outside.expand();
        return rp_inside.allowed[0] == full && rp_outside.allowed[0] == full;
    }

    bool rp_step(int d, int site) {
        bool in_root = rp_inside.digits[site] != 0;
        auto& side = in_root ? rp_inside : rp_outside;
        auto& other = in_root ? rp_outside : rp_inside;
        other.state[d + 1] = other.state[d];
        int key = side.digits[site], r = fwd_rank_order[d];
        for (int o : fwd_priority[d]) {
            int v = side.state[d][o] + ((arcs[o] & bit(r)) ? key : 2 * key);
            if (!(side.allowed[v] & bit(o))) return false;
            side.state[d + 1][o] = v;
        }
        return true;
    }

    void search_rp(int root, int assigned, int used, int joins, int d, int links, int links_inv, int paid) {
        ++nodes;
        if (joins >= 9 || T.sorted_runs[links] || !travel_ok(full ^ used, root, paid) ||
            !possible_fast(right(root, origin), origin, pos) || !slides_fast(root) ||
            !passes_fast(pos, assigned) || !passes_fast(labels, used))
            return;
        if (!possible_slow(right(root, origin), origin, pos) || !slides_slow(root) ||
            !passes_slow(pos, assigned) || !passes_slow(labels, used) ||
            !nine_completes(root, used, d))
            return;
        if (assigned == full) {
            int sign = 0, seen = 0;
            for (int x : pos) { sign ^= pc(seen >> (x + 1)) & 1; seen |= bit(x); }
            if (sign != T.cap % 2 || paid < 135 || paid > 179) return;
            check_terminal_leaf();
            return;
        }
        int r = order[d], domain = (arcs[origin] & bit(r)) ? root : full ^ root;
        for (int sites = domain & ~used; sites;) {
            int x = next(sites);
            pos[r] = x; labels[x] = r;
            bool before = pos[norm(r - 1)] == norm(x - 1), after = pos[norm(r + 1)] == norm(x + 1);
            int ext = links | (before ? bit(norm(r - 1)) : 0) | (after ? bit(r) : 0);
            int ext_inv = links_inv
                | (labels[norm(x - 1)] == norm(r - 1) ? bit(norm(x - 1)) : 0)
                | (labels[norm(x + 1)] == norm(r + 1) ? bit(x) : 0);
            if (!T.sorted_runs[ext] && inv_step(d, x) && rp_step(d, x) && fwd_step(d, x) &&
                !known(r) && !common_interval_containing(r) &&
                !one_turn_odd_compound(pos, assigned | bit(r), ext) &&
                !one_turn_odd_compound(labels, used | bit(x), ext_inv))
                search_rp(root, assigned | bit(r), used | bit(x), joins + before + after, d + 1, ext, ext_inv, paid + distance(r, x));
            labels[x] = pos[r] = -1;
        }
    }

    static void dom_clear(Active& dst) { dst.values.clear(); dst.any_in = dst.any_out = 0; }
    static void dom_add(Active& dst, const Entry& e) {
        dst.values.push_back(e);
        dst.any_in |= e.sites;
        dst.any_out |= full ^ e.sites;
    }

    void dom_build(int assigned, int used) {
        for (int i = 0; i < 2 * n; ++i) {
            bool inverse = i >= n;
            int o = i % n, fixed = inverse ? used : assigned, free = full ^ (inverse ? assigned : used);
            const auto& p = inverse ? labels : pos;
            auto& row = scopes[i];
            row.arc = left(1023, o);
            row.origin = o;
            row.inverse = inverse;
            row.initial.clear();
            int force = 0;
            for (int bits = fixed & row.arc; bits;) force |= bit(p[next(bits)]);
            int need = 10 - pc(force);
            if (need >= 0 && need <= pc(free)) {
                for (int sub = free;; sub = (sub - 1) & free) {
                    if (pc(sub) == need) {
                        int m = force | sub;
                        int relative = right(m, o), idx = T.index[relative];
                        if (idx >= 0 && T.graph[idx].next && possible_full(relative, o, p))
                            row.initial.push_back({m, relative});
                    }
                    if (!sub) break;
                }
            }
            priority[i] = i;
        }
        std::stable_sort(priority.begin(), priority.end(), [&](int a, int b) {
            return scopes[a].initial.size() < scopes[b].initial.size();
        });
    }

    bool dom_start(int main_orig, int root) {
        int rank_arc = left(1023, main_orig);
        for (int j : priority) {
            const auto& s = scopes[j];
            auto& dst = layers[0][j];
            dom_clear(dst);
            int cut = s.inverse ? rank_arc : root;
            int need = pc(s.arc & (s.inverse ? root : rank_arc));
            for (const Entry& e : s.initial)
                if (pc(e.sites & cut) == need) dom_add(dst, e);
            if (dst.values.empty()) return false;
        }
        return true;
    }

    std::vector<std::uint8_t> unfixed_cnt9 = std::vector<std::uint8_t>(1 << n, 0);
    std::vector<std::uint8_t> unfixed_in_j = std::vector<std::uint8_t>(1 << n, 0);
    std::vector<int> unfixed_touched9, unfixed_touched_j;

    bool dom_start_unfixed() {
        auto& rows = layers[0];
        for (int i = 0; i < 2 * n; ++i) {
            dom_clear(rows[i]);
            for (const Entry& e : scopes[i].initial) dom_add(rows[i], e);
            if (rows[i].values.empty()) return false;
        }
        for (int round = 0; round < 4; ++round) {
            std::array<std::array<unsigned, n>, 2 * n> counts{};
            for (int i = 0; i < 2 * n; ++i)
                for (const Entry& e : rows[i].values)
                    for (int j = 0; j < n; ++j)
                        counts[i][j] |= 1u << pc(e.sites & scopes[j].arc);
            bool changed = false;
            auto retain = [&](int i, auto compatible) {
                auto& row = rows[i];
                auto end = std::remove_if(row.values.begin(), row.values.end(),
                                          [&](const Entry& e) { return !compatible(e); });
                if (end != row.values.end()) {
                    changed = true;
                    row.values.erase(end, row.values.end());
                    row.any_in = row.any_out = 0;
                    for (const Entry& e : row.values) {
                        row.any_in |= e.sites;
                        row.any_out |= full ^ e.sites;
                    }
                }
                return !row.values.empty();
            };
            for (int i = 0; i < 2 * n; ++i) {
                int opposite = i < n ? n : 0, o = i % n;
                if (!retain(i, [&](const Entry& e) {
                    for (int j = 0; j < n; ++j)
                        if (!(counts[opposite + j][o] & (1u << pc(e.sites & scopes[j].arc)))) return false;
                    return true;
                })) return false;
            }
            for (int i : priority) for (int delta : {-1, 1}) {
                int j = i - i % n + norm(i % n + delta);
                unfixed_touched9.clear();
                unfixed_touched_j.clear();
                for (const Entry& other : rows[j].values) {
                    int m = other.sites;
                    if (!unfixed_in_j[m]) {
                        unfixed_in_j[m] = 1;
                        unfixed_touched_j.push_back(m);
                    }
                    for (int bits = m; bits;) {
                        int sub9 = m ^ bit(next(bits));
                        if (!unfixed_cnt9[sub9]) unfixed_touched9.push_back(sub9);
                        if (unfixed_cnt9[sub9] < 2) ++unfixed_cnt9[sub9];
                    }
                }
                bool ok = retain(i, [&](const Entry& e) {
                    int m = e.sites;
                    std::uint8_t need_cnt = unfixed_in_j[m] ? 2 : 1;
                    for (int bits = m; bits;) {
                        int sub9 = m ^ bit(next(bits));
                        if (unfixed_cnt9[sub9] >= need_cnt) return true;
                    }
                    return false;
                });
                for (int sub9 : unfixed_touched9) unfixed_cnt9[sub9] = 0;
                for (int m : unfixed_touched_j) unfixed_in_j[m] = 0;
                if (!ok) return false;
            }
            if (!changed) break;
        }
        return true;
    }

    bool dom_step(int depth, int rank, int site) {
        for (int j : priority) {
            const auto& s = scopes[j];
            int r = s.inverse ? site : rank, x = s.inverse ? rank : site;
            int o = s.origin, relative = norm(r - o);
            const auto& p = s.inverse ? labels : pos;
            bool inside = bool(s.arc & bit(r));
            bool marked = relative == 0 || relative == 9 || relative == 10 || relative == 20;
            auto get = [&](int z) { int v = p[norm(o + z)]; return v < 0 ? -1 : norm(v - o); };
            int a = -1, b = -1, c = -1, z = -1;
            if (marked) { a = get(0); b = get(9); c = get(10); z = get(-1); }
            const auto& prev_layer = layers[depth][j];
            auto& dst = layers[depth + 1][j];
            dom_clear(dst);
            for (const Entry& e : prev_layer.values) {
                if (bool(e.sites & bit(x)) != inside) continue;
                if (marked && !T.partial_marks.permits(e.relative, a, b, c, z)) continue;
                dom_add(dst, e);
            }
            if (dst.values.empty()) return false;
            if (!T.legacy && dst.values.size() == 1 && (prev_layer.values.size() > 1 || marked)) {
                const Entry& only = dst.values[0];
                if (!possible_fast(only.relative, o, p) || !possible_slow(only.relative, o, p))
                    return false;
            }
        }
        return true;
    }

    static bool dom_augment(int r, const std::array<int, n>& doms, std::array<int, n>& owner, int& seen) {
        for (int sites = doms[r] & ~seen; sites; sites &= ~seen) {
            int x = next(sites);
            seen |= bit(x);
            if (owner[x] < 0 || dom_augment(owner[x], doms, owner, seen)) {
                owner[x] = r;
                return true;
            }
        }
        return false;
    }

    int dom_choose(int depth, int remaining, int free, int paid) {
        allowed.fill(free);
        incoming.fill(remaining);
        for (int j : priority) {
            const auto& s = scopes[j];
            const auto& a = layers[depth][j];
            auto& dst = s.inverse ? incoming : allowed;
            int todo = s.inverse ? free : remaining;
            for (int bits = todo & s.arc; bits;) dst[next(bits)] &= a.any_in;
            for (int bits = todo & ~s.arc; bits;) dst[next(bits)] &= a.any_out;
        }
        for (int bits = free; bits;) {
            int x = next(bits);
            for (int bad = remaining & ~incoming[x]; bad;) allowed[next(bad)] &= ~bit(x);
        }
        int best = -1, choices = n + 1, least = paid, greatest = paid;
        for (int r : order) if (remaining & bit(r)) {
            int count = pc(allowed[r]), lo = n, hi = 0;
            if (!count) return -1;
            if (count < choices) { best = r; choices = count; }
            for (int bits = allowed[r]; bits;) {
                int d = distance(r, next(bits));
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
            least += lo;
            greatest += hi;
        }
        if (least > 179 || greatest < 135) return -1;
        std::array<int, n> owner;
        owner.fill(-1);
        for (int bits = remaining; bits;) {
            int r = next(bits), seen = 0;
            if (!dom_augment(r, allowed, owner, seen)) return -1;
        }
        return best;
    }

    bool known(int rank) const {
        if (T.run_neighbors.contains(pos, rank) || T.run_neighbors.contains(labels, pos[rank]))
            return true;
        // Legacy CL-21-3-7: {3,3,3,3,3,3,4,4,5,6,6};
        // Current AGY-14: d<=5 by (684), d=6 by 1-turn to odd d=5, d=7 by CL-21-3-7, d=8..10 need=4 by (888)/CL-21-10.
        const int even_leg[11] = {3, 3, 3, 3, 3, 3, 4, 4, 5, 6, 6};
        const int even_cur[11] = {3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4};
        int d = distance(rank, pos[rank]);
        int need = (T.legacy ? even_leg : even_cur)[d], length = 1;
        for (int sign : {-1, 1}) for (int j = 1; j < need; ++j) {
            if (pos[norm(rank + sign * j)] != norm(pos[rank] + sign * j)) break;
            if (++length == need) return true;
        }
        return false;
    }

    bool common_interval_legacy(int rank, int direction) const {
        int mask = 0;
        for (int j = 0; j < 13; ++j) {
            int site = pos[norm(rank + j * direction)];
            if (site < 0) break;
            mask |= bit(site);
            if (j >= 7 && pc(mask & ~left(mask, 1)) == 1) return true;
        }
        return false;
    }

    // (542): any contiguous rank interval of width 8..13 containing `rank` mapped onto a contiguous site interval
    bool common_interval_containing(int rank) const {
        int L = 0, R = 0;
        while (L < 12 && pos[norm(rank - L - 1)] >= 0) ++L;
        while (R < 12 && pos[norm(rank + R + 1)] >= 0) ++R;
        int len = L + 1 + R;
        if (len < 8) return false;
        int start = norm(rank - L);
        std::array<int, 26> pref{};
        for (int i = 0; i < len; ++i)
            pref[i + 1] = pref[i] | bit(pos[norm(start + i)]);
        for (int i = 0; i <= L; ++i) {
            int j_min = std::max(L, i + 7);
            int j_max = std::min(len - 1, i + 12);
            for (int j = j_min; j <= j_max; ++j) {
                int mask = pref[j + 1] ^ pref[i];
                if (pc(mask & ~left(mask, 1)) == 1) return true;
            }
        }
        return false;
    }

    // (959), (979), (985), (681), (730), (747): 1-turn move to a proved odd <=37 compound run family
    bool one_turn_odd_compound(const Placement& p, int assigned_mask, int cur_links) const {
        for (int s = 0; s < n; ++s) {
            if ((assigned_mask & T.arc4[s]) != T.arc4[s]) continue;
            int a0 = p[s], a1 = p[norm(s + 1)], a2 = p[norm(s + 2)], a3 = p[norm(s + 3)];
            int prev = p[norm(s - 1)], aft = p[norm(s + 4)];
            int base = cur_links & ~T.five_bonds[s];

            int l1 = base
                | ((prev >= 0 && a1 == norm(prev + 1)) ? bit(norm(s - 1)) : 0)
                | ((a2 == norm(a1 + 1)) ? bit(s) : 0)
                | ((a3 == norm(a2 + 1)) ? bit(norm(s + 1)) : 0)
                | ((a0 == norm(a3 + 1)) ? bit(norm(s + 2)) : 0)
                | ((aft >= 0 && aft == norm(a0 + 1)) ? bit(norm(s + 3)) : 0);
            if (T.odd_sorted[l1]) return true;

            int l2 = base
                | ((prev >= 0 && a3 == norm(prev + 1)) ? bit(norm(s - 1)) : 0)
                | ((a0 == norm(a3 + 1)) ? bit(s) : 0)
                | ((a1 == norm(a0 + 1)) ? bit(norm(s + 1)) : 0)
                | ((a2 == norm(a1 + 1)) ? bit(norm(s + 2)) : 0)
                | ((aft >= 0 && aft == norm(a2 + 1)) ? bit(norm(s + 3)) : 0);
            if (T.odd_sorted[l2]) return true;
        }
        return false;
    }

    struct Cut {
        int origin = 0;
        bool inverse = false;
        std::uint64_t size = UINT64_MAX;
        std::vector<int> masks;
    };

    Cut choose(int assigned, int used) {
        static const std::array<std::uint64_t, 17> factorial{
            1ULL, 1ULL, 2ULL, 6ULL, 24ULL, 120ULL, 720ULL, 5040ULL, 40320ULL,
            362880ULL, 3628800ULL, 39916800ULL, 479001600ULL, 6227020800ULL,
            87178291200ULL, 1307674368000ULL, 20922789888000ULL};
        Cut best;
        for (int inverse : {0, 1}) {
            const Placement& p = inverse ? labels : pos;
            int fixed = inverse ? used : assigned, free = full ^ (inverse ? assigned : used);
            for (int o = 0; o < n; ++o) {
                int forced = 0;
                for (int ranks = arcs[o] & fixed; ranks;) forced |= bit(p[next(ranks)]);
                int need = 10 - pc(forced), rem = pc(free) - need;
                if (need < 0 || rem < 0 || need > 16 || rem > 16) continue;
                Cut test{o, bool(inverse), 0, {}};
                for (int sub = free;; sub = (sub - 1) & free) {
                    if (pc(sub) == need) {
                        int m = right(forced | sub, o);
                        if (T.index[m] >= 0 && T.graph[T.index[m]].next && possible_full(m, o, p))
                            test.masks.push_back(forced | sub);
                    }
                    if (!sub) break;
                }
                test.size = test.masks.size() * factorial[need] * factorial[rem];
                if (!test.size) return test;
                if (test.size < best.size) best = std::move(test);
            }
        }
        return best;
    }

    void schedule(int assigned) {
        order.clear();
        while (assigned != full) {
            int best = -1, score = -1;
            for (int remaining = full ^ assigned; remaining;) {
                int rank = next(remaining), v = 0;
                for (int o = 0; o < n; ++o) if (arcs[o] & bit(rank)) v += 1 << pc(arcs[o] & assigned);
                int relative = norm(rank - origin);
                if (relative == 0 || relative == 9 || relative == 10 || relative == 20) v += 4096;
                if (v > score) { score = v; best = rank; }
            }
            order.push_back(best);
            assigned |= bit(best);
        }
    }

    // (982)-(983): minimum strict surplus <= 7 across all 21 destination phases and both orientations
    static bool surplus_at_most_seven(const Placement& p) {
        for (int pass = 0; pass < 2; ++pass) {
            std::array<int, n> hist{};
            if (pass == 0) {
                for (int i = 0; i < n; ++i) ++hist[norm(p[i] - i)];
            } else {
                for (int i = 0; i < n; ++i) ++hist[norm(i - p[i])];
            }
            for (int rot = 0; rot < n; ++rot) {
                // Relative to rotation `rot`, displacements are d_i = norm((p[i] - i) - rot).
                // Strict balanced lift with m positives in 1..20 and K = 21 - m negatives (including 0 -> -21?
                // Wait: in (971)/(982), strict balanced lift requires NO fixed points at destination `rot`, i.e., hist[rot] == 0!)
                if (hist[rot] != 0) continue;
                // Choose split c in 1..20: values 1..c-1 move positive (+v), values c..20 move negative (v - 21, magnitude 21 - v):
                int pos_cnt = 0, pos_sum = 0, neg_cnt = 21, neg_sum = 0;
                for (int v = 1; v < n; ++v) neg_sum += hist[norm(rot + v)] * (n - v);
                for (int c = 1; c <= n; ++c) {
                    if (pos_sum == neg_sum) {
                        int larger = std::max(pos_cnt, neg_cnt);
                        if (pos_sum - larger <= 7) return true;
                    }
                    if (c < n) {
                        int cnt = hist[norm(rot + c)];
                        pos_cnt += cnt;
                        pos_sum += cnt * c;
                        neg_cnt -= cnt;
                        neg_sum -= cnt * (n - c);
                    }
                }
            }
        }
        return false;
    }

    void check_terminal_leaf() {
        ++terminals;
        auto forward_board = inverted_cell ? labels : pos;
        term_boards.push_back(forward_board);
        bool priced = false;
        if (!T.legacy && surplus_at_most_seven(forward_board)) {
            priced = true;
        }
        if (!priced) {
            static std::mutex term_mtx;
            std::lock_guard<std::mutex> lk(term_mtx);
            if (covered_sharp_board(labels.data(), T.cap) || (!T.legacy && covered_sharp_board(pos.data(), T.cap)))
                priced = true;
        }
        if (!priced) {
            ++open_count;
            open_boards.push_back(forward_board);
        }
    }

    void search_domains(int root, int assigned, int used, int depth, int links, int links_inv, int paid) {
        ++nodes;
        if (T.sorted_runs[links] ||
            (root >= 0 && !possible_fast(right(root, origin), origin, pos)) ||
            !passes_fast(pos, assigned) || !passes_fast(labels, used))
            return;
        if ((root >= 0 && !possible_slow(right(root, origin), origin, pos)) ||
            !passes_slow(pos, assigned) || !passes_slow(labels, used))
            return;
        if (assigned == full) {
            int sign = 0, seen = 0;
            for (int x : pos) { sign ^= pc(seen >> (x + 1)) & 1; seen |= bit(x); }
            if (sign != T.cap % 2 || paid < 135 || paid > 179) return;
            check_terminal_leaf();
            return;
        }
        int r = dom_choose(depth, full ^ assigned, full ^ used, paid);
        if (r < 0) return;
        for (int bits = allowed[r]; bits;) {
            int x = next(bits);
            pos[r] = x;
            labels[x] = r;
            int ext = links
                | (pos[norm(r - 1)] == norm(x - 1) ? bit(norm(r - 1)) : 0)
                | (pos[norm(r + 1)] == norm(x + 1) ? bit(r) : 0);
            int ext_inv = links_inv
                | (labels[norm(x - 1)] == norm(r - 1) ? bit(norm(x - 1)) : 0)
                | (labels[norm(x + 1)] == norm(r + 1) ? bit(x) : 0);
            bool ci = T.legacy ? (common_interval_legacy(r, 1) || common_interval_legacy(r, -1))
                               : common_interval_containing(r);
            bool odd_comp = !T.legacy &&
                (one_turn_odd_compound(pos, assigned | bit(r), ext) ||
                 one_turn_odd_compound(labels, used | bit(x), ext_inv));
            if (!T.sorted_runs[ext] && !known(r) && !ci && !odd_comp && dom_step(depth, r, x))
                search_domains(root, assigned | bit(r), used | bit(x), depth + 1, ext, ext_inv, paid + distance(r, x));
            pos[r] = labels[x] = -1;
        }
    }

    std::string certify_arrows(int d_shift, const std::string& tag, const std::vector<std::pair<int, int>>& extras, int mode) {
        // mode: 0 = dom_start(origin, m), 1 = dom_start_unfixed(), 2 = RootProjection+ForwardMasks+InversePrefixes
        pos.fill(-1);
        labels.fill(-1);
        int used = 0, assigned = (1 << 3) - 1;
        for (int i = 0; i < 3; ++i) {
            int site = norm(i + d_shift);
            pos[i] = site;
            labels[site] = i;
            used |= bit(site);
        }
        for (auto [r, x] : extras) {
            if (r < 0 || r >= n || x < 0 || x >= n) throw std::runtime_error("Arrow out of range");
            if (pos[r] == x && labels[x] == r) continue;
            if ((assigned & bit(r)) || (used & bit(x))) throw std::runtime_error("Conflicting extra arrow");
            pos[r] = x;
            labels[x] = r;
            assigned |= bit(r);
            used |= bit(x);
        }
        nodes = terminals = open_count = 0;
        term_boards.clear();
        open_boards.clear();
        Cut best = choose(assigned, used);
        inverted_cell = best.inverse;
        if (best.size) {
            if (best.inverse) {
                std::swap(labels, pos);
                std::swap(assigned, used);
            }
            origin = best.origin;
            schedule(assigned);
            int joins = 0, links = 0, links_inv = 0, total_known = 0;
            for (int bits = assigned; bits;) {
                int r = next(bits);
                total_known += distance(r, pos[r]);
                if (pos[norm(r + 1)] == norm(pos[r] + 1)) { ++joins; links |= bit(r); }
            }
            for (int bits = used; bits;) {
                int x = next(bits);
                if (labels[norm(x + 1)] == norm(labels[x] + 1)) links_inv |= bit(x);
            }
            bool closed = joins >= 10 || T.sorted_runs[links];
            for (int bits = assigned; bits && !closed;) {
                int r = next(bits);
                closed = known(r) || (T.legacy ? common_interval_legacy(r, 1) : common_interval_containing(r));
            }
            if (!closed && !T.legacy) {
                closed = one_turn_odd_compound(pos, assigned, links) ||
                         one_turn_odd_compound(labels, used, links_inv);
            }
            if (!closed) {
                if (mode == 2) {
                    build_inverse_prefixes(assigned);
                    build_forward_masks(assigned, used);
                    build_root_projection(assigned, used);
                    build_restrictions(used, assigned);
                    for (int m : best.masks)
                        if (inv_start(m) && rp_start(m))
                            search_rp(m, assigned, used, joins, 0, links, links_inv, rp_total_known);
                } else {
                    dom_build(assigned, used);
                    if (mode == 1) {
                        if (dom_start_unfixed())
                            search_domains(-1, assigned, used, 0, links, links_inv, total_known);
                    } else {
                        for (int m : best.masks)
                            if (dom_start(origin, m))
                                search_domains(m, assigned, used, 0, links, links_inv, total_known);
                    }
                }
            }
        }
        std::ostringstream out;
        out << "Cell 38 " << d_shift << ' ' << tag
            << " raw " << best.size << " masks " << best.masks.size()
            << " visits " << nodes << " terminals " << terminals << " open " << open_count;
        if (const char* emit_t = std::getenv("AGY_EMIT_TERMS"); emit_t && *emit_t) {
            for (const auto& b : term_boards) {
                out << "\nTERM " << tag;
                for (int x : b) out << ' ' << x;
            }
        }
        for (const auto& b : open_boards) {
            out << "\nOPEN " << tag;
            for (int x : b) out << ' ' << x;
        }
        return out.str();
    }
};

struct Job {
    std::string tag;
    std::vector<std::pair<int, int>> extras;
};

int run_search(const std::string& graph_path, int workers, bool legacy_triple7, int mode) {
    if (workers < 1) return 2;
    const int d_shift = legacy_triple7 ? 7 : 8;
    const int last_site = d_shift + 2;
    const int before_site = d_shift - 1;

    SharedTables tables(38, graph_path, legacy_triple7);
    // Pre-warm static terminal charts before spawning workers, redirecting BFS progress to stderr:
    {
        static const int warm_even[21] = {8,9,10,12,13,14,15,16,17,18,19,20,0,1,2,3,4,5,6,7,11};
        auto* orig_buf = std::cout.rdbuf(std::cerr.rdbuf());
        try { (void)covered_sharp_board(warm_even, 38); } catch (...) { std::cout.rdbuf(orig_buf); throw; }
        std::cout.rdbuf(orig_buf);
    }

    std::vector<Job> jobs;
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int u, v;
        if (!(iss >> u >> v)) return 2;
        Job job;
        if (u >= 0) job.extras.emplace_back(3, u);
        if (v >= 0) job.extras.emplace_back(norm(last_site - v), before_site);
        std::ostringstream tag;
        tag << u << ' ' << v;
        int r, x;
        while (iss >> r >> x) {
            job.extras.emplace_back(r, x);
            tag << ' ' << r << ':' << x;
        }
        job.tag = tag.str();
        jobs.push_back(std::move(job));
    }

    std::vector<std::string> results(jobs.size());
    std::atomic<std::size_t> cursor{0};
    auto run_worker = [&]() {
        Worker w(tables);
        for (;;) {
            std::size_t idx = cursor++;
            if (idx >= jobs.size()) break;
            results[idx] = w.certify_arrows(d_shift, jobs[idx].tag, jobs[idx].extras, mode);
            if (const char* prog = std::getenv("AGY_PROGRESS"); prog && *prog) {
                static std::mutex io_m;
                static std::size_t done_cnt = 0;
                std::lock_guard<std::mutex> lk(io_m);
                ++done_cnt;
                std::cerr << "[done " << done_cnt << "/" << jobs.size() << "] " << results[idx] << std::endl;
            }
        }
    };
    int nt = std::min<int>(workers, std::max<std::size_t>(1, jobs.size()));
    std::vector<std::thread> pool;
    for (int i = 1; i < nt; ++i) pool.emplace_back(run_worker);
    run_worker();
    for (auto& t : pool) t.join();
    for (const auto& s : results) std::cout << s << '\n';
    return 0;
}
} // namespace triple_shift8_physical
#endif

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--census")
        return triple_shift8_census_windows::run_census();
    if (argc == 3 && std::string(argv[1]) == "--windows")
        return triple_shift8_census_windows::run_windows(argv[2]);
#ifndef WRAPPED4_TRIPLE_SHIFT8_STANDALONE
    if (argc == 4 && std::string(argv[1]) == "--search")
        return triple_shift8_physical::run_search(argv[2], std::stoi(argv[3]), false, 2);
    if (argc == 4 && std::string(argv[1]) == "--search-dom")
        return triple_shift8_physical::run_search(argv[2], std::stoi(argv[3]), false, 0);
    if (argc == 4 && std::string(argv[1]) == "--search-unfixed")
        return triple_shift8_physical::run_search(argv[2], std::stoi(argv[3]), false, 1);
    if (argc == 4 && std::string(argv[1]) == "--legacy-triple7")
        return triple_shift8_physical::run_search(argv[2], std::stoi(argv[3]), true, 0);
#endif
    return 2;
}
