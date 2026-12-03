// Certify d_4(P) <= 37 for every odd 21-site permutation with a 6-run at shift +-10.
// Modes:
//   --census                         Exact parity-aware union census + literal 7!/9! controls
//   --windows <PRIORITY_GRAPH_DIR>   Exact 12-window (7,8)-split survivor matrix + 8! controls
//   --search  <GRAPH_FILE> <WORKERS> Multi-threaded physical search verifier (reads jobs on stdin)
// Define WRAPPED4_SIX_SHIFT10_STANDALONE to build --census and --windows with zero external headers.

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

#ifndef WRAPPED4_SIX_SHIFT10_STANDALONE
#define WRAPPED4_NINE_LIBRARY
#include "signed-hall-nine.cpp"
#endif

namespace six_shift10_census_windows {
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
    std::vector<std::pair<unsigned, int>> active;
    for (unsigned s = 0; s <= mask_all; ++s)
        if (mu[s] != 0) active.emplace_back(s, mu[s]);

    int gap = (2 * d) % sz;
    Int128 comp_even = 0, comp_odd = 0;
    for (auto [sp, mp] : active) {
        unsigned forbid_sm = sp | rot_l(sp, gap, sz);
        for (auto [sm, mm] : active) {
            if (sm & forbid_sm) continue;
            Int128 coeff = Int128(mp) * Int128(mm);
            int k = __builtin_popcount(sp) + __builtin_popcount(sm);
            if (sz - k >= 2) {
                Int128 half = fact[sz - k] / 2;
                comp_even += coeff * half;
                comp_odd += coeff * half;
            } else {
                std::vector<int> p(sz, -1);
                unsigned used_sites = 0;
                for (int i = 0; i < sz; ++i) {
                    if ((sp >> i) & 1) { p[i] = (i + d) % sz; used_sites |= 1u << p[i]; }
                    else if ((sm >> i) & 1) { p[i] = (i + sz - d) % sz; used_sites |= 1u << p[i]; }
                }
                if (sz - k == 1) {
                    int rem_r = __builtin_ctz(mask_all ^ (sp | sm));
                    int rem_x = __builtin_ctz(mask_all ^ used_sites);
                    p[rem_r] = rem_x;
                }
                int parity = 0;
                unsigned seen = 0;
                for (int i = 0; i < sz; ++i) {
                    parity ^= __builtin_popcount(seen >> (p[i] + 1)) & 1;
                    seen |= 1u << p[i];
                }
                if (parity == 0) comp_even += coeff;
                else comp_odd += coeff;
            }
        }
    }
    return {fact[sz] / 2 - comp_even, fact[sz] / 2 - comp_odd};
}

void check_literal_shift(int sz, int w, int d) {
    std::vector<int> p(sz);
    std::iota(p.begin(), p.end(), 0);
    Int128 lit_even = 0, lit_odd = 0;
    do {
        bool hit = false;
        for (int r = 0; r < sz && !hit; ++r) {
            for (int s : {d, sz - d}) {
                bool ok = true;
                for (int j = 0; j < w; ++j)
                    if (p[(r + j) % sz] != (r + s + j) % sz) { ok = false; break; }
                if (ok) { hit = true; break; }
            }
        }
        if (hit) {
            int parity = 0;
            unsigned seen = 0;
            for (int x : p) { parity ^= __builtin_popcount(seen >> (x + 1)) & 1; seen |= 1u << x; }
            if (parity == 0) ++lit_even; else ++lit_odd;
        }
    } while (std::next_permutation(p.begin(), p.end()));
    auto got = count_pm_shift_union(sz, w, d);
    if (got.even != lit_even || got.odd != lit_odd)
        throw std::runtime_error("Literal shift-union control failed");
    std::cout << "Shift-union control n=" << sz << " w=" << w << " d=+-" << d
              << " even " << dec128(lit_even) << " odd " << dec128(lit_odd) << '\n';
}

int run_census() {
    check_literal_shift(7, 3, 2);
    check_literal_shift(7, 4, 2);
    check_literal_shift(9, 4, 3);
    check_literal_shift(9, 5, 4);
    check_literal_shift(9, 6, 4);
    auto c10 = count_pm_shift_union(21, 6, 10);
    Int128 f15_half = 1, f13_half = 1;
    for (int i = 2; i <= 15; ++i) f15_half *= i;
    for (int i = 2; i <= 13; ++i) f13_half *= i;
    f15_half /= 2;
    f13_half /= 2;
    std::cout << "Normalized P(0..5)=10..15 odd " << dec128(f15_half)
              << " seven-run " << dec128(27 * f13_half)
              << " non-extending " << dec128(183 * f13_half) << '\n';
    std::cout << "Union over 21 starts and shifts +-10 even " << dec128(c10.even)
              << " odd " << dec128(c10.odd) << std::endl;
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

using MarkList = std::array<int, 5>;
using Counts = std::array<std::uint64_t, 21>;
using Matrix = std::array<Counts, 21>;
using Table = std::unordered_map<unsigned, Counts>;

struct Key {
    int overlap = 0, inside = 0, low_images = 0;
    unsigned pairs = 0;
    unsigned pack() const { return overlap | (inside << 4) | (low_images << 9) | (pairs << 14); }
    static Key read(unsigned u) { return {int(u & 15), int((u >> 4) & 31), int((u >> 9) & 31), u >> 14}; }
};

unsigned signature(int target_half, int count, const MarkList& targets,
                   int u, const MarkList& images, bool inverse) {
    Key key;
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

std::uint64_t completions(unsigned code, int length, int src_half, int dst_half, int count,
                          const MarkList& src, const MarkList& dst) {
    Key k = Key::read(code);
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

struct Enumerator6 {
    const StandaloneWindowScreen& graph;
    int start, dest, d, width, length, full_ext, center, half, target_half;
    bool inverse;
    MarkList sources, targets;
    std::array<int, 16> locations{}, actual_site{};
    std::vector<int> expanded;
    Table rows;
    std::uint64_t central_marks = 0;

    Enumerator6(const StandaloneWindowScreen& g, int shift, bool reverse)
        : graph(g),
          start(reverse ? shift : 0),
          dest(reverse ? 0 : shift),
          d(shift),
          width(6),
          length(15),
          full_ext((1 << 15) - 1),
          center(reverse ? 3 : 2),
          half(5 + center),
          target_half(15 - half),
          inverse(reverse),
          sources{half - 1, half, half - 2, half + 1, reverse ? 14 : 0},
          targets{target_half - 1, target_half, target_half - 2, target_half + 1, reverse ? 0 : 14},
          expanded(1 << 15) {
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
        if (depth == 2 && !windows(center, u)) return;
        if (depth == 3 && !windows(center - 1, u ^ (1 << locations[half - 1]))) return;
        if (depth == 4) {
            if (!windows(center + 1, u | (1 << locations[half]))) return;
            ++central_marks;
        }
        if (depth == 5) {
            MarkList images;
            for (int j = 0; j < 5; ++j) images[j] = locations[sources[j]];
            int endpoint = mod21(d + (inverse ? -1 : 1) * (images[4] - sources[4]));
            unsigned key = signature(target_half, 5, targets, u, images, inverse);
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

void check_small_8(int left = 4, int right = 4) {
    const MarkList src{0, 2, 4}, dst{1, 3, 6};
    Table forward, backward;
    std::uint64_t literal = 0;
    std::array<int, 8> p;
    std::iota(p.begin(), p.end(), 0);
    std::array<std::map<std::pair<int, MarkList>, bool>, 2> emitted;
    do {
        std::array<int, 8> inv{};
        for (int i = 0; i < 8; ++i) inv[p[i]] = i;
        bool passes = true;
        for (int side : {0, 1}) {
            const auto& v = side ? inv : p;
            const auto& source = side ? dst : src;
            const auto& target = side ? src : dst;
            int u = 0;
            for (int i = 0; i < (side ? right : left); ++i) u |= 1 << v[i];
            MarkList images{};
            for (int j = 0; j < 3; ++j) images[j] = v[source[j]];
            bool keep = (u + 3 * images[0] + images[1] + side) % 5 != 0;
            passes = passes && keep;
            if (keep && emitted[side].emplace(std::make_pair(u, images), true).second)
                ++(side ? backward : forward)[signature(side ? left : right, 3, target, u, images, side)][0];
        }
        literal += passes;
    } while (std::next_permutation(p.begin(), p.end()));
    std::uint64_t grouped = 0;
    for (auto const& [key, f] : forward)
        if (auto it = backward.find(key); it != backward.end())
            grouped += f[0] * it->second[0] * completions(key, 8, left, right, 3, src, dst);
    std::uint64_t want = (left == right) ? 26030ULL : 25986ULL;
    if (grouped != literal || literal != want)
        throw std::logic_error("Eight-label projection control failed");
    std::cout << (left == right ? "Eight-label (4,4) joint control " : "Unequal halves (3,5) joint control ")
              << literal << " of 40320\n";
}

int run_windows(const std::string& dir) {
    check_small_8(4, 4);
    check_small_8(3, 5);
    StandaloneWindowScreen graph(dir, 37);
    int d = 10;
    Enumerator6 f(graph, d, false), b(graph, d, true);
    f.run();
    b.run();
    if (f.central_marks != b.central_marks)
        throw std::logic_error("Central mark symmetry failed");
    std::cout << "Central marks " << f.central_marks << '\n';
    Matrix cells{};
    for (auto const& [key, left] : f.rows) {
        auto hit = b.rows.find(key);
        if (hit == b.rows.end()) continue;
        auto ways = completions(key, f.length, f.half, b.half, 5, f.sources, b.sources);
        if (ways % 2) throw std::logic_error("Expected a free sign-reversing transposition");
        for (int a = 0; a < 21; ++a) if (left[a])
            for (int bm = 0; bm < 21; ++bm) cells[a][bm] += left[a] * hit->second[bm] * (ways / 2);
    }
    std::uint64_t total = 0, nonext = 0;
    for (int a = 0; a < 21; ++a) for (int bm = 0; bm < 21; ++bm) if (cells[a][bm]) {
        if (cells[a][bm] != cells[bm][a]) throw std::logic_error("Reflection-inverse symmetry failed");
        std::cout << "Cell " << d << ' ' << a << ' ' << bm << ' ' << cells[a][bm] << '\n';
        total += cells[a][bm];
        if (a != d && bm != d) nonext += cells[a][bm];
    }
    if (total != 381000366380ULL)
        throw std::logic_error("Unexpected 12-window odd six-run survivor total");
    std::cout << "Displacement " << d << " odd six-run window survivors " << total
              << " non-extending " << nonext << std::endl;
    return 0;
}
} // namespace six_shift10_census_windows

#ifndef WRAPPED4_SIX_SHIFT10_STANDALONE
namespace six_shift10_physical {
using Placement = std::array<int, n>;
#include "twentyone_partial_window_marks.hpp"

struct SharedTables {
    int cap;
    JointChart nine_chart;
    AlternatingTest nine_prefixes;
    NeighborCuts neighbors;
    JointChart ten_chart;
    AlternatingTest ten_prefixes;
    PartialMarks partial_marks;
    std::vector<int> index = std::vector<int>(N, -1);
    std::vector<Node> graph;
    std::vector<unsigned char> sorted_runs;

    SharedTables(int budget, const std::string& graph_file)
        : cap(budget),
          nine_chart(9, budget),
          nine_prefixes(nine_chart),
          neighbors(budget - 1, "."),
          ten_chart(10, budget),
          ten_prefixes(ten_chart) {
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
                                    for (size_t i = 0; i < price.size(); ++i)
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

        // Proved odd-board interval bounds at budget 37 on a shift-10 six-run board:
        // (671): any 7-run; (908): any disjoint 5+3 pair of runs at arbitrary displacements;
        // (809): 4+4+4 and 4+4+3; (681), (730), (747): signed run-count and 12-run bounds.
        sorted_runs.assign(1 << n, 0);
        auto seed = [&](std::vector<int> widths) {
            auto place = [&](auto&& self, int i, int occupied, int joins) -> void {
                if (i == int(widths.size())) { sorted_runs[joins] = 1; return; }
                int w = widths[i];
                for (int j = 0; j < n; ++j) {
                    int positions = left((1 << w) - 1, j);
                    if (!(occupied & positions))
                        self(self, i + 1, occupied | positions, joins | left((1 << (w - 1)) - 1, j));
                }
            };
            place(place, 0, 0, 0);
        };
        seed({7});
        seed({5, 3});
        seed({4, 4, 4});
        seed({4, 4, 3});
        for (int mask = 0; mask <= full; ++mask) {
            if (pc(mask) >= 10) sorted_runs[mask] = 1;
            if (pc(mask) == 9) {
                int starts = mask & ~left(mask, 1);
                if (pc(starts) <= 3 || pc(starts & right(mask, 1)) <= 1) sorted_runs[mask] = 1;
            }
        }
        for (int w = 1; w <= full; w <<= 1)
            for (int block = w; block <= full; block += 2 * w)
                for (int j = 0; j < w; ++j)
                    sorted_runs[block + j] |= sorted_runs[block - w + j];
        for (int mask = 0; mask <= full; ++mask)
            if (((mask & 31) == 31) && pc(mask) >= 9 && !sorted_runs[mask])
                throw std::logic_error("Expected every >=9-join 6-run mask to be closed");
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

    struct Costs { unsigned char minimum = 0, maximum = 0; };
    std::array<std::vector<Costs>, 2> tails;
    std::vector<unsigned> small = std::vector<unsigned>(1 << n);
    std::vector<std::vector<std::pair<int, int>>> nine_checks;
    int total_known = 0;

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
    std::array<unsigned, 17> rp_need{};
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

    bool known(int rank) const {
        // (671), (684), (798): certified odd single-run lengths at unsigned displacements 0..10
        const int odd_need[11] = {3, 3, 3, 3, 3, 3, 4, 5, 6, 6, 7};
        int d = distance(rank, pos[rank]);
        int need = odd_need[d], length = 1;
        for (int sign : {-1, 1}) for (int j = 1; j < need; ++j) {
            if (pos[norm(rank + sign * j)] != norm(pos[rank] + sign * j)) break;
            if (++length == need) return true;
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

    bool travel_ok(int free, int root, int paid) const {
        auto a = tails[0][small[free & ~root]], b = tails[1][small[free & root]];
        return paid + a.minimum + b.minimum <= 183 && paid + a.maximum + b.maximum >= 124;
    }

    void build_restrictions(int used, int assigned) {
        std::vector<int> sites, ranks[2];
        total_known = 0;
        for (int i = 0; i < n; ++i) {
            if (!(used & bit(i))) sites.push_back(i);
            if (assigned & bit(i)) total_known += distance(i, pos[i]);
        }
        for (int r : order) ranks[bool(arcs[origin] & bit(r))].push_back(r);
        int count = 1 << sites.size();
        std::vector<int> physical(count, 0);
        for (int s = 1; s < count; ++s) {
            int j = __builtin_ctz(unsigned(s));
            physical[s] = physical[s & (s - 1)] | bit(sites[j]);
            small[physical[s]] = s;
        }
        small[0] = 0;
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

    void check_terminal_leaf() {
        ++terminals;
        auto forward_board = inverted_cell ? labels : pos;
        term_boards.push_back(forward_board);
        static std::mutex term_mtx;
        std::lock_guard<std::mutex> lk(term_mtx);
        if (!covered_sharp_board(labels.data(), T.cap) && !covered_sharp_board(pos.data(), T.cap)) {
            ++open_count;
            open_boards.push_back(forward_board);
        }
    }

    void search(int root, int assigned, int used, int joins, int d, int links, int paid) {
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
            int sign = 0, seen = 0, travel = 0;
            for (int r = 0; r < n; ++r) {
                int x = pos[r];
                sign ^= pc(seen >> (x + 1)) & 1; seen |= bit(x);
                travel += distance(r, x);
            }
            if (sign != T.cap % 2 || travel < 124 || travel > 183) return;
            check_terminal_leaf();
            return;
        }
        int r = order[d], domain = (arcs[origin] & bit(r)) ? root : full ^ root;
        for (int sites = domain & ~used; sites;) {
            int x = next(sites);
            pos[r] = x; labels[x] = r;
            bool before = pos[norm(r - 1)] == norm(x - 1), after = pos[norm(r + 1)] == norm(x + 1);
            int extended = links | (before ? bit(norm(r - 1)) : 0) | (after ? bit(r) : 0);
            if (!T.sorted_runs[extended] && inv_step(d, x) && rp_step(d, x) && fwd_step(d, x) &&
                !known(r) && !common_interval_containing(r))
                search(root, assigned | bit(r), used | bit(x), joins + before + after, d + 1, extended, paid + distance(r, x));
            labels[x] = pos[r] = -1;
        }
    }

    std::string certify_arrows(const std::string& tag, const std::vector<std::pair<int, int>>& extras) {
        pos.fill(-1);
        labels.fill(-1);
        int used = 0, assigned = (1 << 6) - 1;
        for (int i = 0; i < 6; ++i) {
            int site = norm(i + 10);
            pos[i] = site; labels[site] = i;
            used |= bit(site);
        }
        for (auto [r, x] : extras) {
            if (r < 0 || r >= n || x < 0 || x >= n) throw std::runtime_error("Arrow out of range");
            if (pos[r] == x && labels[x] == r) continue;
            if ((assigned & bit(r)) || (used & bit(x))) throw std::runtime_error("Conflicting extra arrow");
            pos[r] = x; labels[x] = r;
            assigned |= bit(r); used |= bit(x);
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
            build_inverse_prefixes(assigned);
            build_forward_masks(assigned, used);
            build_root_projection(assigned, used);
            int joins = 0, links = 0;
            for (int bits = assigned; bits;) {
                int r = next(bits);
                if (pos[norm(r + 1)] == norm(pos[r] + 1)) { ++joins; links |= bit(r); }
            }
            build_restrictions(used, assigned);
            bool closed = joins >= 9 || T.sorted_runs[links];
            for (int bits = assigned; bits && !closed;) {
                int r = next(bits);
                closed = known(r) || common_interval_containing(r);
            }
            if (!closed) {
                for (int m : best.masks)
                    if (inv_start(m) && rp_start(m)) search(m, assigned, used, joins, 0, links, total_known);
            }
        }
        std::ostringstream out;
        out << "Cell 37 10 " << tag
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

int run_search(const std::string& graph_path, int workers) {
    if (workers < 1) return 2;
    SharedTables tables(37, graph_path);
    // Pre-warm static terminal charts before spawning workers, redirecting BFS progress to stderr:
    {
        static const int warm_board[21] = {9,10,11,12,13,2,15,18,17,16,1,0,20,14,5,4,3,8,7,6,19};
        auto* orig_buf = std::cout.rdbuf(std::cerr.rdbuf());
        try { (void)covered_sharp_board(warm_board, 37); } catch (...) { std::cout.rdbuf(orig_buf); throw; }
        std::cout.rdbuf(orig_buf);
    }
    std::vector<Job> jobs;
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int a, b;
        if (!(iss >> a >> b)) return 2;
        Job job;
        if (a >= 0) job.extras.emplace_back(6, norm(6 + a));
        if (b >= 0) job.extras.emplace_back(norm(9 - b), 9);
        std::ostringstream tag;
        tag << a << ' ' << b;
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
            results[idx] = w.certify_arrows(jobs[idx].tag, jobs[idx].extras);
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
} // namespace six_shift10_physical
#endif

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--census")
        return six_shift10_census_windows::run_census();
    if (argc == 3 && std::string(argv[1]) == "--windows")
        return six_shift10_census_windows::run_windows(argv[2]);
#ifndef WRAPPED4_SIX_SHIFT10_STANDALONE
    if (argc == 4 && std::string(argv[1]) == "--search")
        return six_shift10_physical::run_search(argv[2], std::stoi(argv[3]));
#endif
    return 2;
}
