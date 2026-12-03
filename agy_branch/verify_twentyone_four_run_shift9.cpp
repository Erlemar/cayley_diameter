// Certify d_4(P) <= 38 for every even 21-site permutation with a 4-run at shift +-9.
// Modes:
//   --census                         Exact signed population census + literal 7!/9! controls
//   --windows <PRIORITY_GRAPH_DIR>   Exact 12-window endpoint survivor matrix + 9! (4,5) control
//   --search  <GRAPH_FILE> <WORKERS> Multi-threaded physical search verifier (reads jobs on stdin)
// Define WRAPPED4_SHIFT9_STANDALONE to build --census and --windows with zero external headers.

#include <algorithm>
#include <array>
#include <atomic>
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

#ifndef WRAPPED4_SHIFT9_STANDALONE
#define WRAPPED4_NINE_LIBRARY
#include "signed-hall-nine.cpp"
#endif

namespace shift9_census_windows {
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
    check_literal_shift(7, 3, 3);
    check_literal_shift(9, 3, 3);
    check_literal_shift(9, 4, 3);
    check_literal_shift(9, 4, 4);
    auto c9 = count_pm_shift_union(21, 4, 9);
    Int128 f17_half = 1, f15_half = 1;
    for (int i = 2; i <= 17; ++i) f17_half *= i;
    for (int i = 2; i <= 15; ++i) f15_half *= i;
    f17_half /= 2;
    f15_half /= 2;
    if (c9.even != Int128(7028766245094491ULL) || c9.odd != Int128(7028766245094531ULL))
        throw std::runtime_error("Unexpected 21-site shift +-9 four-run count");
    std::cout << "Normalized P(0..3)=9..12 even " << dec128(f17_half)
              << " non-extending " << dec128(241 * f15_half) << '\n';
    std::cout << "Union over 21 starts and shifts +-9 even " << dec128(c9.even)
              << " odd " << dec128(c9.odd) << std::endl;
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

struct Enumerator {
    const StandaloneWindowScreen& graph;
    int start, dest, d, width, length, full_ext, half, target_half;
    bool inverse;
    MarkList sources, targets;
    std::array<int, 17> locations{}, actual_site{};
    std::vector<int> expanded;
    Table rows;
    std::uint64_t central_marks = 0;

    Enumerator(const StandaloneWindowScreen& g, int shift, bool reverse)
        : graph(g),
          start(reverse ? shift : 0),
          dest(reverse ? 0 : shift),
          d(shift),
          width(4),
          length(17),
          full_ext((1 << 17) - 1),
          half(reverse ? 9 : 8),
          target_half(reverse ? 8 : 9),
          inverse(reverse),
          sources(reverse ? MarkList{8, 9, 7, 6, 16} : MarkList{7, 8, 9, 10, 0}),
          targets(reverse ? MarkList{7, 8, 9, 10, 0} : MarkList{8, 9, 7, 6, 16}),
          expanded(1 << 17) {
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
        if (depth == 2 && !windows(inverse ? 2 : 1, u)) return;
        if (depth == 3) {
            int inside = inverse ? (u ^ (1 << locations[8])) : (u | (1 << locations[8]));
            if (!windows(inverse ? 1 : 2, inside)) return;
        }
        if (depth == 4) ++central_marks;
        if (depth == 5) {
            int inside = inverse ? (u ^ (1 << locations[8]) ^ (1 << locations[7]))
                                 : (u | (1 << locations[8]) | (1 << locations[9]));
            if (!windows(inverse ? 0 : 3, inside)) return;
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

void check_small_9() {
    const MarkList src{0, 3, 4}, dst{1, 4, 8};
    Table forward, backward;
    std::uint64_t literal = 0;
    std::array<int, 9> p;
    std::iota(p.begin(), p.end(), 0);
    std::array<std::map<std::pair<int, MarkList>, bool>, 2> emitted;
    do {
        std::array<int, 9> inv{};
        for (int i = 0; i < 9; ++i) inv[p[i]] = i;
        bool passes = true;
        for (int side : {0, 1}) {
            const auto& v = side ? inv : p;
            const auto& source = side ? dst : src;
            const auto& target = side ? src : dst;
            int half = side ? 5 : 4, other = side ? 4 : 5;
            int u = 0;
            for (int i = 0; i < half; ++i) u |= 1 << v[i];
            MarkList images{};
            for (int j = 0; j < 3; ++j) images[j] = v[source[j]];
            bool keep = (u + 3 * images[0] + images[1] + side) % 5 != 0;
            passes = passes && keep;
            if (keep && emitted[side].emplace(std::make_pair(u, images), true).second)
                ++(side ? backward : forward)[signature(other, 3, target, u, images, side)][0];
        }
        literal += passes;
    } while (std::next_permutation(p.begin(), p.end()));
    std::uint64_t grouped = 0;
    for (auto const& [key, f] : forward)
        if (auto it = backward.find(key); it != backward.end())
            grouped += f[0] * it->second[0] * completions(key, 9, 4, 5, 3, src, dst);
    if (grouped != literal || literal != 229760ULL)
        throw std::logic_error("Nine-label (4,5) projection control failed");
    std::cout << "Nine-label (4,5) joint control " << literal << " of 362880\n";
}

int run_windows(const std::string& dir) {
    check_small_9();
    StandaloneWindowScreen graph(dir, 38);
    int d = 9;
    Enumerator f(graph, d, false), b(graph, d, true);
    f.run();
    b.run();
    if (f.central_marks != b.central_marks || f.central_marks != 7526995ULL)
        throw std::logic_error("Central mark symmetry or expected count failed");
    Matrix cells{};
    for (auto const& [key, left] : f.rows) {
        auto hit = b.rows.find(key);
        if (hit == b.rows.end()) continue;
        auto ways = completions(key, f.length, f.half, b.half, 5, f.sources, b.sources);
        if (ways % 2) throw std::logic_error("Expected a free sign-reversing transposition");
        for (int i = 0; i < 21; ++i) if (left[i])
            for (int j = 0; j < 21; ++j) cells[i][j] += left[i] * hit->second[j] * (ways / 2);
    }
    std::uint64_t total = 0, nonext = 0;
    for (int i = 0; i < 21; ++i) for (int j = 0; j < 21; ++j) if (cells[i][j]) {
        if (cells[i][j] != cells[j][i]) throw std::logic_error("Reflection-inverse symmetry failed");
        std::cout << "Cell " << d << ' ' << i << ' ' << j << ' ' << cells[i][j] << '\n';
        total += cells[i][j];
        if (i != d && j != d) nonext += cells[i][j];
    }
    if (total != 6071611199248ULL || nonext != 4853925710760ULL)
        throw std::logic_error("Unexpected 12-window survivor totals");
    std::cout << "Displacement " << d << " even window survivors " << total
              << " non-extending " << nonext << std::endl;
    return 0;
}
} // namespace shift9_census_windows

#ifndef WRAPPED4_SHIFT9_STANDALONE
namespace shift9_physical {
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

        // Proved even-board interval bounds at budget 38:
        // (788): every even 5-run; (699): every even 4+4; (809): every even 4+3+3 and 3+3+3;
        // (681), (730), (747): signed run-count and 12-run profile bounds.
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
        seed({5});
        seed({4, 4});
        seed({4, 3, 3});
        seed({3, 3, 3});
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
    }
};

struct Worker {
    const SharedTables& T;
    Placement pos{}, labels{};
    std::array<int, n> arcs{};
    std::vector<int> order;
    int origin = 0;
    std::uint64_t nodes = 0, terminals = 0;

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
        const int even_need[11] = {3, 3, 3, 3, 3, 3, 4, 4, 5, 5, 5};
        int d = distance(rank, pos[rank]);
        int need = even_need[d], length = 1;
        for (int sign : {-1, 1}) for (int j = 1; j < need; ++j) {
            if (pos[norm(rank + sign * j)] != norm(pos[rank] + sign * j)) break;
            if (++length == need) return true;
        }
        return false;
    }

    bool common_interval(int rank, int direction) const {
        int mask = 0;
        for (int j = 0; j < 13; ++j) {
            int site = pos[norm(rank + j * direction)];
            if (site < 0) break;
            mask |= bit(site);
            if (j >= 7 && pc(mask & ~left(mask, 1)) == 1) return true;
        }
        return false;
    }

    bool travel_ok(int free, int root, int paid) const {
        auto a = tails[0][small[free & ~root]], b = tails[1][small[free & root]];
        return paid + a.minimum + b.minimum <= 179 && paid + a.maximum + b.maximum >= 135;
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

    struct Cut {
        int origin = 0;
        bool inverse = false;
        std::uint64_t size = UINT64_MAX;
        std::vector<int> masks;
    };

    Cut choose(int assigned, int used) {
        static const std::array<std::uint64_t, 13> factorial{
            1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600ULL};
        Cut best;
        for (int inverse : {0, 1}) {
            const Placement& p = inverse ? labels : pos;
            int fixed = inverse ? used : assigned, free = full ^ (inverse ? assigned : used);
            for (int o = 0; o < n; ++o) {
                int forced = 0;
                for (int ranks = arcs[o] & fixed; ranks;) forced |= bit(p[next(ranks)]);
                int need = 10 - pc(forced), rem = pc(free) - need;
                if (need < 0 || rem < 0 || need > 12 || rem > 12) continue;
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

    void search(int root, int assigned, int used, int joins, int d, int links, int paid) {
        ++nodes;
        if (joins >= 10 || T.sorted_runs[links] || !travel_ok(full ^ used, root, paid) ||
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
            if (sign != T.cap % 2 || travel < 135 || travel > 179) return;
            ++terminals;
            static std::mutex term_mtx;
            std::lock_guard<std::mutex> lk(term_mtx);
            if (!covered_sharp_board(labels.data(), T.cap)) {
                std::cerr << "OPEN";
                for (int x : labels) std::cerr << ' ' << x;
                std::cerr << std::endl;
                throw std::runtime_error("Unpriced shift-9 four-run terminal");
            }
            return;
        }
        int r = order[d], domain = (arcs[origin] & bit(r)) ? root : full ^ root;
        for (int sites = domain & ~used; sites;) {
            int x = next(sites);
            pos[r] = x; labels[x] = r;
            bool before = pos[norm(r - 1)] == norm(x - 1), after = pos[norm(r + 1)] == norm(x + 1);
            int extended = links | (before ? bit(norm(r - 1)) : 0) | (after ? bit(r) : 0);
            if (!T.sorted_runs[extended] && inv_step(d, x) && fwd_step(d, x) &&
                !known(r) && !common_interval(r, 1) && !common_interval(r, -1))
                search(root, assigned | bit(r), used | bit(x), joins + before + after, d + 1, extended, paid + distance(r, x));
            labels[x] = pos[r] = -1;
        }
    }

    std::string certify_arrows(const std::string& tag, const std::vector<std::pair<int, int>>& extras) {
        pos.fill(-1);
        labels.fill(-1);
        int used = 0, assigned = (1 << 4) - 1;
        for (int i = 0; i < 4; ++i) {
            int site = norm(i + 9);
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
        nodes = terminals = 0;
        Cut best = choose(assigned, used);
        if (best.size) {
            if (best.inverse) { std::swap(labels, pos); std::swap(assigned, used); }
            origin = best.origin;
            schedule(assigned);
            build_inverse_prefixes(assigned);
            build_forward_masks(assigned, used);
            int joins = 0, links = 0;
            for (int bits = assigned; bits;) {
                int r = next(bits);
                if (pos[norm(r + 1)] == norm(pos[r] + 1)) { ++joins; links |= bit(r); }
            }
            build_restrictions(used, assigned);
            bool closed = joins >= 10 || T.sorted_runs[links];
            for (int bits = assigned; bits && !closed;) {
                int r = next(bits);
                closed = known(r) || common_interval(r, 1) || common_interval(r, -1);
            }
            if (!closed) {
                for (int m : best.masks)
                    if (inv_start(m)) search(m, assigned, used, joins, 0, links, total_known);
            }
        }
        std::ostringstream out;
        out << "Cell 38 9 " << tag
            << " raw " << best.size << " masks " << best.masks.size()
            << " visits " << nodes << " terminals " << terminals;
        return out.str();
    }
};

struct Job {
    std::string tag;
    std::vector<std::pair<int, int>> extras;
};

int run_search(const std::string& graph_path, int workers) {
    if (workers < 1) return 2;
    SharedTables tables(38, graph_path);
    std::vector<Job> jobs;
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int a, b;
        if (!(iss >> a >> b)) return 2;
        Job job;
        if (a >= 0) job.extras.emplace_back(4, (4 + a) % 21);
        if (b >= 0) job.extras.emplace_back((8 - b + 21) % 21, 8);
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
} // namespace shift9_physical
#endif

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--census")
        return shift9_census_windows::run_census();
    if (argc == 3 && std::string(argv[1]) == "--windows")
        return shift9_census_windows::run_windows(argv[2]);
#ifndef WRAPPED4_SHIFT9_STANDALONE
    if (argc == 4 && std::string(argv[1]) == "--search")
        return shift9_physical::run_search(argv[2], std::stoi(argv[3]));
#endif
    return 2;
}
