// Restore permutations in a fixed band about a reflection under the signed physical windows.
#include "twentyone_signed_window_screen.hpp"
#include <fstream>
#include <numeric>
namespace reflectband {
constexpr int N = 21, F = (1 << N) - 1, A = (1 << 10) - 1, B = (F ^ A) ^ (1 << 10) ^ (1 << 20);
using Board = std::array<int, 21>;
int count(int x) { return __builtin_popcount(unsigned(x)); }
int take(int &m) {
    int j = __builtin_ctz(unsigned(m));
    m &= m - 1;
    return j;
}
int circ(int x) {
    x = (x + N) % N;
    return std::min(x, N - x);
}
struct Test {
    int o, known;
    bool a, b, marks;
};
struct Job {
    int cap, s, axis, lo, hi;
    SignedWindowScreen screen;
    Board p{}, allow{};
    std::array<std::vector<Test>, 18> tests;
    std::array<int, 8> red{1, 8, 2, 7, 3, 6, 4, 5};
    std::array<int, 9> blue{11, 19, 12, 18, 13, 17, 14, 16, 15};
    std::array<int, 17> todo{};
    std::array<std::array<int, 21>, 21> travel{};
    std::vector<short> rc, bc;
    std::ofstream residual;
    long long masks = 0, marked = 0, roots = 0, visited = 0, completed = 0, final = 0;
    Job(const char *graph, int c, int k, int b, const char *dest)
        : cap(c), s(k), axis(b), lo(c == 37 ? 124 : 135), hi(c == 37 ? 183 : 179), screen(graph, c),
          residual(dest) {
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                if (circ((i + j - axis + N) % N) <= s)
                    allow[i] |= 1 << j;
                travel[i][j] = circ(i - j);
            }
        for (int i = 0; i < 8; i++) {
            todo[2 * i] = red[i];
            todo[2 * i + 1] = blue[i];
        }
        todo[16] = blue[8];
        rc = maximum(red);
        bc = maximum(blue);
        int known = 1 | 1 << 9 | 1 << 10 | 1 << 20;
        std::array<bool, 21> maskdone{}, markdone{};
        for (int depth = 0; depth <= 17; depth++) {
            for (int o = 0; o < N; o++) {
                int ranks = 0;
                for (int j = 0; j < 10; j++)
                    ranks |= 1 << ((o + j) % N);
                int ra = A & ~known, rb = B & ~known;
                if ((ra & ranks) && (ra & ~ranks))
                    continue;
                if ((rb & ranks) && (rb & ~ranks))
                    continue;
                int ends =
                    (1 << o) | (1 << ((o + 9) % N)) | (1 << ((o + 10) % N)) | (1 << ((o + 20) % N));
                bool full = !(ends & ~known);
                if ((!maskdone[o] || (full && !markdone[o])) && (depth || o))
                    tests[depth].push_back(
                        {o, ranks & known, bool(ra & ranks), bool(rb & ranks), full});
                maskdone[o] = true;
                markdone[o] = full;
            }
            if (depth < 17)
                known |= 1 << todo[depth];
        }
        if (!residual)
            throw std::runtime_error("Cannot open output");
    }
    template <std::size_t L> std::vector<short> maximum(const std::array<int, L> &seq) {
        std::vector<short> x(F + 1, -1000);
        x[0] = 0;
        for (int m = 1; m <= F; m++) {
            int size = count(m);
            if (size > int(L))
                continue;
            int r = seq[L - size];
            for (int t = m & allow[r]; t;) {
                int j = take(t), prev = x[m ^ (1 << j)];
                if (prev < 0)
                    continue;
                x[m] = std::max<int>(x[m], prev + travel[r][j]);
            }
        }
        return x;
    }
    void dfs(int depth, int a, int b, int cost) {
        ++visited;
        if (rc[a] < 0 || bc[b] < 0 || cost + rc[a] + bc[b] < lo || cost > hi)
            return;
        for (auto test : tests[depth]) {
            int m = (test.a ? a : 0) | (test.b ? b : 0);
            for (int set = test.known; set;) {
                int j = take(set);
                m |= 1 << p[j];
            }
            int o = test.o;
            if (test.marks) {
                if (!screen.pass(o, m, p[o], p[(o + 9) % N], p[(o + 10) % N], p[(o + 20) % N]))
                    return;
            } else if (screen.id[screen.g.relative(m, o)] < 0)
                return;
        }
        if (depth == 17) {
            ++completed;
            Board inv{};
            int sign = 0, seen = 0;
            for (int i = 0; i < N; i++) {
                int v = p[i];
                inv[v] = i;
                sign ^= count(seen >> (v + 1)) & 1;
                seen |= 1 << v;
            }
            if (sign != (cap & 1) || !screen.all(inv))
                return;
            ++final;
            for (int i = 0; i < N; i++)
                residual << p[i] << (i == 20 ? '\n' : ' ');
            return;
        }
        int r = todo[depth], &m = r < 10 ? a : b;
        for (int t = m & allow[r]; t;) {
            int j = take(t);
            p[r] = j;
            m ^= 1 << j;
            dfs(depth + 1, a, b, cost + travel[r][j]);
            m ^= 1 << j;
        }
    }
    void run() {
        for (const auto &v : screen.g.nodes) {
            int m = v.mask, co = F ^ m;
            // A mark names one site in each of the two ends of the ten-rank interval and of its
            // complement.
            bool live = false;
            for (int X = m & allow[0]; X;) {
                int x = take(X);
                for (int Y = m & allow[9] & ~(1 << x); Y;) {
                    int y = take(Y), ma = m ^ (1 << x) ^ (1 << y);
                    if (rc[ma] < 0)
                        continue;
                    for (int Z = co & allow[10]; Z;) {
                        int z = take(Z);
                        for (int T = co & allow[20] & ~(1 << z); T;) {
                            int t = take(T), mb = co ^ (1 << z) ^ (1 << t);
                            if (bc[mb] < 0 || !screen.pass(0, m, x, y, z, t))
                                continue;
                            live = true;
                            ++marked;
                            int paid = travel[0][x] + travel[9][y] + travel[10][z] + travel[20][t];
                            if (paid + rc[ma] + bc[mb] < lo)
                                continue;
                            ++roots;
                            p[0] = x;
                            p[9] = y;
                            p[10] = z;
                            p[20] = t;
                            dfs(0, ma, mb, paid);
                        }
                    }
                }
            }
            masks += live;
        }
        std::cout << "Band " << cap << ' ' << s << ' ' << axis << " masks " << masks << " marked "
                  << marked << " roots " << roots << " visits " << visited << " complete "
                  << completed << " terminals " << final << std::endl;
    }
};
} // namespace reflectband
int main(int argc, char **argv) {
    if (argc != 6)
        return 2;
    int cap = std::stoi(argv[2]), width = std::stoi(argv[3]), axis = std::stoi(argv[4]);
    if ((cap != 37 && cap != 38) || width < 0 || width > 10 || axis < 0 || axis >= 21)
        return 2;
    reflectband::Job job(argv[1], cap, width, axis, argv[5]);
    job.run();
}
