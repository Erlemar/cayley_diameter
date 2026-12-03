#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using U = std::uint64_t;
struct MRow {
    int id, finish, to[2], e[2];
};
struct Fast {
    int target, cost;
};
struct Census {
    int z, partition, parts;
    U reps = 0, priced = 0, open = 0, visited = 0, closed = 0;
    int gap[28]{}, offset[27]{};
    std::vector<std::array<int, 6>> trans;
    std::array<std::vector<MRow>, 3> mach;
    std::array<std::vector<std::array<Fast, 256>>, 3> fast;
    // Twenty-one is the maximum forbidden factor length. Reading the initial
    // twenty-two bits again checks all factors that cross the distinguished cut.
    int firstBits = 22;
    // All three published classes have a multiple of three positives, K = m+8,
    // and a forbidden run of six ones. Each positive origin advances the
    // inversion residue by two. A free cut can fail at most t positive starts.
    int positives = 27, negatives = 35, n = 62, missing = 4;
    std::array<int,3> thresholds{30,32,28};
    void population(int size) {
        if (size == 50) {
            positives = 21; negatives = 29; missing = 2;
            thresholds = {24,26,28};
        } else if (size == 56) {
            positives = 24; negatives = 32; missing = 3;
            thresholds = {30,26,28};
        } else if (size != 62) {
            throw std::runtime_error("Unrecognized source census");
        }
        n = size;
    }
    bool rooted = false;
    U weighted = 0;
    void read(std::string path) {
        std::ifstream f(path);
        int n;
        f >> n;
        std::vector<std::array<int, 2>> ac(n);
        for (auto &x : ac)
            f >> x[0] >> x[1];
        trans.resize(n);
        for (int s = 0; s < n; ++s) {
            int st = ac[s][0];
            for (int x = 0; x < 6; ++x) {
                trans[s][x] = st;
                if (st >= 0)
                    st = ac[st][1];
            }
        }
        for (int m = 0; m < 3; ++m) {
            int k;
            f >> k;
            mach[m].resize(k);
            fast[m].resize(k);
            for (auto &row : mach[m])
                f >> row.id >> row.finish >> row.to[0] >> row.e[0] >> row.to[1] >> row.e[1];
            for (int i = 0; i < k; ++i)
                for (int bits = 0; bits < 256; ++bits) {
                    int st = i, ex = 0;
                    for (int j = 7; j >= 0; --j) {
                        int c = bits >> j & 1;
                        auto &r = mach[m][st];
                        ex += r.e[c];
                        st = r.to[c];
                    }
                    fast[m][i][bits] = {st, ex};
                }
        }
        if (!f)
            throw std::runtime_error("Transitions");
    }
    static U mask(int n) { return n == 0 ? 0 : (U(1) << n) - 1; }
    static int generic(int a, int b, int r) {
        constexpr int C[] = {11, 13, 12}, D[] = {36, 38, 37, 38, 40, 39, 37, 39, 38};
        int e = std::min({a + C[a % 3], b + C[b % 3], (a + b + D[3 * (a % 3) + b % 3]) / 3});
        return e - (e - 2 * r + 6) % 6;
    }
    // Evaluate eight deterministic transitions per lookup. The start and finish
    // have the same meaning as in the certified one-letter automaton.
    bool machineWorks(U w, int length, int need) const {
        for (int m : {2, 0, 1}) {
            int st = 0, E = 0, n = length;
            while (n >= 8) {
                n -= 8;
                auto step = fast[m][st][w >> n & 255];
                st = step.target;
                E += step.cost;
                if (E >= need)
                    break;
            }
            if (E >= need)
                continue;
            for (int j = n - 1; j >= 0; --j) {
                auto &row = mach[m][st];
                int c = w >> j & 1;
                E += row.e[c];
                st = row.to[c];
            }
            if (E + mach[m][st].finish < need)
                return true;
        }
        return false;
    }
    // The first and last bits at this proposed free cut are already sorted.
    // Price both reading directions, and then the word after exact triple sweeps.
    bool good(U w, U inv, int at, int r) const {
        const int need = thresholds[r];
        U x = ((w << at) & mask(n)) | (w >> (n - at));
        int s = (n - at) % n;
        U y = ((inv << s) & mask(n)) | (inv >> (n - s));
        int lead = __builtin_clzll(x) - (64 - n), tail = __builtin_ctzll(~x);
        if (lead <= 0 || tail <= 0)
            throw std::runtime_error("Trim");
        if (generic(negatives - tail, positives - lead, r) < need)
            return true;
        int len = n - lead - tail;
        x = (x >> tail) & mask(len);
        y = (y >> lead) & mask(len);
        if (machineWorks(x, len, need) || machineWorks(y, len, need))
            return true;
        U red = 0;
        int m = 0;
        for (int i = len - 1; i >= 0; --i) {
            int b = x >> i & 1;
            red = (red << 1) | b;
            ++m;
            if (m >= 3 && ((red & 7) == 0 || (red & 7) == 7)) {
                red >>= 3;
                m -= 3;
            }
        }
        if (!red || red == mask(m))
            return true;
        int l = __builtin_clzll(red) - (64 - m), t = __builtin_ctzll(~red);
        if (l + t >= m)
            return true;
        m -= l + t;
        red = (red >> t) & mask(m);
        int a = __builtin_popcountll(red);
        if (generic(a, m - a, r) < need || machineWorks(red, m, need))
            return true;
        U ry = 0;
        for (int i = 0; i < m; ++i)
            ry = (ry << 1) | (1 - (red >> i & 1));
        return machineWorks(ry, m, need);
    }
    void leaf(int ac, bool zz, bool big) {
        if ((gap[positives] == 0 && gap[1] == 0 || zz) && big)
            return;
        ++reps;
        int len = 0;
        for (int i = 1; i <= positives && len < firstBits; ++i) {
            ac = trans[ac][gap[i]];
            if (ac < 0) {
                ++closed;
                return;
            }
            len += 1 + gap[i];
        }
        if (rooted) {
            weighted += z ? 1 : gap[1] - 1;
            return;
        }
        U w = 0;
        int r = 0, at = 0;
        for (int j = 0; j < positives; ++j) {
            int k = gap[j + 1];
            offset[j] = at;
            at += k + 1;
            w = (w << (1 + k)) | mask(k);
            r += k * (positives - 1 - j);
        }
        U inv = 0;
        for (int i = 0; i < n; ++i)
            inv = (inv << 1) | (1 - (w >> i & 1));
        int hits = z;
        for (int want : {1, 0, 2})
            for (int j = 0; j < positives; ++j)
                if ((r + 2 * j) % 3 == want && gap[(j + positives - 1) % positives + 1] > 0) {
                    if (good(w, inv, offset[j], want) && ++hits > missing) {
                        ++priced;
                        return;
                    }
                }
        ++open;
        if (open <= 50) {
            std::cout << "Open";
            for (int i = 1; i <= positives; ++i)
                std::cout << ' ' << gap[i];
            std::cout << std::endl;
        }
    }
    // Generate lexicographically least rotations of gap words of length 27.
    // Pruning a prefix preserves the order bounds of the necklace recurrence.
    void next(int i, int per, int remaining, int zeros, int ac, bool zz, bool big) {
        ++visited;
        if (i == positives + 1) {
            if (!remaining && !zeros && positives % per == 0)
                leaf(ac, zz, big);
            return;
        }
        int left = positives - i;
        int base = gap[i - per];
        for (int k = base; k <= 5; ++k) {
            int zleft = zeros - (k == 0), rest = remaining - k;
            if (zleft < 0 || zleft > left || rest < left - zleft || rest > 5 * (left - zleft))
                continue;
            bool two = zz || (i > 1 && k == 0 && gap[i - 1] == 0), large = big || k >= 3;
            if (two && large)
                continue;
            int state = trans[ac][k];
            if (state < 0)
                continue;
            if (i == 4 && ((gap[1] * 216 + gap[2] * 36 + gap[3] * 6 + k) % parts) != partition)
                continue;
            gap[i] = k;
            next(i + 1, k == base ? per : i, rest, zleft, state, two, large);
        }
    }
    // Independently count the cyclic survivors with an indicated 00, or an
    // indicated 11 when the zeros are isolated. There is no necklace generation
    // or period test in this recursion. For z=0 the initial gap contributes
    // one indicated 11 for each one beyond its first one.
    void countRooted(int i, int remaining, int zeros, int ac, bool twoZeros, bool longGap) {
        ++visited;
        if (i == positives + 1) {
            if (!remaining && !zeros)
                leaf(ac, twoZeros, longGap);
            return;
        }
        int left = positives - i;
        for (int k = 0; k <= 5; ++k) {
            if (i == 1 && (z ? k != 0 : k < 2))
                continue;
            int zleft = zeros - (k == 0), rest = remaining - k;
            if (zleft < 0 || zleft > left || rest < left - zleft || rest > 5 * (left - zleft))
                continue;
            bool two = twoZeros || (i > 1 && k == 0 && gap[i - 1] == 0), large = longGap || k >= 3;
            if (two && large)
                continue;
            int state = trans[ac][k];
            if (state < 0)
                continue;
            if (i == 4 && ((gap[1] * 216 + gap[2] * 36 + gap[3] * 6 + k) % parts) != partition)
                continue;
            gap[i] = k;
            countRooted(i + 1, rest, zleft, state, two, large);
        }
    }
    void control() {
        int x;
        while (std::cin >> x) {
            gap[1] = x;
            for (int i = 2; i <= positives; ++i)
                std::cin >> gap[i];
            U w = 0;
            int r = 0, at = 0;
            for (int i = 0; i < positives; ++i) {
                int k = gap[i + 1];
                if (k < 0 || k > 12)
                    throw std::runtime_error("Control gap");
                offset[i] = at;
                at += k + 1;
                w = (w << (1 + k)) | mask(k);
                r += k * (positives - 1 - i);
            }
            if (at != n)
                throw std::runtime_error("Control size");
            U inv = 0;
            for (int i = 0; i < n; ++i)
                inv = (inv << 1) | (1 - (w >> i & 1));
            for (int i = 0; i < positives; ++i) {
                int rr = (r + 2 * i) % 3;
                std::cout << (gap[(i + positives - 1) % positives + 1] == 0 ? -1 : int(good(w, inv, offset[i], rr)))
                          << ' ';
            }
            std::cout << '\n';
        }
    }
    void run() {
        gap[0] = z ? 0 : 1;
        next(1, 1, negatives, z, 0, false, false);
    }
};
int main(int argc, char **argv) {
    if (argc < 3)
        return 2;
    Census c{};
    int arg = 2;
    if (std::string(argv[arg]) == "--population") {
        if (argc < 5) return 2;
        c.population(std::stoi(argv[arg+1]));
        arg += 2;
    }
    c.read(argv[1]);
    std::string mode = argv[arg];
    if (mode == "--control") {
        if (argc != arg+1) return 2;
        c.control();
        return 0;
    }
    c.rooted = mode == "--rooted";
    if (c.rooted) ++arg;
    if (argc != arg + 1 && argc != arg + 3)
        return 2;
    c.z = std::stoi(argv[arg]);
    c.parts = argc == arg + 3 ? std::stoi(argv[arg + 2]) : 1;
    c.partition = argc == arg + 3 ? std::stoi(argv[arg + 1]) : 0;
    if (c.z < 0 || c.z > c.missing || c.partition < 0 || c.partition >= c.parts)
        return 2;
    if (c.rooted) {
        c.countRooted(1, c.negatives, c.z, 0, false, false);
        std::cout << "Rooted " << c.z << ' ' << c.partition << ' ' << c.parts << ' ' << c.weighted
                  << std::endl;
        return 0;
    }
    c.run();
    std::cout << "Final " << c.z << ' ' << c.partition << ' ' << c.parts << ' ' << c.visited << ' '
              << c.reps << ' ' << c.closed << ' ' << c.priced << ' ' << c.open << std::endl;
}
