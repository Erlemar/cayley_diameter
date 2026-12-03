// Signed physical search for prescribed sets of occupied diagonals of either slope.
#include "twentyone_signed_window_screen.hpp"
#include <numeric>
#include <set>
#include <map>
bool covered_sharp_board(const int *, int);
namespace {
using Board21 = std::array<int, 21>;
using Count = std::uint64_t;
constexpr int n = 21, N = (1 << n) - 1;
int norm(int x) {
    return (x + 3 * n) % n;
}
int rotate_mask(int m, int d) {
    return ((unsigned(m) << d) & N) | (m >> (n - d));
}
struct Sparse {
    const SignedWindowScreen &even;
    const SignedWindowScreen &odd;
    int width = 0, support = 0, shifts = 0;

    Board21 pos{}, sites{};
    Count source = 0, canonical = 0, boards[2]{}, charts[2][2]{}, open[2][2]{};
    bool enough(const Board21 &b, int sign) const {
        int W = 0, joins = 0, seen = 0, cycles = 0;
        for (int i = 0; i < n; ++i) {
            int r = norm(b[i] - i);
            W += std::min(r, n - r);
            joins += norm(b[i] + 1) == b[(i + 1) % n];
        }
        if (W < (sign ? 124 : 135) || W > (sign ? 183 : 179) || n - joins <= (sign ? 11 : 12))
            return true;
        for (int i = 0; i < n; ++i)
            if (!(seen & (1 << i))) {
                int j = i, l = 0;
                do {
                    seen |= 1 << j;
                    j = b[j];
                    ++l;
                } while (j != i);
                cycles += l % 2;
            }
        if (cycles >= 9)
            return true;
        int m = 0;
        for (int i = 0; i < n; ++i)
            if (b[i] == i)
                m |= 1 << i;
        if (pop(m) >= (sign ? 7 : 6))
            return true;
        for (int o = 0; o < n; ++o) {
            int mask = 0;
            for (int j = 0; j < 13; ++j) {
                mask |= 1 << b[(o + j) % n];
                if (j >= 7 && pop(mask & ~rotate_mask(mask, 1)) == 1)
                    return true;
            }
        }
        return false;
    }
    bool sym(const Board21 &b) const {
        for (int a : {3, 7}) {
            bool yes = true;
            for (int i = 0; i < n && yes; ++i)
                yes = norm(b[i] + a) == b[(i + a) % n];
            if (yes)
                return true;
        }
        for (int c = 0; c < n; ++c) {
            bool yes = true;
            for (int i = 0; i < n && yes; ++i)
                yes = norm(b[norm(b[i] - c)] - c) == i;
            if (yes)
                return true;
        }
        return false;
    }
    void actual(const Board21 &q, int sign, int side) {
        if (enough(q, sign))
            return;
        const auto &g = sign ? odd : even;
        if (!g.all(q))
            return;
        Board21 inverse{};
        for (int i = 0; i < n; ++i)
            inverse[q[i]] = i;
        if (!g.all(inverse) || sym(q))
            return;
        ++charts[side][sign];
        if (!covered_sharp_board(q.data(), sign ? 37 : 38)) {
            ++open[side][sign];
            std::cout << "Missing " << width << ' ' << support << ' ' << side << ' ' << sign;
            for (int x : q)
                std::cout << ' ' << x;
            std::cout << std::endl;
        }
    }
    // Conjugating by a common rotation preserves the difference support.
    // All target phases are tested also after negating the destination coordinates.
    void complete(int used) {
        if (used != support)
            return;
        ++source;
        int orbit = 1;
        for (int z = 1; z < n; ++z) {
            bool same = true;
            for (int i = 0; i < n; ++i) {
                int a = norm(pos[(i + z) % n] - z);
                if (a < pos[i])
                    return;
                if (a > pos[i]) {
                    same = false;
                    break;
                }
            }
            if (same) {
                orbit = z;
                break;
            }
            orbit = z + 1;
        }
        ++canonical;
        int seen = 0, sign = 0;
        for (int x : pos) {
            sign ^= pop(seen >> (x + 1)) % 2;
            seen |= 1 << x;
        }
        boards[sign] += orbit * shifts;
        Board21 q{};
        for (int c = 0; c < n; ++c)
            for (int side = 0; side < 2; ++side) {
                for (int i = 0; i < n; ++i)
                    q[i] = norm(c + (side ? -pos[i] : pos[i]));
                actual(q, sign, side);
            }
    }
    void walk(int free, int labels, int choices) {
        if (!labels) {
            complete(choices);
            return;
        }
        int least = n, at = -1, options = 0;
        for (int bits = labels; bits;) {
            int i = next(bits), s = sites[i] & free, c = pop(s);
            if (c < least) {
                least = c;
                options = s;
                at = i;
                if (!c)
                    return;
            }
        }
        for (int bs = options; bs;) {
            int x = next(bs);
            pos[at] = x;
            walk(free ^ (1 << x), labels ^ (1 << at), choices | (1 << norm(x - at)));
        }
    }
    void shape(int mask) {
        support = mask;
        std::set<int> tr;
        for (int j = 0; j < n; ++j) {
            tr.insert(rotate_mask(mask, j));
            sites[j] = rotate_mask(mask, j);
        }
        shifts = tr.size();
        walk(N, N, 0);
        std::cout << "Shape " << width << ' ' << mask << " cyclic " << canonical << " physical "
                  << charts[0][0] << ' ' << charts[0][1] << ' ' << charts[1][0] << ' ' << charts[1][1]
                  << std::endl;
    }
};
} // namespace
int main(int argc, char **argv) {
    if(argc==3 && std::string(argv[2])=="--supports") {
        SignedWindowScreen even(argv[1],38), odd(argv[1],37);
        int mask;
        bool closed=true;
        while(std::cin>>mask) {
            if(mask<1 || mask>N || pop(mask)!=4) return 2;
            Sparse shape{even,odd};
            shape.width=4;
            shape.shape(mask);
            std::cout<<"Support "<<mask<<" raw "<<shape.source<<" canonical "<<shape.canonical
                     <<" even "<<shape.boards[0]<<" odd "<<shape.boards[1]<<" charts";
            for(const auto& row:shape.charts)for(auto x:row)std::cout<<' '<<x;
            std::cout<<" open";
            for(const auto& row:shape.open)for(auto x:row) {
                std::cout<<' '<<x;
                if(x)closed=false;
            }
            std::cout<<std::endl;
        }
        if(!std::cin.eof())return 2;
        return closed?0:1;
    }
    if (argc != 5)
        return 2;
    int w = std::stoi(argv[2]), job = std::stoi(argv[3]), parts = std::stoi(argv[4]);
    if (w < 1 || w > 4 || job < 0 || job >= parts)
        return 2;
    SignedWindowScreen even(argv[1], 38), odd(argv[1], 37);
    Sparse s{even, odd};
    s.width = w;
    int count = 0;
    for (int mask = 1; mask <= N; ++mask)
        if (pop(mask) == w) {
            bool rep = true;
            for (int t = 1; t < n && rep; ++t)
                rep = rotate_mask(mask, t) >= mask;
            if (rep && count++ % parts == job)
                s.shape(mask);
        }
    std::cout << "Sparse " << w << ' ' << job << ' ' << parts << " shapes " << count << " raw "
              << s.source << " canonical " << s.canonical << " boards " << s.boards[0] << ' '
              << s.boards[1] << " charts";
    for (auto &r : s.charts)
        for (auto x : r)
            std::cout << ' ' << x;
    std::cout << " open";
    for (auto &r : s.open)
        for (auto x : r)
            std::cout << ' ' << x;
    std::cout << std::endl;
    for (const auto &r : s.open)
        if (r[0] || r[1])
            return 1;
    return 0;
}
