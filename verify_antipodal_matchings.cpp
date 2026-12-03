// Breadth-first distances from the antipodal matching under circular four-turns.
// Compile with clang++ -O3 -std=c++17 and pass the number of chords, 3 to 10.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

using Code = unsigned __int128;
using Matching = std::array<unsigned char, 20>;

struct CodeHash {
    std::size_t operator()(Code code) const {
        std::uint64_t x = std::uint64_t(code) ^ (std::uint64_t(code >> 64) * 0x9e3779b97f4a7c15ULL);
        x ^= x >> 29;
        x *= 0xbf58476d1ce4e5b9ULL;
        return x ^ (x >> 31);
    }
};

// Store the clockwise distance to the mate in a five-bit digit at each site.
// Both orientations and all rotations of these digits describe one orbit.
struct DihedralEncoding {
    int n, top;
    Code mask;
    explicit DihedralEncoding(int size)
        : n(size), top(5*(n-1)), mask((Code(1) << (5*n))-1) {}

    Code canonical(const Matching& mate) const {
        Code direct = 0, reverse = 0;
        for (int i = 0; i < n; ++i) {
            int j = n-1-i;
            int f = mate[i]-i, r = j-mate[j];
            direct = (direct << 5) | (f < 0 ? f+n : f);
            reverse = (reverse << 5) | (r < 0 ? r+n : r);
        }
        Code best = std::min(direct,reverse);
        for (int i = 1; i < n; ++i) {
            direct = ((direct << 5) & mask) | (direct >> top);
            reverse = ((reverse << 5) & mask) | (reverse >> top);
            best = std::min(best,std::min(direct,reverse));
        }
        return best;
    }

    Matching decode(Code code) const {
        Matching result{};
        for (int j = n-1; j >= 0; --j) {
            int dest = j+int(code & 31);
            result[j] = dest >= n ? dest-n : dest;
            code >>= 5;
        }
        return result;
    }

    int orbit_size(const Matching& mate) const {
        int stabilizer = 0;
        for (int s = 0; s < n; ++s) {
            bool direct = true, reverse = true;
            for (int i = 0; i < n && (direct || reverse); ++i) {
                direct = direct && mate[(i+s)%n] == (mate[i]+s)%n;
                reverse = reverse && mate[(s+n-i)%n] == (s+n-mate[i])%n;
            }
            stabilizer += direct+reverse;
        }
        return 2*n/stabilizer;
    }
};

int main(int argc, char** argv) {
    int k = argc == 2 ? std::atoi(argv[1]) : 0;
    if (k < 3 || k > 10) {
        std::fprintf(stderr,"Usage: %s chords (3 to 10)\n",argv[0]);
        return 2;
    }
    int n = 2*k;
    DihedralEncoding codes(n);
    Matching root{};
    for (int i = 0; i < n; ++i) root[i] = (i+k)%n;
    std::vector<Matching> moves;
    for (int i = 0; i < n; ++i) {
        for (int dir : {1,3}) {
            Matching move;
            std::iota(move.begin(),move.end(),0);
            for (int j = 0; j < 4; ++j) move[(i+j)%n] = (i+(j+dir)%4)%n;
            moves.push_back(move);
        }
    }
    Code first = codes.canonical(root);
    std::unordered_set<Code,CodeHash> seen{first};
    std::vector<Code> current{first}, next;
    long long cardinality = 0, catalan = 0;
    for (int d = 0; !current.empty(); ++d) {
        next.clear();
        long long total = 0, noncrossing = 0;
        int min_crossings = k*k, max_crossings = 0;
        for (Code code : current) {
            Matching mate = codes.decode(code);
            int crossings = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = i+1; j < mate[i]; ++j) crossings += mate[j] > mate[i];
            }
            int count = codes.orbit_size(mate);
            total += count;
            if (!crossings) noncrossing += count;
            min_crossings = std::min(min_crossings,crossings);
            max_crossings = std::max(max_crossings,crossings);
            for (const auto& move : moves) {
                Matching target{};
                for (int i = 0; i < n; ++i) target[move[i]] = move[mate[i]];
                Code to = codes.canonical(target);
                if (seen.insert(to).second) next.push_back(to);
            }
        }
        cardinality += total;
        catalan += noncrossing;
        std::printf("%d %zu %lld %lld %d %d\n",
                    d,current.size(),total,noncrossing,min_crossings,max_crossings);
        std::fflush(stdout);
        current.swap(next);
    }
    long long expected_total = 1, expected_catalan = 1;
    for (int i = 1; i <= k; ++i) {
        expected_total *= 2*i-1;
        expected_catalan = expected_catalan*(4*i-2)/(i+1);
    }
    if (cardinality != expected_total || catalan != expected_catalan)
        throw std::runtime_error("Orbit census failed");
    std::printf("Totals %lld %lld\n",cardinality,catalan);
}
