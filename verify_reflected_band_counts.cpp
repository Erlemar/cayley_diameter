// Count both signs of the permutations whose sums i+P(i) use a given set of residues.
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Count = unsigned __int128;
using Pair = std::array<Count, 2>;

std::string decimal(Count x) {
    if (x < 10)
        return std::to_string(static_cast<unsigned>(x));
    return decimal(x / 10) + char('0' + x % 10);
}

Pair count_sums(int n, unsigned residues) {
    unsigned full = (1u << n) - 1;
    std::vector<unsigned> allowed(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (residues & (1u << ((i + j) % n)))
                allowed[i] |= 1u << j;
    std::vector<Pair> ways(full + 1);
    ways[0][0] = 1;
    for (unsigned used = 0; used < full; ++used) {
        const auto &from = ways[used];
        if (!from[0] && !from[1])
            continue;
        int i = __builtin_popcount(used);
        for (unsigned left = allowed[i] & ~used; left; left &= left - 1) {
            unsigned bit = left & -left;
            int j = __builtin_ctz(bit);
            int sign = __builtin_popcount(used >> (j + 1)) % 2;
            auto &to = ways[used | bit];
            to[sign] += from[0];
            to[1 - sign] += from[1];
        }
    }
    return ways[full];
}

int main(int argc, char **argv) {
    if (argc < 3)
        return 2;
    int n = std::stoi(argv[1]);
    if (n < 3 || n > 21 || n % 2 == 0)
        return 2;
    for (int j = 2; j < argc; ++j) {
        unsigned mask = std::stoul(argv[j]);
        if (mask >= (1u << n))
            return 2;
        auto ways = count_sums(n, mask);
        std::cout << mask << ' ' << decimal(ways[0]) << ' ' << decimal(ways[1]) << '\n';
    }
}
