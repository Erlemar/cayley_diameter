// Compute the maximum, over cyclic token orders, of their least linear inversion count.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

int maximum_inversions(int width) {
    const unsigned subsets = 1u << width;
    std::vector<std::int16_t> height(subsets);
    std::vector<std::int16_t> best(subsets, -1);
    best[0] = 0;
    for (unsigned set = 1; set < subsets; ++set) {
        const int first = __builtin_ctz(set);
        height[set] = height[set & (set - 1)] + width - 1 - 2 * first;
        if (height[set] < 0) continue;
        for (unsigned choices = set; choices; choices &= choices - 1) {
            const int last = __builtin_ctz(choices);
            const int previous = best[set ^ (1u << last)];
            if (previous < 0) continue;
            const int added = __builtin_popcount(set >> (last + 1));
            best[set] = std::max<int>(best[set], previous + added);
        }
    }
    return best.back();
}

int main() {
    const int expected[] = {0, 0, 0, 1, 2, 4, 6, 10, 13, 17, 23, 28, 33,
                            41, 48, 55, 64, 74, 83, 93, 104, 117, 127, 140, 155, 168};
    for (int n = 1; n <= 25; ++n) {
        const int found = maximum_inversions(n);
        if (found != expected[n]) throw std::logic_error("Unexpected subset optimum");
    }
    std::vector<int> word{7, 6, 5, 4, 16, 3, 15, 2, 14, 1, 13, 0, 12, 11, 10, 9, 8};
    int minimum = 136;
    for (int shift = 0; shift < 17; ++shift) {
        int inversions = 0;
        for (int i = 0; i < 17; ++i)
            for (int j = i + 1; j < 17; ++j) inversions += word[i] > word[j];
        minimum = std::min(minimum, inversions);
        std::rotate(word.begin(), word.begin() + 1, word.end());
    }
    if (minimum != 74) throw std::logic_error("Incorrect seventeen-site witness");
    std::cout << "Verified the free-seam extrema through 25 and the 34-site obstruction\n";
}
