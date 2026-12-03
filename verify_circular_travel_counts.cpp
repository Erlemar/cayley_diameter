// Coefficients of the permanent of z^(circular distance), on at most 21 sites.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using Wide = unsigned __int128;

std::string decimal(Wide value) {
    std::string digits;
    do {
        digits.push_back(char('0' + value % 10));
        value /= 10;
    } while (value);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    const int n = std::stoi(argv[1]);
    if (n < 2 || n > 21)
        return 2;
    const int count = 1 << n;
    std::vector<uint8_t> low(count), high(count);
    std::vector<size_t> start(count);
    std::vector<uint64_t> previous(1, 1);
    std::vector<Wide> final(n * (n / 2) + 1);
    auto distance = [n](int i, int j) {
        int d = std::abs(i - j);
        return std::min(d, n - d);
    };
    for (int k = 1; k <= n; ++k) {
        size_t size = 0;
        // Store just the degrees between the least and greatest attainable
        // cost for each set of images of the first k ranks.
        for (int s = 1; s < count; ++s) {
            if (__builtin_popcount(unsigned(s)) != k)
                continue;
            int lo = 255, hi = 0;
            for (int bits = s; bits; bits &= bits - 1) {
                int v = __builtin_ctz(unsigned(bits)), before = s ^ (1 << v);
                int d = distance(k - 1, v);
                lo = std::min(lo, low[before] + d);
                hi = std::max(hi, high[before] + d);
            }
            low[s] = lo;
            high[s] = hi;
            start[s] = size;
            size += hi - lo + 1;
        }
        // Each proper cell contains at most 20! permutations.
        std::vector<uint64_t> current(k == n ? 0 : size);
        for (int s = 1; s < count; ++s) {
            if (__builtin_popcount(unsigned(s)) != k)
                continue;
            for (int bits = s; bits; bits &= bits - 1) {
                int v = __builtin_ctz(unsigned(bits)), before = s ^ (1 << v);
                int shift = low[before] + distance(k - 1, v);
                const auto* source = previous.data() + start[before];
                int length = high[before] - low[before] + 1;
                if (k == n) {
                    for (int t = 0; t < length; ++t)
                        final[shift + t] += source[t];
                } else {
                    auto* target = current.data() + start[s] + (shift - low[s]);
                    for (int t = 0; t < length; ++t)
                        target[t] += source[t];
                }
            }
        }
        previous.swap(current);
    }
    for (size_t t = 0; t < final.size(); ++t)
        std::cout << t << ' ' << decimal(final[t]) << '\n';
}
