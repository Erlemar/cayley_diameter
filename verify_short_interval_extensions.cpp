// Certify shorter interval bounds at 21 sites from (504) and (515).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace short_intervals {
constexpr int n = 21, size = 1 << n, full = size - 1;
using Prices = std::array<std::vector<std::uint8_t>, 2>;

int population(int mask) { return __builtin_popcount(unsigned(mask)); }
int index_of(int bit) { return __builtin_ctz(unsigned(bit)); }
int rotate_right(int mask, int s) {
    return (mask >> s) | ((mask & ((1 << s) - 1)) << (n - s));
}
int one_left(int mask) { return ((mask << 1) & full) | (mask >> (n - 1)); }
int two_left(int mask) { return ((mask << 2) & full) | (mask >> (n - 2)); }
Prices unrestricted() {
    return {std::vector<std::uint8_t>(size, 40), std::vector<std::uint8_t>(size, 41)};
}

// A site turn also reverses the parity of the remaining labeled sort.
void propagate(Prices& price, int width) {
    std::array<std::vector<int>, 42> pending;
    for (int m = 0; m < size; ++m) if (population(m) == width) {
        for (int p : {0, 1}) if (price[p][m] < 40 + p)
            pending[price[p][m]].push_back(m + p * size);
    }
    for (int d = 0; d < 40; ++d) for (int state : pending[d]) {
        int m = state & full, p = state >> n;
        if (price[p][m] != d) continue;
        for (int i = 0; i < n; ++i) {
            int line = rotate_right(m, i), w = line & 15;
            for (int v : {(w >> 1) | ((w & 1) << 3), ((w << 1) & 15) | (w >> 3)}) {
                int next = rotate_right(line ^ w ^ v, (n - i) % n);
                if (d + 1 < price[1 - p][next]) {
                    price[1 - p][next] = d + 1;
                    pending[d + 1].push_back(next + (1 - p) * size);
                }
            }
        }
    }
}

Prices known_prices(int width) {
    Prices price = unrestricted();
    int arc = (1 << width) - 1;
    for (int m = 0; m < size; ++m) if (population(m) == width) {
        int misplaced = population(m & ~arc);
        if (misplaced <= 2) for (int p : {0, 1})
            price[p][m] = misplaced <= 1 ? 34 + p : 38 - p;
    }
    for (int j = 0; j < n; ++j) {
        int s = std::min(j, n - j), m = rotate_right(arc, j);
        int even = s <= 3 ? 34 : s <= 8 ? 36 : 38;
        int odd = s <= 6 ? 35 : 37;
        price[0][m] = std::min<int>(price[0][m], even);
        price[1][m] = std::min<int>(price[1][m], odd);
    }
    propagate(price, width);
    return price;
}

// Extend [0,k) by known labels on both sides. Check whether any assignment
// of four distinct exterior sites avoids all five larger-window certificates.
bool escapes(int m, int cap, const std::vector<std::uint8_t>& next,
             const std::vector<std::uint8_t>& second) {
    const int outside = full ^ m;
    int left = 0, right = 0;
    for (int sites = outside; sites; sites &= sites - 1) {
        int a = sites & -sites;
        if (next[one_left(m | a)] > cap) left |= a;
        if (next[m | a] > cap) right |= a;
    }
    if (!left || !right || population(left | right) < 2) return false;
    std::array<int, n> before{}, after{};
    for (int first = left; first; first &= first - 1) {
        int a = first & -first;
        for (int more = outside ^ a; more; more &= more - 1) {
            int b = more & -more;
            if (second[two_left(m | a | b)] > cap) before[index_of(a)] |= b;
        }
    }
    for (int first = right; first; first &= first - 1) {
        int b = first & -first;
        for (int more = outside ^ b; more; more &= more - 1) {
            int a = more & -more;
            if (second[m | a | b] > cap) after[index_of(b)] |= a;
        }
    }
    for (int l = left; l; l &= l - 1) {
        int a = l & -l;
        for (int r = right & ~a; r; r &= r - 1) {
            int b = r & -r;
            if (second[one_left(m | a | b)] <= cap) continue;
            int ll = before[index_of(a)] & ~b, rr = after[index_of(b)] & ~a;
            if (ll && rr && population(ll | rr) >= 2) return true;
        }
    }
    return false;
}

// (504), (515), (550), (551) and (559), before using a four-crossing refinement.
Prices crossing_seeds(int width) {
    auto price = known_prices(width);
    int arc = (1 << width) - 1;
    for (int m = 0; m < size; ++m) if (population(m) == width) {
        int r = population(m & ~arc);
        if (r == 2) {
            price[0][m] = std::min<int>(price[0][m], width == 9 ? 36 : 34);
            price[1][m] = std::min<int>(price[1][m], 35);
        }
        if (r == 3) {
            int c = width == 9 ? 37 : 36;
            for (int p : {0,1}) price[p][m] = std::min<int>(price[p][m], c-((c-p)&1));
        }
        if (r == 4) {
            price[0][m] = std::min<int>(price[0][m], 38);
            price[1][m] = std::min<int>(price[1][m], width == 9 ? 39 : 37);
        }
        if (r == 5 && width == 10) price[1][m] = std::min<int>(price[1][m], 39);
    }
    return price;
}

// Add the separately certified four-crossing prices (562), then alternate
// the physical one-turn and distinct-endpoint extension implications.
std::array<Prices,2> after_four_crossings(bool include_later=false) {
    std::array<Prices,2> prices{crossing_seeds(9), crossing_seeds(10)};
    for (int k : {9,10}) {
        auto& p = prices[k-9];
        int arc = (1 << k)-1;
        for (int m = 0; m < size; ++m) if (population(m)==k) {
            int r = population(m&~arc);
            if (r==4) {
                p[1][m] = std::min<int>(p[1][m],37);
                if (k==10) p[0][m] = std::min<int>(p[0][m],36);
            }
            if (include_later && r==3) p[1][m] = std::min<int>(p[1][m],35);
            if (include_later && r==5) {
                p[1][m] = std::min<int>(p[1][m],39);
                if (k==10) p[0][m] = std::min<int>(p[0][m],38);
            }
        }
        propagate(p,k);
    }
    auto complement = [](const Prices& other, int width) {
        auto result = unrestricted();
        for (int m = 0; m < size; ++m) if (population(m)==width)
            for (int p : {0,1}) result[p][m] = other[p][rotate_right(full^m,width)];
        return result;
    };
    auto extend = [](Prices& old, int w, const Prices& next, const Prices& further) {
        bool changed = false;
        for (int m = 0; m < size; ++m) if (population(m)==w) for (int p : {0,1}) {
            for (int c=34+p; c<old[p][m]; c+=2) if (!escapes(m,c,next[p],further[p])) {
                old[p][m] = c; changed = true; break;
            }
        }
        if (changed) propagate(old,w);
        return changed;
    };
    for (;;) {
        auto eleven = complement(prices[1],11);
        bool nine = extend(prices[0],9,prices[1],eleven);
        auto twelve = complement(prices[0],12);
        bool ten = extend(prices[1],10,eleven,twelve);
        if (!nine && !ten) return prices;
    }
}

void verify(bool sharp_eight=false) {
    // Entries are cumulative counts at even budgets 34,36,38, then odd 35,37,39.
    std::array<std::array<int, 6>, 4> expected{{
        {{0, 0, 0, 0, 0, 0}}, {{0, 0, 17, 0, 0, 168}},
        {{0, 15, 810, 0, 150, 3068}}, {{17, 763, 8540, 146, 2873, 20896}}
    }};
    if (sharp_eight) {
        expected[2]={0,15,810,0,150,3076};
        expected[3]={17,763,8624,146,2881,21383};
    }
    std::array<Prices, 11> price;
    price[9] = known_prices(9);
    price[10] = known_prices(10);
    for (int k = 8; k >= 5; --k) {
        price[k] = unrestricted();
        for (int m = 0; m < size; ++m) if (population(m) == k)
            for (int p : {0, 1}) for (int c = 34 + p; c < 40 + p; c += 2)
                if (!escapes(m, c, price[k + 1][p], price[k + 2][p])) {
                    price[k][p][m] = c;
                    break;
                }
        if (sharp_eight && k==8) for (int s=0; s<n; ++s) {
            int m=rotate_right(255,s);
            price[k][0][m]=std::min<int>(price[k][0][m],38);
            price[k][1][m]=std::min<int>(price[k][1][m],37);
        }
        propagate(price[k], k);
        std::array<int, 6> counts{};
        for (int m = 0; m < size; ++m) if (population(m) == k)
            for (int p : {0, 1}) for (int j = 0; j < 3; ++j)
                counts[3 * p + j] += price[k][p][m] <= 34 + p + 2 * j;
        if (counts != expected[k - 5]) throw std::runtime_error("Unexpected price census");
        std::cout << "Width " << k << " (even/odd by offset)";
        int arc = (1 << k) - 1;
        for (int s = 0; s <= n / 2; ++s) {
            int m = rotate_right(arc, s), mirror = rotate_right(arc, (n - s) % n);
            for (int p : {0, 1}) if (price[k][p][m] != price[k][p][mirror])
                throw std::runtime_error("Reflected offset disagrees");
            std::cout << ' ' << int(price[k][0][m]) << '/' << int(price[k][1][m]);
        }
        std::cout << "\nMask counts";
        for (int total : counts) std::cout << ' ' << total;
        std::cout << '\n';
    }
}
}

#ifndef WRAPPED4_SHORT_INTERVAL_LIBRARY
int main(int argc,char** argv) {
    if (argc>2 || (argc==2 && std::string(argv[1])!="sharp-eight"))
        throw std::runtime_error("Optional argument is sharp-eight");
    short_intervals::verify(argc==2);
}
#endif
