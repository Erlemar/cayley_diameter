// Seven triples of sites with the same residue modulo seven, in any internal order.
#include "twentyone_signed_window_screen.hpp"
#include <numeric>
#include <set>
bool covered_sharp_board(const int *, int);
namespace {
using Board21 = std::array<int, 21>;
using Seven = std::array<int, 7>;
using Count = std::uint64_t;
int dist21(int x) {
    x = std::abs(x);
    return std::min(x, 21 - x);
}
std::set<Seven> symmetries(const Seven &y) {
    Seven inverse{};
    for (int j = 0; j < 7; ++j)
        inverse[y[j]] = j;
    std::set<Seven> orbit;
    for (const auto &w : {y, inverse})
        for (int a = 0; a < 7; ++a)
            for (int d : {-1, 1}) {
                Seven row{};
                for (int j = 0; j < 7; ++j)
                    row[(a + d * j + 7) % 7] = (a + d * w[j] + 7) % 7;
                orbit.insert(row);
            }
    return orbit;
}
struct ResidueSearch {
    const SignedWindowScreen &odd;
    const SignedWindowScreen &even;
    Seven y{};
    Board21 board{}, inverse{};
    std::array<std::array<std::array<int, 3>, 6>, 7> sites{};
    int travel[7][6]{};
    Count boards[2]{}, representatives[2]{}, in_band[2]{}, windows[2]{}, tests[2]{}, open[2]{};
    int multiplicity = 0, coarse_count = 0;
    bool common() const {
        for (int o = 0; o < 21; ++o) {
            int mask = 0;
            for (int k = 0; k < 13; ++k) {
                mask |= 1 << board[(o + k) % 21];
                if (k >= 7 && pop(mask & ~((mask >> 1) | ((mask & 1) << 20))) == 1)
                    return true;
            }
        }
        return false;
    }
    bool many_odd_cycles() const {
        int seen = 0, odd_cycles = 0;
        for (int i = 0; i < 21; ++i)
            if (!(seen & (1 << i))) {
                int j = i, len = 0;
                do {
                    seen |= 1 << j;
                    j = board[j];
                    ++len;
                } while (j != i);
                odd_cycles += len % 2;
            }
        return odd_cycles >= 9;
    }
    void complete(bool reversed, int sign, int W) {
        ++representatives[sign];
        boards[sign] += multiplicity * (reversed ? 3 : 1);
        if (W < (sign ? 124 : 135) || W > (sign ? 183 : 179))
            return;
        ++in_band[sign];
        const auto &screen = sign ? odd : even;
        if (!screen.all(board) || !screen.all(inverse))
            return;
        ++windows[sign];
        // With all seven orientations positive the board commutes with rotation
        // by seven. The signed maxima of this full subgroup are already (566).
        if (!reversed || many_odd_cycles() || common())
            return;
        ++tests[sign];
        if (!covered_sharp_board(inverse.data(), sign ? 37 : 38)) {
            ++open[sign];
            std::cout << "Unpriced " << sign;
            for (int v : board)
                std::cout << ' ' << v;
            std::cout << std::endl;
        }
    }
    void visit(int i, bool reversed, int sign, int W) {
        if (i == 7) {
            complete(reversed, sign, W);
            return;
        }
        for (int form = 0; form < 6; ++form) {
            bool turn = form >= 3;
            // Conjugating by a seven-site rotation cycles all three intercepts
            // of the first reversed residue class. Fix its intercept at zero.
            if (turn && !reversed && form != 3)
                continue;
            for (int k = 0; k < 3; ++k) {
                int x = i + 7 * k, v = sites[i][form][k];
                board[x] = v;
                inverse[v] = x;
            }
            visit(i + 1, reversed || turn, sign ^ turn, W + travel[i][form]);
        }
    }
    void price(int weight) {
        multiplicity = weight;
        ++coarse_count;
        int sign = 0;
        for (int i = 0; i < 7; ++i) {
            for (int j = 0; j < i; ++j)
                sign ^= y[j] > y[i];
            for (int form = 0; form < 6; ++form) {
                int price = 0;
                for (int k = 0; k < 3; ++k) {
                    int v = y[i] + 7 * ((form % 3 + (form < 3 ? 1 : 2) * k) % 3);
                    sites[i][form][k] = v;
                    price += dist21(v - i - 7 * k);
                }
                travel[i][form] = price;
            }
        }
        visit(0, false, sign, 0);
    }
};
} // namespace
int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    int part = std::stoi(argv[2]), parts = std::stoi(argv[3]);
    if (part < 0 || part >= parts)
        return 2;
    SignedWindowScreen odd(argv[1], 37), even(argv[1], 38);
    ResidueSearch test{odd, even};
    std::iota(test.y.begin(), test.y.end(), 0);
    int index = 0;
    do {
        auto orbit = symmetries(test.y);
        if (*orbit.begin() == test.y && index++ % parts == part) {
            test.price(orbit.size());
            if (test.coarse_count % 16 == 0)
                std::cout << "Orders " << test.coarse_count << " charts " << test.tests[0] << ' '
                          << test.tests[1] << " open " << test.open[0] + test.open[1] << std::endl;
        }
    } while (std::next_permutation(test.y.begin(), test.y.end()));
    for (int sign = 0; sign < 2; ++sign)
        std::cout << "Residues " << index << ' ' << test.coarse_count << " sign " << sign << " boards "
                  << test.boards[sign] << " canonical " << test.representatives[sign] << " travel "
                  << test.in_band[sign] << " windows " << test.windows[sign] << " charts "
                  << test.tests[sign] << " open " << test.open[sign] << std::endl;
    return test.open[0] || test.open[1];
}
