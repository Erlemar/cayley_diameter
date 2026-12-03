// Enumerate cyclic width-four tight words of length 12 up to rotation.
// A long seam consumes 1 pivot + 6 following rows + 2 guards, leaving 3 ordinary rows.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

constexpr int period = 12;
using Word = std::array<int, period + 1>;
int gap(int digit) { return digit % 3; }
int skip(int digit) { return digit / 3 + 1; }
bool tight(int left, int right) {
    return gap(left) <= skip(right) && skip(right) <= gap(left) + skip(left);
}

struct Census {
    long long total = 0, rooted = 0, long_seam = 0, only_long = 0, no_seam = 0;
};
using Totals = std::array<std::array<Census, 2>, 25>;

void count(const Word& w, int orbit, int b, Totals& totals, std::ofstream& candidates) {
    auto letter = [&](int i) { return w[1 + (i + period) % period]; };
    if (!tight(letter(-1), letter(0))) return;
    bool omitted = false, long_seam = false, short_seam = false;
    int preferred_count = 0, preferred_mask = 0;
    for (int q = 0; q < period; ++q) {
        if (gap(letter(q)) == 0 && gap(letter(q+1)) == 0 &&
            skip(letter(q)) == skip(letter(q+1)) && skip(letter(q)) == skip(letter(q+2)))
            omitted = true;
        int balance = 0;
        bool preferred = gap(letter(q-1)) == 2;
        for (int t = 0; preferred && t < period-1; ++t) {
            balance += gap(letter(q+t))-1;
            preferred = balance >= 0;
        }
        int j = 2 - gap(letter(q-1));
        if (gap(letter(q)) < j || 4 - skip(letter(q)) <= j) continue;
        bool preferred_short = false;
        for (int off = j; off < 4; ++off) {
            int need = std::max(5, off+3), sum = gap(letter(q));
            for (int k = 1; k <= 6; ++k) {
                sum += gap(letter(q+k));
                if (sum < need) continue;
                if (k == 6) long_seam = true;
                else short_seam = true;
                if (off == 0 && k <= 4) preferred_short = true;
                break;
            }
        }
        if (preferred) {
            if (!preferred_short) throw std::runtime_error("Preferred seam is too long");
            ++preferred_count;
            preferred_mask |= 1 << q;
        }
    }
    if (preferred_count != b-period) throw std::runtime_error("Cycle-lemma count failed");
    for (int filtered = 0; filtered <= int(!omitted); ++filtered) {
        auto& c = totals[b][filtered];
        ++c.total;
        c.rooted += orbit;
        c.long_seam += long_seam;
        c.only_long += long_seam && !short_seam;
        c.no_seam += !long_seam && !short_seam;
    }
    if (long_seam && candidates.is_open()) {
        candidates << b << ' ' << int(!omitted) << ' ';
        for (int i = 1; i <= period; ++i) candidates << w[i];
        candidates << ' ' << preferred_mask << '\n';
    }
}

// The necklace recursion copies the current period or increases the next digit,
// making that position the new candidate period. Accept divisors of 12 only.
void visit(Word& w, int t, int p, int b, Totals& totals, std::ofstream& candidates) {
    if (t > period) {
        if (period % p == 0 && b >= 13 && b % 3 == 1) count(w, p, b, totals, candidates);
        return;
    }
    int first = w[t-p];
    for (int d = first; d < 6; ++d) {
        if (t > 1 && !tight(w[t-1], d)) continue;
        int sum = b + gap(d);
        if (sum + 2*(period-t) < 13 || sum > 22) continue;
        w[t] = d;
        visit(w, t+1, d == first ? p : t, sum, totals, candidates);
    }
}

int main(int argc, char** argv) {
    if (argc > 2) { std::cerr << "Usage: boundary [long-seam-list]\n"; return 1; }
    std::ofstream candidates;
    if (argc == 2) {
        candidates.open(argv[1]);
        if (!candidates) throw std::runtime_error("Cannot create output list");
    }
    Word w{};
    Totals totals{};
    visit(w, 1, 1, 0, totals, candidates);
    // Independent reference counts from the ordered-pair transfer and Burnside's lemma.
    const int sizes[4] = {13,16,19,22};
    const long long necklaces[][2] = {{777620,634860},{135380,129295},{4972,4952},{25,25}};
    const long long rooted[][2] = {{9331440,7618320},{1623798,1550784},{59664,59424},{288,288}};
    std::cout << "b block_free necklaces rooted any_long only_long no_seam\n";
    for (int i = 0; i < 4; ++i) for (int filter = 0; filter < 2; ++filter) {
        const auto& c = totals[sizes[i]][filter];
        if (c.total != necklaces[i][filter] || c.rooted != rooted[i][filter])
            throw std::runtime_error("Census differs from independent transfer");
        if (sizes[i] >= 18 && c.long_seam)
            throw std::runtime_error("Long seam contradicts six-gap bound");
        std::cout << sizes[i] << ' ' << filter << ' ' << c.total << ' ' << c.rooted << ' '
                  << c.long_seam << ' ' << c.only_long << ' ' << c.no_seam << '\n';
    }
    if (candidates.is_open()) { candidates.close(); if (!candidates) return 1; }
}
