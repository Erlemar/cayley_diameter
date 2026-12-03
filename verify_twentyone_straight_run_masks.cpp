// Count exact sets of cyclic successions of odd permutations and even permutations.
// Site i is a succession when P(i+1)=P(i)+1, with both sides read modulo n.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Count = __int128_t;
using SignedPair = std::array<Count, 2>;

std::string decimal(Count x) {
    if (x < 0) throw std::logic_error("Negative count");
    if (!x) return "0";
    std::string digits;
    while (x) {
        digits.push_back(char('0' + x % 10));
        x /= 10;
    }
    std::reverse(digits.begin(), digits.end());
    return digits;
}

struct Runs {
    int number = 0, odd = 0, longest = 0, at_least_three = 0, disjoint_fours = 0;
    int disjoint_triples = 0, loss_for_one_four = 3;
};

Runs runs(unsigned bonds, int n) {
    unsigned breaks = ((1u << n) - 1) ^ bonds;
    if (!breaks) return {1, n % 2, n, 1, n/4, n/3, n>=4?n/3-(n-4)/3:3};
    int first = __builtin_ctz(breaks), previous = first;
    Runs result;
    while (breaks) {
        breaks &= breaks - 1;
        int next = breaks ? __builtin_ctz(breaks) : first + n;
        int length = next - previous;
        ++result.number;
        result.odd += length % 2;
        result.longest = std::max(result.longest, length);
        result.at_least_three += length >= 3;
        result.disjoint_fours += length/4;
        result.disjoint_triples += length/3;
        if (length>=4)
            result.loss_for_one_four=std::min(result.loss_for_one_four,length/3-(length-4)/3);
        previous = next;
    }
    return result;
}

std::vector<SignedPair> exact_counts(int n) {
    if (n < 3 || n > 21 || n % 2 == 0) throw std::invalid_argument("Require odd n in [3,21]");
    std::vector<Count> factorial(n, 1);
    for (int k = 1; k < n; ++k) factorial[k] = k * factorial[k-1];
    const unsigned size = 1u << n;
    std::vector<SignedPair> counts(size);
    for (unsigned m = 0; m < size; ++m) {
        auto shape = runs(m, n);
        Count all = n * factorial[shape.number-1];
        Count odd = shape.odd == 1 ? 0 : all / 2;
        counts[m] = {all - odd, odd};
    }
    for (unsigned bit = 1; bit < size; bit *= 2)
        for (unsigned base = 0; base < size; base += 2 * bit)
            for (unsigned i = base; i < base + bit; ++i)
                for (int sign = 0; sign < 2; ++sign) counts[i][sign] -= counts[i+bit][sign];
    SignedPair totals{};
    for (auto row : counts) for (int sign = 0; sign < 2; ++sign) {
        if (row[sign] < 0) throw std::logic_error("Inconsistent bond inversion");
        totals[sign] += row[sign];
    }
    if (totals[0] != totals[1] || totals[0] + totals[1] != n * factorial[n-1])
        throw std::logic_error("Incorrect signed totals");
    return counts;
}

void control(int n) {
    auto counts = exact_counts(n);
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    do {
        int sign = 0;
        unsigned mask = 0;
        for (int i = 0; i < n; ++i) {
            if (p[(i+1)%n] == (p[i]+1)%n) mask |= 1u << i;
            for (int j = i+1; j < n; ++j) sign ^= p[i] > p[j];
        }
        --counts[mask][sign];
    } while (std::next_permutation(p.begin(),p.end()));
    for (auto row : counts) if (row != SignedPair{})
        throw std::logic_error("Direct enumeration disagrees on an exact bond mask");
}

int main() {
    for (int n : {3,5,7,9}) control(n);
    const int n = 21;
    auto counts = exact_counts(n);
    SignedPair six{}, sparse_five{}, all_five{}, two_fours{}, sparse_fours{};
    SignedPair four_and_two_triples{}, sparse_four_three_three{};
    SignedPair sparse_single_four{}, sparse_four_and_one_triple{};
    SignedPair any_triple{}, two_triples{}, sparse_single_triple{}, sparse_two_triples{};
    for (unsigned m = 0; m < counts.size(); ++m) {
        auto shape = runs(m,n);
        for (int sign = 0; sign < 2; ++sign) {
            if (shape.longest >= 3) any_triple[sign] += counts[m][sign];
            if (shape.disjoint_triples >= 2) two_triples[sign] += counts[m][sign];
            if (shape.longest == 3 && shape.number >= 13) {
                if (shape.at_least_three == 1) sparse_single_triple[sign] += counts[m][sign];
                if (shape.at_least_three == 2) sparse_two_triples[sign] += counts[m][sign];
            }
            if (shape.longest >= 5) all_five[sign] += counts[m][sign];
            if (shape.longest >= 6) six[sign] += counts[m][sign];
            if (shape.disjoint_fours >= 2) two_fours[sign] += counts[m][sign];
            if (shape.longest == 4 && shape.at_least_three == 2 && shape.disjoint_fours == 2)
                sparse_fours[sign] += counts[m][sign];
            if (shape.longest == 5 && shape.at_least_three == 1 && shape.number >= 13)
                sparse_five[sign] += counts[m][sign];
            if (shape.longest>=4 && shape.disjoint_triples-shape.loss_for_one_four>=2)
                four_and_two_triples[sign]+=counts[m][sign];
            if (shape.longest==4 && shape.disjoint_fours==1 && shape.at_least_three>=3 &&
                shape.number>=12) sparse_four_three_three[sign]+=counts[m][sign];
            if (shape.longest==4 && shape.disjoint_fours==1 && shape.number>=12) {
                if(shape.at_least_three==1) sparse_single_four[sign]+=counts[m][sign];
                if(shape.at_least_three==2) sparse_four_and_one_triple[sign]+=counts[m][sign];
            }
        }
    }
    auto report = [](const char* label, SignedPair row) {
        std::cout << label << " even " << decimal(row[0]) << " odd " << decimal(row[1]) << '\n';
    };
    report("At least five", all_five);
    report("At least one straight triple", any_triple);
    report("Two disjoint straight triples", two_triples);
    report("Exactly one maximal triple and no longer run at thirteen or more runs", sparse_single_triple);
    report("Exactly two maximal triples and no longer run at thirteen or more runs", sparse_two_triples);
    report("At least six", six);
    report("Two disjoint fours", two_fours);
    report("Two maximal fours and all other runs at most two", sparse_fours);
    report("One four and two disjoint triples",four_and_two_triples);
    report("Unique maximal four and at least two separate triples at twelve or more runs",
           sparse_four_three_three);
    report("Unique maximal four without a separate triple at twelve or more runs",sparse_single_four);
    report("Unique maximal four and exactly one separate triple at twelve or more runs",sparse_four_and_one_triple);
    report("Unique five and all other runs at most two with at least thirteen runs", sparse_five);
    for (auto& value : sparse_five) {
        if (value % n) throw std::logic_error("Target rotation orbit size");
        value = 2 * value / n;
    }
    report("Same sparse five at the two central displacements", sparse_five);
}
