// Maximize the mean of three separately optimized stable-gather allowances.
#include "stable_order_rules.hpp"
#include <array>
#include <iostream>
#include <stdexcept>

namespace {
constexpr int phases = 3;
constexpr int width = 8;
using History = std::array<int, phases * width>;
using Groups = std::vector<std::vector<History>>;

bool dominates(const History& upper, const History& lower) {
    int total = 0;
    for (int phase = 0; phase < phases; ++phase) {
        int shift = 10000;
        for (int j = phase * width; j < (phase + 1) * width; ++j)
            shift = std::min(shift, upper[j] - lower[j]);
        total += shift;
    }
    return total >= 0;
}

void retain(std::vector<History>& group, const History& candidate) {
    for (const auto& old : group)
        if (dominates(old, candidate)) return;
    group.erase(std::remove_if(group.begin(), group.end(), [&](const History& old) {
        return dominates(candidate, old);
    }), group.end());
    group.push_back(candidate);
}

int shift_code(int word, int size, int phase, const wrapped4_stable::OrderRules& rules) {
    int result = 0;
    for (int j = 0; j < size; ++j) {
        result += ((word % 3 + phase) % 3) * rules.powers[j];
        word /= 3;
    }
    return result;
}

// Adding a constant to each phase translates every subsequent prefix cost.
// Constants summing to zero do not affect the objective.
Groups canonicalize(Groups groups, int total_shift) {
    for (auto& group : groups) {
        for (auto& item : group) {
            int first = item[width-1], second = item[2*width-1];
            for (int j = 0; j < width; ++j) {
                item[j] -= first;
                item[width+j] -= second;
                item[2*width+j] += first + second - total_shift;
            }
        }
        std::sort(group.begin(), group.end());
    }
    return groups;
}

// Six increasing marks, two blanks between neighbors, and 0, 1 or 2 final blanks.
// These literal words stay inside their own interval.
void check_six_marks() {
    const std::array<Order,3> words{{
        {1,3,3,-5,-6,-8,-9,7,-11,-12,9,9},
        {1,3,3,-5,-6,-8,-9,7,-11,-12,9,9,-14,-11},
        {4,6,6,-8,-9,-11,-12,10,-14,-15,12,12,1,4,7,10}
    }};
    for (int tail=0; tail<3; ++tail) {
        int blanks=10+tail, mark=0, blank=0;
        Order order;
        for (int i=0; i<16+tail; ++i)
            order.push_back(i<=15 && i%3==0 ? blanks+mark++ : blank++);
        int area=0;
        for (std::size_t i=0; i<order.size(); ++i)
            for (std::size_t j=i+1; j<order.size(); ++j) area+=order[i]>order[j];
        for (int m:words[tail]) {
            int first=std::abs(m)-1;
            if (first<0 || first+4>int(order.size())) throw std::runtime_error("six-mark window");
            std::rotate(order.begin()+first,order.begin()+first+(m>0?1:3),order.begin()+first+4);
        }
        if (!std::is_sorted(order.begin(),order.end()) || 3*int(words[tail].size())-area!=6)
            throw std::runtime_error("six-mark word failed");
    }
}
} // namespace

int main(int argc, char** argv) {
    bool six_marks = argc == 3 && std::string(argv[2]) == "six-marks";
    if (argc > 2 && !six_marks) {
        std::cerr << "Usage: verify_three_phase_rate [GUARDED_RULES [six-marks]]\n";
        return 2;
    }
    const bool guarded = argc >= 2;
    wrapped4_stable::ResidueBounds original("stable_residue_bounds.txt");
    wrapped4_stable::OrderRules rules(original, "stable_order_rules.txt");
    if (guarded) {
        std::ifstream input(argv[1]);
        int size, code, mask, value, records = 0;
        while (input >> size >> code >> mask >> value) {
            if (size < 1 || size > 6 || code < 0 || code >= rules.powers[size] ||
                mask < 0 || mask > 3 || value < 0 || value >= rules.costs[size][code][mask] ||
                (rules.costs[size][code][mask]-value) % 6)
                throw std::runtime_error("invalid guarded placement rule");
            rules.costs[size][code][mask] = value;
            ++records;
        }
        if (!input.eof() || records != 1835) throw std::runtime_error("incomplete guarded rules");
    }
    if (six_marks) check_six_marks();
    if (rules.width != width) throw std::runtime_error("unexpected batch width");
    const int suffixes = rules.powers[width-1];
    std::vector<std::array<History,4>> cost(3*suffixes);
    for (int word = 0; word < 3*suffixes; ++word)
        for (int mask = 0; mask < 4; ++mask)
            for (int k = 1; k <= width; ++k)
                for (int phase = 0; phase < phases; ++phase) {
                    int code = shift_code(word, k, phase, rules);
                    cost[word][mask][(phase+1)*width-k] = rules.costs[k][code][mask];
                }

    // A run of five positive comparisons determines the complete order of six marks.
    const int comparisons = six_marks ? 6 : 2;
    std::array<bool,729> six_word{};
    for (int initial_residue=0; initial_residue<3; ++initial_residue) {
        int code=0;
        for (int j=0; j<6; ++j) code=3*code+(initial_residue+6-j)%3;
        six_word[code]=true;
    }
    Groups groups(comparisons*suffixes), earlier;
    History initial{};
    for (int phase = 0; phase < phases; ++phase)
        std::fill_n(initial.begin()+phase*width, width-1, 1000);
    groups[0].push_back(initial);
    const int first = six_marks ? 45 : (guarded ? 40 : 33);
    const int period = six_marks ? 5 : 9;
    const int increment = six_marks ? 18 : (guarded ? 36 : 42);
    int intercept_ninths = 0, long_intercept = 0, guarded_intercept = 0, six_intercept = 0;
    for (int s = 1; s <= first+period; ++s) {
        Groups next(comparisons*suffixes);
        for (int g = 0; g < comparisons*suffixes; ++g) {
            for (int residue = 0; residue < 3; ++residue) {
                int word = 3*(g/comparisons)+residue;
                for (int bit = 0; bit < 2; ++bit) {
                    const int previous=g%comparisons;
                    const int run=bit ? std::min(previous+1,comparisons-1) : 0;
                    auto price = cost[word][2*int(previous>0)+bit];
                    if (six_marks && run==5 && six_word[word%729])
                        for (int phase=0; phase<phases; ++phase) {
                            int j=(phase+1)*width-6;
                            price[j]=std::min(price[j],6);
                        }
                    auto& dest = next[comparisons*(word%suffixes)+run];
                    for (const auto& old : groups[g]) {
                        History advanced;
                        for (int phase = 0; phase < phases; ++phase) {
                            int start = phase*width, best = 10000;
                            for (int j = start; j < start+width; ++j)
                                best = std::min(best, old[j]+price[j]);
                            std::copy_n(old.begin()+start+1, width-1, advanced.begin()+start);
                            advanced[start+width-1] = best;
                        }
                        retain(dest, advanced);
                    }
                }
            }
        }
        groups.swap(next);
        int worst = 0;
        for (const auto& group : groups)
            for (const auto& item : group)
                worst = std::max(worst, item[width-1]+item[2*width-1]+item[3*width-1]);
        intercept_ninths = std::max(intercept_ninths, 3*worst-14*s);
        guarded_intercept = std::max(guarded_intercept, worst-4*s);
        six_intercept = std::max(six_intercept, 5*worst-18*s);
        if (s >= 4) long_intercept = std::max(long_intercept, 3*worst-14*s);
        std::cout << s << ' ' << worst << '\n';
        if (s == first) earlier = canonicalize(groups, 0);
        if (s == first+period && earlier != canonicalize(groups, increment))
            throw std::runtime_error("phase histories do not repeat");
    }
    std::size_t count = 0;
    for (const auto& group : groups) count += group.size();
    if (six_marks) {
        if (six_intercept!=84 || count!=78993) throw std::runtime_error("six-mark rate");
        std::cout<<"Verified three literal words and a five-step translation of "<<count
                 <<" histories, with mean allowance (6s+28)/5.\n";
        return 0;
    }
    if (guarded) {
        if (guarded_intercept != 16 || count != 19149)
            throw std::runtime_error("incorrect guarded mean or state count");
        std::cout << "Verified 9-step translation of " << count
                  << " guarded histories and mean allowance (4s+16)/3.\n";
        return 0;
    }
    if (intercept_ninths != 80 || long_intercept != 56 || count != 56316)
        throw std::runtime_error("incorrect affine bound or state count");
    std::cout << "Verified 9-step translation of " << count
              << " histories and mean intercepts 80/9 and 56/9.\n";
}
