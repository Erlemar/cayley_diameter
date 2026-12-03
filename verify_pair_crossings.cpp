#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

// A row gives the free output state and the minimum loss for its alternative.
using Row = std::array<int, 2>;
using Transform = std::array<Row, 6>;
constexpr int unavailable = 6;

int state(int a, int c) {
    return 2 * ((a + c) % 3) + (a % 3 == c % 3);
}

Transform compose(const Transform& first, const Transform& second) {
    Transform result{};
    for (int i = 0; i < 6; ++i) {
        auto [mid, change_first] = first[i];
        auto [out, change_second] = second[mid];
        auto [other, change_other] = second[mid ^ 1];
        result[i] = {out, std::min({unavailable, change_second,
            change_first + (other == out ? change_other : 0)})};
    }
    return result;
}

struct Monoid {
    std::vector<Transform> maps;
    std::vector<int> possible_parities;
    std::array<int, 6> credit{};
    int opening;

    Monoid() {
        Transform identity{}, add_open{}, fixed{};
        for (int a = 0; a < 3; ++a) {
            for (int c = a; c < 3; ++c) {
                int from = state(a,c);
                identity[from] = {from, unavailable};
                add_open[from] = {state(a+1,c+1), unavailable};
                fixed[from] = {state(a,c+1), a == c ? unavailable : 1};
                credit[from] = (a != 0) + (c != 0);
            }
        }
        std::map<Transform,int> indices{{identity,0}};
        maps.push_back(identity);
        std::vector<std::array<int,2>> next;
        for (std::size_t i = 0; i < maps.size(); ++i) {
            std::array<int,2> row{};
            int letter = 0;
            for (const auto& generator : {fixed, add_open}) {
                auto product = compose(maps[i], generator);
                auto [it, fresh] = indices.emplace(product, int(maps.size()));
                if (fresh) maps.push_back(product);
                row[letter++] = it->second;
            }
            next.push_back(row);
        }
        opening = next[0][1];
        possible_parities.resize(maps.size());
        possible_parities[0] = 1;
        bool changed = true;
        while (changed) {
            changed = false;
            for (std::size_t i = 0; i < maps.size(); ++i) {
                for (int letter = 0; letter < 2; ++letter) {
                    int mask = possible_parities[i];
                    if (letter == 0) mask = (mask >> 1) | ((mask & 1) << 1);
                    auto& target = possible_parities[next[i][letter]];
                    if (target != (target | mask)) {
                        target |= mask;
                        changed = true;
                    }
                }
            }
        }
    }
};

struct Costs {
    int residue = 0;
    Row loss{99,0};

    void apply(const Transform& transform) {
        Row next{99,99};
        for (int equal = 0; equal < 2; ++equal) {
            auto [out, alternate] = transform[2*residue + equal];
            next[out % 2] = std::min(next[out % 2], loss[equal]);
            if (alternate < unavailable)
                next[1 - out % 2] = std::min(next[1 - out % 2], loss[equal] + alternate);
        }
        residue = transform[2*residue][0] / 2;
        loss = next;
    }
};

bool covered(const Monoid& m, const std::array<int,4>& gaps) {
    for (int first = 0; first < 4; ++first) {
        for (bool start_in_gap : {false,true}) {
            Costs cost;
            for (int j = 0; j < 4; ++j) {
                const auto& gap = m.maps[gaps[(first+j) % 4]];
                if (start_in_gap) cost.apply(gap);
                if (j == 1) {
                    for (int e = 0; e < 2; ++e)
                        cost.loss[e] -= m.credit[2*cost.residue+e];
                }
                if (j < 2) cost.apply(m.maps[m.opening]);
                if (!start_in_gap) cost.apply(gap);
            }
            if (cost.loss[1] <= int(cost.residue != 0)) return true;
        }
    }
    return false;
}

int main() {
    Monoid monoid;
    const int size = int(monoid.maps.size());
    std::uint64_t checked = 0;
    for (int a = 0; a < size; ++a) {
        for (int b = a; b < size; ++b) {
            for (int c = a; c < size; ++c) {
                for (int d = a; d < size; ++d) {
                    std::array<int,4> gaps{a,b,c,d};
                    int parity = 0;
                    bool flexible = false;
                    for (int gap : gaps) {
                        parity ^= monoid.possible_parities[gap] == 2;
                        flexible |= monoid.possible_parities[gap] == 3;
                    }
                    if (!flexible && parity) continue;
                    auto rotated = gaps;
                    bool first = true;
                    for (int j = 1; j < 4; ++j) {
                        std::rotate(rotated.begin(),rotated.begin()+1,rotated.end());
                        if (rotated < gaps) first = false;
                    }
                    if (!first) continue;
                    if (!covered(monoid,gaps)) throw std::logic_error("Uncovered crossing.");
                    ++checked;
                }
            }
        }
    }
    if (size != 96 || checked != 18864336) throw std::logic_error("Wrong domain.");
    std::cout << size << " transformations, " << checked << " cyclic tuples verified.\n";
}
