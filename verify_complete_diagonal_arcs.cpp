// Toroidal placements having bounded excess above the least adjacent radius of a complete diagonal.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using Mask = std::uint32_t;
using Domains = std::array<Mask, 32>;
using Counts = std::array<Mask, 8>;
using Board = std::array<int, 32>;
Mask bit(int index) { return Mask(1) << index; }
int first(Mask set) { return __builtin_ctz(set); }

class Search {
    int n, cap, step;
    Mask full;
    Board source{};
    Mask conflict[32][32][32]{}, bad[32][32][32]{}, arc[32][32]{};
    std::uint64_t nodes = 0;
    std::array<std::uint64_t, 8> totals{};

    int mod(int x) const { x %= n; return x < 0 ? x+n : x; }
    int column(int family, int r, int a) const {
        if (family == 0) return a;
        if (family == 1) return mod(a+r);
        return mod(2*a+r);
    }

    bool add_arc(Counts& count, Mask seats) const {
        if (count[cap] & seats) return false;
        for (int k = cap; k > 1; --k) count[k] |= count[k-1] & seats;
        count[1] |= seats;
        return true;
    }

    void visit(Mask assigned, const Domains& previous, const Counts& count, bool anchor) {
        ++nodes;
        if (assigned == full) {
            int excess = 0;
            for (int k = 1; k <= cap; ++k) {
                if (count[k] && count[k] != full) throw std::runtime_error("Unbalanced arcs");
                if (count[k]) excess = k;
            }
            ++totals[excess];
            std::cout << "Map " << step << ' ' << excess;
            for (int j = 0; j < n; ++j) std::cout << ' ' << source[j];
            std::cout << '\n';
            return;
        }
        Domains domains = previous;
        int smallest = n+1, rank = -1, family = -1, chosen_column = -1;
        Mask options = 0;
        for (Mask rest = full^assigned; rest; rest &= rest-1) {
            int j = first(rest);
            if (count[cap]) for (Mask used = assigned; used && domains[j]; used &= used-1) {
                int i = first(used);
                if (arc[i][j] & count[cap]) domains[j] &= ~bad[i][j][source[i]];
            }
            int size = __builtin_popcount(domains[j]);
            if (!size) return;
            if (size < smallest) { smallest = size; rank = j; options = domains[j]; }
        }
        if (anchor) {
            rank = 1;
            options = bit(step) & domains[rank];
        } else {
            for (int t = 0; t < 3; ++t) {
                Domains candidates{};
                Mask occupied = 0;
                for (Mask have = assigned; have; have &= have-1) {
                    int i = first(have);
                    occupied |= bit(column(t, i, source[i]));
                }
                for (Mask rest = full^assigned; rest; rest &= rest-1) {
                    int j = first(rest);
                    for (Mask values = domains[j]; values; values &= values-1)
                        candidates[column(t, j, first(values))] |= bit(j);
                }
                for (Mask rest = full^occupied; rest; rest &= rest-1) {
                    int b = first(rest), size = __builtin_popcount(candidates[b]);
                    if (!size) return;
                    if (size < smallest) {
                        smallest = size; family = t; chosen_column = b; options = candidates[b];
                    }
                }
            }
        }
        for (; options; options &= options-1) {
            int a = first(options);
            if (family >= 0) {
                rank = a;
                if (family == 0) a = chosen_column;
                else if (family == 1) a = mod(chosen_column-rank);
                else a = mod((chosen_column-rank)*((n+1)/2));
            }
            Counts next = count;
            bool possible = true;
            for (Mask have = assigned; have && possible; have &= have-1) {
                int i = first(have);
                if (bad[i][rank][source[i]] & bit(a))
                    possible = add_arc(next, arc[i][rank]);
            }
            if (!possible) continue;
            Mask placed = assigned | bit(rank);
            Domains child = domains;
            for (Mask rest = full^placed; rest; rest &= rest-1) {
                int j = first(rest);
                child[j] &= ~conflict[rank][j][a];
                if (arc[rank][j] & next[cap]) child[j] &= ~bad[rank][j][a];
                if (!child[j]) { possible = false; break; }
            }
            if (possible) {
                source[rank] = a;
                visit(placed, child, next, false);
            }
        }
    }

public:
    Search(int size, int limit, int anchor_step)
        : n(size), cap(limit), step(anchor_step), full(bit(size)-1) {
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) {
            int x = i, y = j;
            if (mod(y-x) > n/2) std::swap(x, y);
            int d = mod(y-x);
            for (int s = 0; s < n-2*d; ++s) arc[i][j] |= bit(mod(-2*x+s));
            for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
                int backward = mod(i == x ? a-b : b-a);
                if (backward && backward < d) bad[i][j][a] |= bit(b);
                bool forbidden = a == b || mod(a+i) == mod(b+j) || mod(2*a+i) == mod(2*b+j);
                if (j == mod(i+1) || i == mod(j+1)) {
                    int increment = mod(j == mod(i+1) ? b-a : a-b);
                    forbidden |= std::min(increment, n-1-increment) > step;
                }
                if (forbidden) conflict[i][j][a] |= bit(b);
            }
        }
    }

    void run() {
        Domains d{};
        d.fill(full);
        for (int j = 1; j < n; ++j) d[j] &= ~conflict[0][j][0];
        visit(1, d, {}, true);
        std::cout << "Step " << step << " nodes " << nodes << " counts";
        for (int s = 0; s <= cap; ++s) std::cout << ' ' << totals[s];
        std::cout << std::endl;
    }
};
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int n = std::stoi(argv[1]), cap = std::stoi(argv[2]);
    if (n < 5 || n > 31 || std::gcd(n, 6) != 1 || cap < 1 || cap >= 8) return 2;
    for (int step = 1; step < n/2; ++step) Search(n, cap, step).run();
}
