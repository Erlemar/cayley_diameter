// Enumerate the boards on 21 sites with exactly k increasing circular runs.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"
bool covered_sharp_board(const int*, int);

namespace {
// Equation (529) bounds d2 below by the rotation area minus footrule plus
// ordinary inversions. At d2 >= 106, (633) gives 36 for every even nonrotation.
bool reaches_layer_106(const Board& p) {
    for (int b = 9; b <= 12; ++b) {
        int seen = 0, defect = 0;
        for (int i = 0; i < n; ++i) {
            int value = norm(p[i]-b);
            defect += abs(value-i) - __builtin_popcount(unsigned(seen >> (value+1)));
            seen |= bit(value);
        }
        if (b*(n-b)-defect >= 106) return true;
    }
    return false;
}

struct RunCensus {
    const Graph& odd;
    const Graph& even;
    const int k;
    const bool strict_even;
    vector<Board> orders;
    Board starts{}, widths{}, base{};
    vector<bool> interval = vector<bool>(all + 1);
    uint64_t subsets = 0, templates = 0, common = 0, tails = 0;
    uint64_t windows = 0, charts = 0, high = 0, open = 0;
    array<uint64_t, 2> labeled{};

    RunCensus(const Graph& a, const Graph& b, int runs, bool strict)
        : odd(a), even(b), k(runs), strict_even(strict) {
        for (int start = 0; start < n; ++start) {
            int mask = 0;
            for (int length = 1; length <= 13; ++length) {
                mask |= bit(norm(start + length - 1));
                if (length >= 8) interval[mask] = true;
            }
        }
        Board order;
        iota(order.begin(), order.end(), 0);
        do {
            bool maximal = true;
            for (int i = 0; i < k; ++i)
                if (order[(i+1)%k] == (order[i]+1)%k) maximal = false;
            if (maximal) orders.push_back(order);
        } while (next_permutation(order.begin()+1, order.begin()+k));
    }

    bool has_common_interval() const {
        for (int start = 0; start < n; ++start) {
            int mask = 0;
            for (int j = 0; j < 13; ++j) {
                mask |= bit(base[norm(start+j)]);
                if (j >= 7 && interval[mask]) return true;
            }
        }
        return false;
    }

    void layout(const Board& target, int orbit_size) {
        int value = 0;
        for (int i = 0; i < k; ++i) {
            int run = target[i];
            for (int j = 0; j < widths[run]; ++j)
                base[norm(starts[run]+j)] = value++;
        }
        int parity = 0, seen = 0;
        Board frequencies{};
        for (int i = 0; i < n; ++i) {
            parity ^= __builtin_popcount(unsigned(seen >> (base[i]+1))) & 1;
            seen |= bit(base[i]);
            ++frequencies[norm(base[i]-i)];
        }
        ++templates;
        labeled[parity] += n*orbit_size;
        if (strict_even && parity) return;
        int agreements = *max_element(frequencies.begin(), frequencies.end());
        if (strict_even ? agreements >= 15 : (agreements >= 12 || has_common_interval())) {
            common += n;
            return;
        }
        for (int shift = 0; shift < n; ++shift) {
            if (!strict_even) {
                int travel = 0;
                for (int j = 0; j < n; ++j) {
                    int d = norm(shift+j);
                    travel += frequencies[j]*min(d,n-d);
                }
                if (parity ? (travel <= 123 || travel >= 184) : (travel <= 134 || travel >= 180)) {
                    ++tails;
                    continue;
                }
            }
            Board p;
            for (int i = 0; i < n; ++i) p[i] = norm(base[i]+shift);
            const Graph& graph = parity ? odd : even;
            if (!graph.escapes(p) || !graph.escapes(inverse_of(p))) {
                ++windows;
                continue;
            }
            ++charts;
            int cap = strict_even ? 36 : 38-parity;
            if (!covered_sharp_board(p.data(),cap)) {
                if (strict_even && reaches_layer_106(p)) {
                    ++high;
                    cout << "Layer106";
                    for (int x : p) cout << ' ' << x;
                    cout << endl;
                    continue;
                }
                ++open;
                cout << "Open";
                for (int x : p) cout << ' ' << x;
                cout << endl;
            }
        }
    }

    void run() {
        for (int mask = 0; mask <= all; ++mask) {
            if (__builtin_popcount(unsigned(mask)) != k) continue;
            int rotated = clockwise(mask), period = 1;
            while (rotated > mask) {
                rotated = clockwise(rotated);
                ++period;
            }
            if (rotated != mask) continue;
            int i = 0;
            for (int bits = mask; bits; bits &= bits-1) starts[i++] = __builtin_ctz(unsigned(bits));
            for (i = 0; i < k; ++i) widths[i] = norm(starts[(i+1)%k]-starts[i]);
            ++subsets;
            for (const auto& order : orders) layout(order,period);
        }
        cout << "Runs " << k << " even budget " << (strict_even ? 36 : 38)
             << " subsets " << subsets << " orders " << orders.size() << " templates " << templates
             << " labeled even " << labeled[0] << " odd " << labeled[1] << " common " << common
             << " travel " << tails << " windows " << windows << " charts " << charts
             << " high " << high << " unresolved " << open << endl;
    }
};
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    int k = stoi(argv[3]), strict = stoi(argv[4]);
    if (k < 3 || k > 9 || (strict != 0 && strict != 1)) return 2;
    Graph odd(argv[1]), even(argv[2]);
    RunCensus census(odd,even,k,strict);
    census.run();
    return census.open ? 1 : 0;
}
