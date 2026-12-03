// Certify signed budgets 37/38 for ten-run boards and specified eleven-run classes on 21 sites.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"
bool covered_sharp_board(const int *, int);

namespace {

// Only three old adjacencies are lost and three new ones formed in either orientation.
int adjacency_gain(const array<int, 6> &v) {
    auto edge = [](int x, int y) { return norm(x + 1) == y; };
    auto [pre, a, b, c, d, post] = v;
    int shared = edge(d, a) - edge(pre, a) - edge(d, post);
    return shared +
           max(edge(pre, b) + edge(a, post) - edge(a, b), edge(pre, d) + edge(c, post) - edge(c, d));
}
bool reduces_runs(const Board &board, int required_gain) {
    for (int k = 0; k < n; ++k) {
        int pre = board[norm(k - 1)], a = board[k], b = board[norm(k + 1)], c = board[norm(k + 2)],
            d = board[norm(k + 3)], post = board[norm(k + 4)];
        if (adjacency_gain({pre, a, b, c, d, post}) >= required_gain)
            return true;
    }
    return false;
}
void check_neighbors() {
    // Translating the labels makes the first of the six consecutive entries zero.
    array<int, 6> entries{};
    uint64_t cases = 0;
    auto adjacencies = [](const array<int, 6> &row) {
        int a = 0;
        for (int j = 0; j < 5; j++)
            a += norm(row[j] + 1) == row[j + 1];
        return a;
    };
    auto visit = [&](auto &&self, int at, int used) -> void {
        if (at < 6) {
            for (int i = 1; i < n; i++)
                if (!(used & bit(i))) {
                    entries[at] = i;
                    self(self, at + 1, used | bit(i));
                }
            return;
        }
        auto left = entries, right = entries;
        rotate(left.begin() + 1, left.begin() + 2, left.begin() + 5);
        rotate(right.begin() + 1, right.begin() + 4, right.begin() + 5);
        int gain = max(adjacencies(left), adjacencies(right)) - adjacencies(entries);
        if (gain != adjacency_gain(entries))
            throw runtime_error("Incorrect neighboring run count");
        ++cases;
    };
    visit(visit, 1, 1);
    if (cases != 1860480)
        throw runtime_error("Missing local arrangements");
    cout << "Literal six-entry tests " << cases << endl;
}
template <int runs> struct HigherRunCensus {
    using Order = array<unsigned char, runs>;
    const Graph &odd;
    const Graph &even;
    vector<int> bracelet = vector<int>(all + 1, -1);
    vector<Order> orders;
    vector<unsigned char> interval = vector<unsigned char>(all + 1);
    array<int, runs> starts{}, widths{};
    uint64_t pairs = 0, retained = 0, neighbors = 0, common = 0, tails = 0, graph = 0, charts = 0,
             open = 0;
    int subsets = 0;
    int required_longest = 0;
    int required_second = 0;
    uint64_t straight = 0;
    int phase_exclusions[2][12][21]{};

    HigherRunCensus(const Graph &o, const Graph &e,bool use_eleven=false) : odd(o), even(e) {
        // A target-label rotation adds the phase to each displacement. The shorter
        // distance is invariant upon changing from rank positions to site labels.
        const int proved[2][11] = {{3,3,3,3,3,3,4,4,5,6,7},
                                   {3,3,3,3,3,4,4,5,6,7,7}};
        for(int sign=0;sign<2;++sign)
            for(int w=1;w<=11;++w)
                for(int d=0;d<n;++d)
                    for(int shift=0;shift<n;++shift){
                        int offset=norm(d+shift);
                        int distance=min(offset,n-offset),need=proved[sign][distance];
                        if (use_eleven && distance<=5) need=min(need,3); // (684).
                        if (use_eleven && sign==0) need=min(need,6);
                        if(w>=need)
                            phase_exclusions[sign][w][d] |= bit(shift);
                    }
        // Reflection and simultaneous cyclic relabeling preserve distance.
        for (int m = 0; m <= all; ++m)
            if (__builtin_popcount((unsigned)m) == runs && bracelet[m] < 0) {
                int reflect = 0;
                for (int i = 0; i < n; i++)
                    if (m & bit(i))
                        reflect |= bit(norm(-i));
                int a = m, b = reflect;
                for (int k = 0; k < n; k++) {
                    bracelet[a] = bracelet[b] = m;
                    a = clockwise(a);
                    b = clockwise(b);
                }
            }
        Order p;
        iota(p.begin(), p.end(), 0);
        do {
            bool ok = true;
            for (int i = 0; i < runs; i++)
                if (p[(i + 1) % runs] == (p[i] + 1) % runs)
                    ok = false;
            if (ok)
                orders.push_back(p);
        } while (next_permutation(p.begin() + 1, p.end()));
        for (int i = 0; i < n; i++) {
            int m = 0;
            for (int j = 0; j < 13; j++) {
                m |= bit(norm(i + j));
                if (j >= 7)
                    interval[m] = 1;
            }
        }
    }
    bool common_interval(const Board &base) const {
        for (int start = 0; start < n; start++) {
            int m = 0;
            for (int j = 0; j < 13; j++) {
                m |= bit(base[norm(start + j)]);
                if (j >= 7 && interval[m])
                    return true;
            }
        }
        return false;
    }
    void layout(int mask, const Order &order) {
        ++pairs;
        int t = 0, target = 0;
        array<int, runs> where{};
        for (int r : order) {
            target |= bit(t);
            where[r] = t;
            t += widths[r];
        }
        // An inverse board interchanges the two circular sets of run boundaries.
        if (bracelet[target] < mask)
            return;
        ++retained;
        int allowed = all;
        if (required_longest) {
            // A reversed pair of blocks contributes to the sign only when both
            // lengths are odd. A whole-circle rotation is even at 21 sites.
            unsigned seen_odd = 0;
            int sign = 0;
            for (int id : order)
                if (widths[id]%2) {
                    sign ^= __builtin_popcount(seen_odd >> (id+1)) & 1;
                    seen_odd |= 1u << id;
                }
            for (int i=0;i<runs;++i)
                allowed &= ~phase_exclusions[sign][widths[i]][norm(where[i]-starts[i])];
            if (!allowed) {
                straight += n;
                return;
            }
        }
        Board p{}, inv{}, freq{};
        int parity = 0, seen = 0;
        for (int i = 0; i < runs; i++) {
            int d = norm(where[i] - starts[i]);
            freq[d] += widths[i];
            for (int j = 0; j < widths[i]; j++) {
                int a = norm(starts[i] + j), v = where[i] + j;
                p[a] = v;
                inv[v] = a;
            }
        }
        for (int v : p) {
            parity ^= __builtin_popcount(unsigned(seen >> (v + 1))) & 1;
            seen |= bit(v);
        }
        // At eleven runs an odd input needs an even neighbor through nine runs for the 36-turn price.
        // At twelve runs an even board can reach eleven runs after (681), or ten in
        // the earlier pairs-only certificate. An odd board must reach nine.
        int gain = runs == 12 ? (required_second && !parity ? 1 : 2+parity) : 1 + (runs == 11 ? parity : 0);
        if (reduces_runs(p, gain) || reduces_runs(inv, gain)) {
            ++neighbors;
            return;
        }
        if (*max_element(freq.begin(), freq.end()) >= 12 || common_interval(p)) {
            ++common;
            return;
        }
        Board board{};
        straight += n-__builtin_popcount(unsigned(allowed));
        for (int phases=allowed;phases;phases &= phases-1) {
            int shift = __builtin_ctz(unsigned(phases));
            int travel = 0;
            for (int j = 0; j < n; j++) {
                int d = norm(j + shift);
                travel += freq[j] * min(d, n - d);
            }
            if (parity ? (travel <= 123 || travel >= 184) : (travel <= 134 || travel >= 180)) {
                ++tails;
                continue;
            }
            for (int j = 0; j < n; j++)
                board[j] = norm(p[j] + shift);
            const Graph &g = parity ? odd : even;
            if (!g.escapes(board) || !g.escapes(inverse_of(board))) {
                ++graph;
                continue;
            }
            ++charts;
            if (!covered_sharp_board(board.data(), 38 - parity)) {
                ++open;
                cout << "Open " << mask;
                for (int v : board)
                    cout << ' ' << v;
                cout << endl;
            }
        }
    }
    void run(int step, int residue) {
        int count = 0;
        for (int m = 0; m <= all; m++)
            if (bracelet[m] == m) {
                if (count++ % step != residue)
                    continue;
                int i = 0;
                for (int v = m; v; v &= v - 1)
                    starts[i++] = __builtin_ctz((unsigned)v);
                for (int j = 0; j < runs; j++)
                    widths[j] = norm(starts[(j + 1) % runs] - starts[j]);
                if constexpr (runs >= 11) {
                    int longest = *max_element(widths.begin(), widths.end());
                    if (required_longest ? longest != required_longest
                                         : (longest != 2 && longest != 6 && longest != 7))
                        continue;
                    if (required_second) {
                        auto descending=widths;
                        nth_element(descending.begin(),descending.begin()+1,descending.end(),greater<int>());
                        if (descending[1]!=required_second) continue;
                    }
                }
                ++subsets;
                for (const auto &order : orders)
                    layout(m, order);
            }
        cout << "Subset representatives " << subsets << " orders " << orders.size() << " pairs " << pairs
             << " retained " << retained << " neighbor " << neighbors << " common " << common
             << (required_longest ? " straight " + to_string(straight) : "") << " travel " << tails << " windows " << graph << " physical " << charts << " open " << open
             << endl;
        if (n * (retained - neighbors - common) != straight + tails + graph + charts)
            throw runtime_error("count mismatch");
    }
};
} // namespace
int main(int argc, char **argv) {
    if (argc == 2 && string(argv[1]) == "--check-neighbors") {
        check_neighbors();
        return 0;
    }
    if (argc != 5 && (argc != 6 || (string(argv[5]) != "--eleven-lengths" && string(argv[5]) != "--twelve-pairs")) &&
        (argc != 7 || string(argv[5]) != "--eleven-remaining") &&
        (argc != 8 || string(argv[5]) != "--twelve-profile"))
        return 2;
    int shards = stoi(argv[3]), index = stoi(argv[4]);
    if (shards < 1 || index < 0 || index >= shards)
        return 2;
    Graph odd(argv[1]), even(argv[2]);
    if (argc==8) {
        int first=stoi(argv[6]),second=stoi(argv[7]);
        if(first<3 || first>6 || second<2 || second>first) return 2;
        HigherRunCensus<12> census(odd,even,true);
        census.required_longest=first;
        census.required_second=second;
        census.run(shards,index);
        return census.open ? 1 : 0;
    }
    if (argc == 6 && string(argv[5]) == "--twelve-pairs") {
        HigherRunCensus<12> census(odd, even);
        census.required_longest = 2;
        census.run(shards, index);
        return census.open ? 1 : 0;
    }
    if (argc >= 6) {
        HigherRunCensus<11> census(odd, even);
        if (argc == 7) {
            census.required_longest = stoi(argv[6]);
            if (census.required_longest < 3 || census.required_longest > 5)
                return 2;
        }
        census.run(shards, index);
        return census.open ? 1 : 0;
    }
    HigherRunCensus<10> census(odd, even);
    census.run(shards, index);
    return census.open ? 1 : 0;
}
