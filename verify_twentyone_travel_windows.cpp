// Sharp physical bounds for a range of total circular travel on 21 sites.
// Link signed-hall-terminal.cpp from the two-ended source archive.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"

bool covered_sharp_board(const int* labels, int cap);

namespace {
constexpr int width = 10;

int rotate_to_start(int mask, int start) {
    return (mask >> start) | ((mask & (bit(start) - 1)) << (n - start));
}

// A turn on four complete rows changes the deficit by an amount independent
// of any unassigned row. The physical distance of an odd completion with
// resulting deficit at most 26 is at most 37.
struct TravelGains {
    signed char table[n][n][n][n]{};

    TravelGains() {
        auto distance = [](int a) { int u = norm(a); return min(u, n-u); };
        array<int, n> plus{}, minus{}, forward{}, back{};
        for (int d = 0; d < n; ++d) {
            plus[d] = distance(d+1)-distance(d);
            minus[d] = distance(d-1)-distance(d);
            forward[d] = distance(d+3)-distance(d);
            back[d] = distance(d-3)-distance(d);
        }
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
            for (int c = 0; c < n; ++c) for (int d = 0; d < n; ++d)
                table[a][b][c][d] = max(minus[a]+minus[b]+minus[c]+forward[d],
                                         back[a]+plus[b]+plus[c]+plus[d]);
    }

    int at(const Board& p, int start) const {
        int b = norm(start+1), c = norm(start+2), d = norm(start+3);
        return table[norm(p[start]-start)][norm(p[b]-b)][norm(p[c]-c)][norm(p[d]-d)];
    }
};

struct TravelSearch {
    const Graph& graph;
    const int cap, limit;
    const bool geometric, odd_neighbor;
    Board board{}, inverse{}, memberships{}, frequency{};
    array<array<int, n>, n> cost{};
    array<array<int, 11>, n> affordable{};
    array<vector<int>, n + 1> possible_origins;
    vector<unsigned char> least_completion = vector<unsigned char>(all + 1, 255);
    vector<unsigned char> is_arc = vector<unsigned char>(all + 1);
    array<uint64_t, n + 1> visits{};
    uint64_t signed_leaves = 0, chart_tests = 0, unresolved = 0;

    TravelSearch(const Graph& g, int budget, int bound, bool deficit, bool use_geometry, bool use_odd_neighbor = false)
        : graph(g), cap(budget), limit(bound), geometric(use_geometry), odd_neighbor(use_odd_neighbor) {
        board.fill(-1);
        inverse.fill(-1);
        for (int j = 0; j < n; ++j)
            for (int k = 8; k <= 13; ++k)
                is_arc[rotate_to_start(bit(k)-1, n-j)] = 1;
        for (int i = 0; i < n; ++i)
            for (int v = 0; v < n; ++v) {
                int distance = min(abs(i - v), n - abs(i - v));
                cost[i][v] = deficit ? width - distance : distance;
                for (int k = cost[i][v]; k <= width; ++k)
                    affordable[i][k] |= bit(v);
            }
        // Project the possible inverse masks onto the ranks 0,...,k-1.
        possible_origins[n].resize(all + 1);
        for (int mask = 0; mask <= all; ++mask) {
            if (__builtin_popcount(unsigned(mask)) != width)
                continue;
            int relative = mask;
            for (int j = 0; j < n; ++j) {
                if (graph.index[relative] >= 0)
                    possible_origins[n][mask] |= bit(j);
                relative = clockwise(relative);
            }
        }
        for (int k = n - 1; k >= 0; --k) {
            possible_origins[k].resize(bit(k));
            for (int s = 0; s < bit(k); ++s)
                possible_origins[k][s] = possible_origins[k + 1][s]
                                       | possible_origins[k + 1][s | bit(k)];
        }
        // Exact least suffix cost with only the first ten-set constraint.
        least_completion[all] = 0;
        for (int mask = all - 1; mask >= 0; --mask) {
            int i = __builtin_popcount(unsigned(mask));
            if (i == width && graph.index[mask] < 0)
                continue;
            int best = 255;
            for (int bits = all ^ mask; bits; bits &= bits - 1) {
                int v = __builtin_ctz(unsigned(bits));
                best = min(best, cost[i][v] + least_completion[mask | bit(v)]);
            }
            least_completion[mask] = best;
        }
    }

    bool window(const Board& p, int start, int normalized) const {
        int id = graph.index[normalized];
        if (id < 0)
            return false;
        int first = norm(p[start] - start), last = norm(p[norm(start + width - 1)] - start);
        const auto& row = graph.rows[id];
        int previous = p[norm(start - 1)];
        return (row.ends[first] & bit(last))
            && (previous < 0 || (row.next & bit(norm(previous - start))));
    }

    void toggle_membership(int rank, int site) {
        for (int h = 0; h < width; ++h)
            memberships[norm(site - h)] ^= bit(rank);
    }

    bool inverse_windows(int depth, int used, int site) const {
        if (depth < 9)
            return true;
        for (int j = 0; j < n; ++j)
            if (!(possible_origins[depth][memberships[j]] & bit(j)))
                return false;
        for (int h = 0; h < width; ++h) {
            int start = norm(site - h);
            int arc = ((1023 << start) & all) | (1023 >> (n - start));
            if ((used & arc) == arc
                && !window(inverse, start, rotate_to_start(memberships[start], start)))
                return false;
        }
        return true;
    }

    bool common_suffix(int last, int ten, int start) const {
        if (last < 7)
            return false;
        if (is_arc[ten])
            return true;
        int shorter = ten;
        for (int j = max(0, start); j <= last-8; ++j) {
            shorter ^= bit(board[j]);
            if (is_arc[shorter])
                return true;
        }
        for (int j = start-1; j >= 0 && j >= start-3; --j) {
            ten |= bit(board[j]);
            if (is_arc[ten])
                return true;
        }
        return false;
    }

    static const TravelGains& travel_gains() {
        static const TravelGains gains;
        return gains;
    }

    bool neighbor_prefix(int i, int used, int site) const {
        const auto& gains = travel_gains();
        if (i >= 3 && gains.at(board, i-3) >= limit-26)
            return true;
        for (int k = 0; k < 4; ++k) {
            int start = norm(site-k);
            int arc = rotate_to_start(15, n-start);
            if ((used & arc) == arc && gains.at(inverse, start) >= limit-26)
                return true;
        }
        return false;
    }

    bool known_terminal(int spent) const {
        if (odd_neighbor) {
            const auto& gains = travel_gains();
            if (spent <= 28) // Independently certified even range in (637).
                return true;
            for (int j = 0; j < n; ++j)
                if (gains.at(board, j) >= spent-26 || gains.at(inverse, j) >= spent-26)
                    return true;
        }
        if (spent <= 20) // The earlier W >= 190 result, (573).
            return true;
        for (int b = 8; b <= 13; ++b) {
            int q = 0, seen = 0;
            for (int i = 0; i < n; ++i) {
                int v = norm(board[i]-b);
                q += abs(v-i) - __builtin_popcount(unsigned(seen >> (v+1)));
                seen |= bit(v);
            }
            if (b*(n-b)-q >= 100) // One score in (529) suffices for (628).
                return true;
        }
        for (int j = 0; j < n; ++j) {
            int m = 0;
            for (int h = 0; h < width; ++h) {
                m |= bit(board[norm(j+h)]);
                if (h >= 7 && is_arc[m])
                    return true;
            }
        }
        return false;
    }

    void visit(int i, int used, int recent, int spent, int parity) {
        ++visits[i];
        if (i == n) {
            if (parity != cap % 2)
                return;
            ++signed_leaves;
            if (!graph.escapes(board) || !graph.escapes(inverse))
                return;
            if (geometric && known_terminal(spent))
                return;
            ++chart_tests;
            if (!covered_sharp_board(board.data(), cap)) {
                ++unresolved;
                cout << "Open at cost " << spent;
                for (int v : board)
                    cout << ' ' << v;
                cout << endl;
            }
            return;
        }
        // The cyclic prefix lemma ensures that a translate obeys every limit.
        int allowance = limit * (i + 1) / n - spent;
        if (allowance < 0)
            return;
        int options = (all ^ used) & affordable[i][min(width, allowance)];
        for (int bits = options; bits; bits &= bits - 1) {
            int site = __builtin_ctz(unsigned(bits));
            int next = used | bit(site), price = spent + cost[i][site];
            if (price + least_completion[next] > limit)
                continue;
            board[i] = site;
            inverse[site] = i;
            int ten = recent | bit(site);
            int start = i + 1 - width;
            int shift = norm(site-i);
            ++frequency[shift];
            bool known = geometric && (frequency[shift] >= 12 || common_suffix(i, ten, start));
            if (odd_neighbor && !known)
                known = neighbor_prefix(i, next, site);
            if (!known && (start < 0 || window(board, start, rotate_to_start(ten, start)))) {
                toggle_membership(i, site);
                if (inverse_windows(i + 1, next, site)) {
                    int new_parity = parity ^ (__builtin_popcount(unsigned(used >> (site + 1))) & 1);
                    if (start >= 0)
                        ten ^= bit(board[start]);
                    visit(i + 1, next, ten, price, new_parity);
                }
                toggle_membership(i, site);
            }
            --frequency[shift];
            board[i] = -1;
            inverse[site] = -1;
        }
    }
};
}

#ifndef WRAPPED4_TRAVEL_WINDOWS_LIBRARY
int main(int argc, char** argv) {
    if (argc == 2 && string(argv[1]) == "--check-gains") {
        const TravelGains gains;
        uint64_t cases = 0;
        Board p{};
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
            for (int c = 0; c < n; ++c) for (int d = 0; d < n; ++d) {
                array<int,4> labels{a,b,c,d};
                if (__builtin_popcount(unsigned(bit(a)|bit(b)|bit(c)|bit(d))) != 4) continue;
                for (int start = 0; start < n; ++start) {
                    int original = 0, right = 0, left = 0;
                    for (int j = 0; j < 4; ++j) {
                        int v = norm(labels[j]+start);
                        int row = norm(start+j);
                        p[row] = v;
                        auto length = [v](int i) { int x=abs(v-i); return min(x,n-x); };
                        original += length(row);
                        right += length(norm(start+(j+1)%4));
                        left += length(norm(start+(j+3)%4));
                    }
                    if (gains.at(p,start) != max(right,left)-original)
                        throw runtime_error("Incorrect physical travel change");
                    ++cases;
                }
            }
        cout << "Verified both turns on " << cases << " ordered local configurations" << endl;
        return 0;
    }
    if (argc != 5 && (argc != 6 || (string(argv[5]) != "--plain" && string(argv[5]) != "--odd-neighbor"))) {
        cerr << "Expected signed graph, physical budget, cost limit, travel or deficit, and optional --plain or --odd-neighbor\n";
        return 2;
    }
    int cap = stoi(argv[2]), limit = stoi(argv[3]);
    string mode = argv[4];
    if ((cap != 37 && cap != 38) || limit < 0 || limit > 210
        || (mode != "travel" && mode != "deficit"))
        return 2;
    Graph graph(argv[1]);
    bool neighbor = argc == 6 && string(argv[5]) == "--odd-neighbor";
    if (neighbor && (cap != 38 || mode != "deficit" || limit <= 28 || limit > 32))
        return 2;
    TravelSearch search(graph, cap, limit, mode == "deficit",
                        neighbor || (cap == 37 && mode == "deficit" && argc == 5), neighbor);
    search.visit(0, 0, 0, 0, 0);
    cout << "Budget " << cap << ' ' << mode << " <= " << limit << " visits";
    for (auto v : search.visits)
        cout << ' ' << v;
    cout << " signed " << search.signed_leaves << " charts " << search.chart_tests
         << " unresolved " << search.unresolved << endl;
    return search.unresolved ? 1 : 0;
}
#endif
