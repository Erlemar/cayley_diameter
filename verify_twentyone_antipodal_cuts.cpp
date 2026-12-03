// High-travel odd boards on 21 sites, using the clean-seam alternative.
// Link signed-hall-terminal.cpp from the two-ended source archive.
#define WRAPPED4_TRAVEL_WINDOWS_LIBRARY
#include "verify_twentyone_travel_windows.cpp"
#ifdef WRAPPED4_PRICE_PREFIXES
#include "twentyone_prefix_certificates.hpp"
#endif

namespace {
struct LinearCuts {
    TravelSearch& physical;
    const int offset, limit, initial, shard, shards;
    const bool equilateral;
    array<int, n> candidates{};
    array<Board, n> price{};
    vector<unsigned char> suffix = vector<unsigned char>(all+1, 255);
    uint64_t visits = 0, signed_boards = 0, charts = 0, priced = 0;

    LinearCuts(TravelSearch& p, int r, int bound, bool triple, int part, int parts)
        : physical(p), offset(r), limit(bound), initial(r == 10 ? 0 : n),
          shard(part), shards(parts), equilateral(triple) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                int v = j-i, u = v+r-10;
                if (u < -10 || u > 11)
                    continue;
                candidates[i] |= bit(j);
                price[i][j] = max(0, 2*v-(r == 10 ? 1 : 3));
            }
        suffix[all] = 0;
        for (int mask = all-1; mask >= 0; --mask) {
            int i = __builtin_popcount(unsigned(mask));
            bool clean = mask == bit(i)-1;
            if (equilateral ? clean != (i%7 == 0) : clean && i >= 1 && i <= 13)
                continue;
            if (i == 10 && physical.graph.index[rotate_to_start(mask, n-r)] < 0)
                continue;
            int best = 255;
            for (int possible = candidates[i] & ~mask; possible; possible &= possible-1) {
                int j = __builtin_ctz(unsigned(possible));
                best = min(best, price[i][j]+suffix[mask | bit(j)]);
            }
            suffix[mask] = best;
        }
    }

    void terminal(int spent) {
        ++signed_boards;
        auto& p = physical;
        int actual = 0;
        for (int i = 0; i < n; ++i) {
            int diff = abs(p.board[i]-i);
            actual += 10-min(diff, n-diff);
        }
        if (actual != spent || spent > limit)
            throw runtime_error("Incorrect antipodal price");
        if (!p.graph.escapes(p.board) || !p.graph.escapes(p.inverse) || p.known_terminal(spent))
            return;
        ++charts;
        if (!covered_sharp_board(p.board.data(), p.cap)) {
            cout << "Unresolved";
            for (int v : p.board) cout << ' ' << v;
            cout << endl;
            throw runtime_error("Unsorted antipodal board");
        }
    }

    void visit(int i, int used, int recent, int spent, int sign, int origin_mask) {
        if (i == 4 && shards > 1) {
            uint32_t prefix = 2166136261u;
            for (int k = 0; k < i; ++k)
                prefix = (prefix ^ uint32_t(physical.board[k]))*16777619u;
            if (int((prefix ^ (prefix >> 16)) % uint32_t(shards)) != shard)
                return;
        }
        ++visits;
#ifdef WRAPPED4_PRICE_PREFIXES
        if (i == 10)
            origin_mask = rotate_to_start(used, n-offset);
        if ((i == 10 || i == 13 || i == 16) && price_prefixes::covers(origin_mask, physical.board, physical.cap)) {
            ++priced;
            return;
        }
#endif
        if (i == n) {
            if (sign == physical.cap%2)
                terminal(spent);
            return;
        }
        auto& p = physical;
        for (int options = candidates[i] & ~used; options; options &= options-1) {
            int j = __builtin_ctz(unsigned(options)), next = used | bit(j);
            int paid = spent + price[i][j];
            if (paid+suffix[next] > limit)
                continue;
            int site = norm(j+offset), shift = norm(site-i), start = i+1-width, ten = recent | bit(site);
            p.board[i] = site;
            p.inverse[site] = i;
            ++p.frequency[shift];
            if (p.frequency[shift] < 12 && !p.common_suffix(i, ten, start)
                && (start < 0 || p.window(p.board, start, rotate_to_start(ten, start)))) {
                p.toggle_membership(i, site);
                if (p.inverse_windows(i+1, rotate_to_start(next, n-offset), site)) {
                    int inversions = __builtin_popcount(unsigned(used >> (j+1)));
                    if (start >= 0)
                        ten ^= bit(p.board[start]);
                    visit(i+1, next, ten, paid, sign ^ (inversions & 1), origin_mask);
                }
                p.toggle_membership(i, site);
            }
            --p.frequency[shift];
            p.board[i] = p.inverse[site] = -1;
        }
    }
};

// At positive travel n and no clean cut, the positive sources advance to
// the next positive source and the negative sources retreat to the preceding
// negative source. All other sites are fixed in the relative order.
void one_crossing(TravelSearch& p, int limit) {
    uint64_t candidates = 0, tested = 0, charts = 0;
    for (int outside = 1; outside <= all; ++outside) {
        if (__builtin_popcount(unsigned(outside)) > limit-n)
            continue;
        // Translate a nonpositive source to zero.
        if (!(outside & 1))
            continue;
        for (int negative = outside; negative; negative = (negative-1) & outside) {
            if (__builtin_popcount(unsigned(negative)) < 2)
                continue;
            Board relative{};
            iota(relative.begin(), relative.end(), 0);
            for (int i = 0; i < n; ++i) {
                int step = (outside & bit(i)) ? -1 : 1;
                int group = step == 1 ? all ^ outside : negative;
                if (!(group & bit(i)))
                    continue;
                int j = norm(i+step);
                while (!(group & bit(j)))
                    j = norm(j+step);
                relative[i] = j;
            }
            for (int r : {9, 10}) {
                int deficit = 0, sign = 0, used = 0;
                ++candidates;
                Board freq{};
                for (int i = 0; i < n; ++i) {
                    int site = norm(relative[i]+r);
                    p.board[i] = site;
                    p.inverse[site] = i;
                    int d = abs(site-i);
                    deficit += 10-min(d, n-d);
                    sign ^= __builtin_popcount(unsigned(used >> (site+1))) & 1;
                    used |= bit(site);
                    ++freq[norm(site-i)];
                }
                if (deficit > limit || sign != p.cap%2 || *max_element(freq.begin(),freq.end()) >= 12)
                    continue;
                ++tested;
                if (!p.graph.escapes(p.board) || !p.graph.escapes(p.inverse) || p.known_terminal(deficit))
                    continue;
                ++charts;
                if (!covered_sharp_board(p.board.data(), p.cap))
                    throw runtime_error("Unsorted two-cycle board");
            }
        }
    }
    cout << "All seams crossed candidates " << candidates << " tested " << tested
         << " charts " << charts << " unresolved 0" << endl;
}
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 6) {
        cerr << "Expected signed graph, budget, deficit 21 through 26, and optional shard/count\n";
        return 2;
    }
    int cap = stoi(argv[2]), limit = stoi(argv[3]);
    int shard = argc == 6 ? stoi(argv[4]) : 0, shards = argc == 6 ? stoi(argv[5]) : 1;
    if ((cap != 37 && cap != 38) || limit < 21 || limit > 26 || shard < 0 || shard >= shards)
        return 2;
    Graph graph(argv[1]);
    TravelSearch p(graph, cap, limit, true, true);
    for (int r : {9, 10}) for (bool triple : {false, true}) {
        LinearCuts census(p, r, limit, triple, shard, shards);
        if (census.initial+census.suffix[0] <= limit)
            census.visit(0, 0, 0, census.initial, 0, 0);
        cout << "Offset " << r << " triple " << triple << " visits " << census.visits
             << " prefix " << census.priced << " signed " << census.signed_boards << " charts " << census.charts
             << " unresolved 0" << endl;
    }
    if (limit == 26 && shard == 0)
        one_crossing(p, limit);
}
