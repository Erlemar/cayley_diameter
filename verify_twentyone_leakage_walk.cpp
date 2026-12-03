// Enumerate low-travel 21-site boards through their successive ten-rank masks.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"

bool covered_sharp_board(const int* labels, int cap);

#ifdef WRAPPED4_PRICE_PREFIXES
#include "twentyone_prefix_certificates.hpp"
#endif

namespace {
constexpr int width = 10, arc = (1 << width) - 1, grouped_depth = 16;
int size_of(int m) { return __builtin_popcount(unsigned(m)); }
int rotate_right(int m, int j) { return (m >> j) | ((m & (bit(j) - 1)) << (n-j)); }
int leaving(int m) { return width - size_of(m & arc); }

struct Origins {
    int any = 0, minimum = 0, within_one = 0;
    void absorb(const Origins& other) {
        any |= other.any;
        minimum |= other.minimum;
        within_one |= other.within_one;
    }
};

struct Walk {
    const Graph& graph;
    const int cap, bound, base, excess;
    Board board{}, inverse{}, groups{}, code{}, path{}, rank{}, origin{}, arcs{}, rank_sign{};
    vector<int> mask, weight, encoded = vector<int>(all + 1), decoded = vector<int>(all + 1);
    array<vector<Origins>, n + 1> projection;
    array<vector<unsigned char>, n + 1> walk_min;
    array<vector<unsigned char>, 2> assignment_min;
    array<Board, n> distance{};
    uint64_t roots = 0, visits = 0, terminals = 0, unresolved = 0, prefix_cuts = 0;

    Walk(const Graph& g, int budget, int limit)
        : graph(g), cap(budget), bound(limit), base(cap == 37 ? 5 : 6), excess(bound - n*base) {
        if (excess < 0 || excess >= n)
            throw runtime_error("The initial window must have the minimum leakage");
        board.fill(-1);
        inverse.fill(-1);
        Board time{};
        for (int t = 0; t < n; ++t) {
            origin[t] = width*t % n;
            rank[t] = norm(origin[t]-1);
            time[rank[t]] = t;
            for (int u = 0; u < t; ++u)
                rank_sign[t] ^= int(rank[u] > rank[t]);
            arcs[t] = rotate_right(arc, n-t);
            for (int j = 0; j < n; ++j)
                distance[t][j] = min(abs(j-t), n-abs(j-t));
        }
        for (int s = 1; s <= all; ++s) {
            int first = __builtin_ctz(unsigned(s)), rest = s & (s-1);
            encoded[s] = encoded[rest] | bit(time[first]);
            decoded[s] = decoded[rest] | bit(rank[first]);
        }
        for (int t = 0; t <= n; ++t)
            projection[t].resize(bit(t) * (t <= grouped_depth ? width+1 : 1));
        mask.resize(g.rows.size());
        weight.resize(g.rows.size());
        for (int m = 0; m <= all; ++m) {
            int id = g.index[m];
            if (id < 0)
                continue;
            mask[id] = m;
            weight[id] = leaving(m) - base;
            if (weight[id] < 0 || !g.rows[id].next)
                continue;
            for (int j = 0; j < n; ++j) {
                int physical = rotate_right(m, n-j), s = encoded[physical];
                int group = size_of(physical & arc);
                Origins seen;
                seen.any = bit(j);
                if (weight[id] == 0)
                    seen.minimum = bit(j);
                if (weight[id] <= 1)
                    seen.within_one = bit(j);
                projection[n][s].absorb(seen);
                projection[grouped_depth][(group << grouped_depth) + (s & (bit(grouped_depth)-1))].absorb(seen);
            }
        }
        for (int t = n-1; t >= 0; --t) {
            if (t == grouped_depth)
                continue;
            int blocks = t < grouped_depth ? width+1 : 1;
            for (int group = 0; group < blocks; ++group)
                for (int s = 0; s < bit(t); ++s) {
                    auto& entry = projection[t][(group << t) + s];
                    entry = projection[t+1][(group << (t+1)) + s];
                    entry.absorb(projection[t+1][(group << (t+1)) + s + bit(t)]);
                }
        }
        walk_min[0].resize(mask.size(), 0);
        for (int k = 1; k <= n; ++k) {
            walk_min[k].resize(mask.size(), 100);
            for (int id = 0; id < int(mask.size()); ++id) {
                if (weight[id] < 0)
                    continue;
                int best = 100;
                for (int sites = g.rows[id].next; sites; sites &= sites-1) {
                    int next = g.index[rotate_right(all ^ mask[id] ^ (sites & -sites), width)];
                    if (next >= 0)
                        best = min(best, int(walk_min[k-1][next]));
                }
                walk_min[k][id] = min(100, best+weight[id]);
            }
        }
        // Ranks in each of the two parts are assigned in decreasing order.
        for (int side = 0; side < 2; ++side) {
            auto& best = assignment_min[side];
            best.assign(all+1, 255);
            best[0] = 0;
            for (int s = 1; s <= all; ++s) {
                int k = size_of(s);
                if (k > (side ? n-width : width))
                    continue;
                int i = side*width+k-1;
                for (int bits = s; bits; bits &= bits-1) {
                    int v = __builtin_ctz(unsigned(bits));
                    best[s] = min(int(best[s]), distance[i][v]+best[s ^ bit(v)]);
                }
            }
        }
    }

    bool inverse_possible(int t) const {
        int required = 0;
        for (int j = 0; j < n; ++j) {
            int key = code[j] + (t <= grouped_depth ? groups[j]*bit(t) : 0);
            const auto& allowed = projection[t][key];
            if (!(allowed.any & bit(j)))
                return false;
            required += !(allowed.minimum & bit(j));
            required += !(allowed.within_one & bit(j));
            if (required > excess)
                return false;
        }
        return true;
    }

    bool inverse_endpoints(int used, int site) const {
        for (int h = 0; h < width; ++h) {
            int j = norm(site-h);
            if ((arcs[j] & used) != arcs[j])
                continue;
            int id = graph.index[rotate_right(decoded[code[j]], j)];
            if (id < 0)
                return false;
            const auto& window = graph.rows[id];
            int a = norm(inverse[j]-j), b = norm(inverse[norm(j+width-1)]-j);
            int previous = inverse[norm(j-1)];
            if (!(window.ends[a] & bit(b)) || (previous >= 0 && !(window.next & bit(norm(previous-j)))))
                return false;
        }
        return true;
    }

    void toggle(int site, int t) {
        for (int h = 0; h < width; ++h)
            code[norm(site-h)] ^= bit(t);
    }

    void search(int t, int id, int used, int spent, int travel, int sign, int root) {
        ++visits;
        if (t == n) {
            if (id != root || sign != cap%2)
                return;
            if (travel != spent+n*base || travel > bound)
                throw runtime_error("Mask leakage and labeled travel disagree");
            if (!graph.escapes(board) || !graph.escapes(inverse))
                return;
            ++terminals;
            if (!covered_sharp_board(board.data(), cap)) {
                ++unresolved;
                cout << "Open at travel " << travel;
                for (int v : board)
                    cout << ' ' << v;
                cout << endl;
            }
            return;
        }
        int next_price = spent+weight[id];
        if (n*next_price > excess*(t+1) || spent+walk_min[n-t][id] > excess)
            return;
        int remaining = all ^ used;
        if (travel + assignment_min[0][mask[root] & remaining]
                   + assignment_min[1][(all ^ mask[root]) & remaining] > bound)
            return;
#ifdef WRAPPED4_PRICE_PREFIXES
        if ((t == 7 || t == 10 || t == 13) && price_prefixes::covers(mask[root], board, cap)) {
            ++prefix_cuts;
            return;
        }
#endif
        int r = rank[t], o = origin[t];
        if (t >= 2 && !graph.rows[id].ends[norm(board[o]-o)])
            return;
        int part = r < width ? mask[root] : all ^ mask[root];
        int candidates = graph.rows[id].next & rotate_right(part & remaining, o);
        path[t] = id;
        for (int bits = candidates; bits; bits &= bits-1) {
            int e = __builtin_ctz(unsigned(bits)), site = norm(o+e);
            int next = graph.index[rotate_right(all ^ mask[id] ^ bit(e), width)];
            if (next < 0 || weight[next] < 0)
                continue;
            if (t >= 3) {
                int j = origin[t-1];
                if (!(graph.rows[path[t-1]].ends[norm(board[j]-j)] & bit(norm(site-j))))
                    continue;
            }
            board[r] = site;
            inverse[site] = r;
            toggle(site, t);
            if ((t < 3 || inverse_possible(t+1))
                && (t < 12 || inverse_endpoints(used | bit(site), site))) {
                int parity = rank_sign[t] ^ (size_of(used >> (site+1)) & 1);
                search(t+1, next, used | bit(site), next_price, travel+distance[r][site], sign ^ parity, root);
            }
            toggle(site, t);
            board[r] = -1;
            inverse[site] = -1;
        }
    }

    void run(int shard, int shards) {
        int index = 0;
        for (int id = 0; id < int(mask.size()); ++id) {
            if (weight[id] != 0 || !graph.rows[id].next)
                continue;
            if (index++ % shards != shard)
                continue;
            ++roots;
            for (int j = 0; j < n; ++j)
                groups[j] = size_of(mask[id] & arcs[j]);
            if (inverse_possible(0))
                search(0, id, 0, 0, 0, 0, id);
        }
        cout << "Budget " << cap << " travel <= " << bound << " roots " << roots
             << " visits " << visits << " prefix " << prefix_cuts << " charts " << terminals
             << " unresolved " << unresolved << endl;
    }
};
}

int main(int argc, char** argv) {
    if (argc != 6) {
        cerr << "Expected signed graph, budget, travel limit, zero-based shard and number of shards\n";
        return 2;
    }
    int cap = stoi(argv[2]), shard = stoi(argv[4]), shards = stoi(argv[5]);
    if ((cap != 37 && cap != 38) || shard < 0 || shard >= shards)
        return 2;
    Graph graph(argv[1]);
    Walk walk(graph, cap, stoi(argv[3]));
    walk.run(shard, shards);
    return walk.unresolved ? 1 : 0;
}
