// Certify stable rightward gatherings using the offset-zero twelve-site line table.
// Standard output is the allowance table consumed by verify_stable_plateau_rate.cpp.
#include "stable_order_rules.hpp"
#include <array>
#include <fstream>
#include <iostream>

namespace {
using wrapped4_stable::OrderRules;
using Word = std::array<int, 32>;
struct Position { int marks, index; };

class PlacementGraph {
    const OrderRules& rules;
    const int guards, tail_limit;
    const Census line{12};
    std::vector<unsigned char> line_distance;
    std::array<std::vector<unsigned char>, 8> solved;

    // Each directed edge is stored under its destination, for shortest paths
    // back to a proved allowance. The bottom three bits give its excess cost.
    int marks = 0;
    std::vector<int> first_edge, next_edge;
    std::vector<unsigned> edge_source;
    std::vector<unsigned char> cost;

    int index(int rank, int gaps, int tail, int k) const {
        return (rank * rules.powers[k-1] + gaps) * (tail_limit+1) + tail;
    }

    // Ignore an ordered prefix of blanks and any settled largest marks.
    // Sweep triples out of interior gaps. At the tail retain the largest
    // permitted representative of its residue that is actually available.
    Position compress(const Word& word, int n, int k) const {
        const int blanks = n-k;
        while (k && word[n-1] == n-1) { --k; --n; }
        if (!k) return {0, 0};
        int unused = (1<<k)-1, rank = 0, gaps = 0, gap = 0, seen = 0;
        for (int j = 0; j < n; ++j) {
            int mark = word[j]-blanks;
            if (mark < 0) { ++gap; continue; }
            if (seen) gaps = 3*gaps + gap%3;
            gap = 0;
            rank = rank*(k-seen) + __builtin_popcount(unsigned(unused & ((1<<mark)-1)));
            unused ^= 1<<mark;
            ++seen;
        }
        if (gap > tail_limit) gap = tail_limit - (tail_limit+3-gap%3)%3;
        return {k, index(rank, gaps, gap, k)};
    }

    void edge(int source, Position target, int waste) {
        if (target.marks < marks) {
            cost[source] = std::min<int>(cost[source], waste + solved[target.marks][target.index]);
        } else if (target.index != source) {
            edge_source.push_back((unsigned(source)<<3) + waste);
            next_edge.push_back(first_edge[target.index]);
            first_edge[target.index] = int(edge_source.size())-1;
        }
    }

    int padded_excess(const Word& word, int n, int area, bool trim = true) const {
        int lo = 0, hi = n;
        while (trim && lo < hi && word[lo] == lo) ++lo;
        while (trim && lo < hi && word[hi-1] == hi-1) --hi;
        if (hi-lo > 12) return 100;
        int worst = 0;
        for (int pad = 0; pad <= 12-(hi-lo); ++pad) {
            Order full(12);
            std::iota(full.begin(), full.end(), 0);
            for (int j = lo; j < hi; ++j) full[pad+j-lo] = pad+word[j]-lo;
            worst = std::max(worst, 3*int(line_distance[line.encode(full)])-area);
        }
        return worst;
    }

    void split_at_rank(int id, const Word& word, int n, int small) {
        Word high{}, low{};
        int next_blank = 0, low_size = 0, first_high = n-marks+small;
        for (int j = 0; j < n; ++j) {
            if (word[j] >= first_high) {
                high[j] = word[j];
            } else {
                high[j] = next_blank++;
                low[low_size++] = word[j];
            }
        }
        auto a = compress(high, n, marks-small), b = compress(low, low_size, small);
        cost[id] = std::min<int>(cost[id], solved[a.marks][a.index]+solved[b.marks][b.index]);
    }

    void add_turns(int id, const Word& word, int n) {
        const int blanks = n-marks;
        for (bool on_values : {false, true}) {
            Word order = word;
            if (on_values) for (int j = 0; j < n; ++j) order[word[j]] = j;
            // Relabeling four blank values always disturbs their order.
            const int first = on_values ? std::max(0, blanks-3) : 0;
            for (int at = first; at+4 <= n; ++at) for (int shift : {1, 3}) {
                int pivot = at + (shift == 1 ? 0 : 3), corrected = 0;
                for (int j = at; j < at+4; ++j) if (j != pivot)
                    corrected += shift == 1 ? order[pivot] > order[j] : order[pivot] < order[j];
                const int waste = 6-2*corrected;
                if (waste >= cost[id]) continue;
                Word child = word;
                for (int j = 0; j < 4; ++j) {
                    int from = at+(j+shift)%4, to = at+j;
                    if (on_values) child[order[from]] = to;
                    else child[to] = word[from];
                }
                int next_blank = 0;
                for (int j = 0; j < n; ++j) if (child[j] < blanks) {
                    if (child[j] != next_blank) break;
                    ++next_blank;
                }
                if (next_blank == blanks) edge(id, compress(child, n, marks), waste);
            }
        }
    }

    void relax_all() {
        std::array<std::vector<int>, 32> buckets;
        for (int i = 0; i < int(cost.size()); ++i) {
            if (cost[i] >= buckets.size()) throw std::runtime_error("missing seed");
            buckets[cost[i]].push_back(i);
        }
        for (int e = 0; e < int(buckets.size()); ++e) {
            auto& bucket = buckets[e];
            for (std::size_t j = 0; j < bucket.size(); ++j) {
                int dest = bucket[j];
                if (cost[dest] != e) continue;
                for (int h = first_edge[dest]; h != -1; h = next_edge[h]) {
                    int src = edge_source[h]>>3, candidate = e+(edge_source[h]&7);
                    if (candidate < cost[src]) {
                        cost[src] = candidate;
                        buckets[candidate].push_back(src);
                    }
                }
            }
        }
    }

public:
    PlacementGraph(const OrderRules& r, int g, const char* table)
        : rules(r), guards(g), tail_limit(g+2), line_distance(line.total) {
        std::ifstream f(table, std::ios::binary);
        if (!f.read(reinterpret_cast<char*>(line_distance.data()), line_distance.size()) || f.peek()!=EOF)
            throw std::runtime_error("expected the complete twelve-site line table");
        solved[0] = {0};
    }

    void build(int k, bool record_neighbors, bool either_direction=false, bool record_run=false) {
        marks = k;
        const int radix = rules.powers[k-1];
        int orders = 1;
        for (int j = 2; j <= k; ++j) orders *= j;
        const int states = orders*radix*(tail_limit+1);
        cost.assign(states, 100);
        first_edge.assign(states, -1);
        next_edge.clear();
        edge_source.clear();
        std::vector<std::uint16_t> codes(states);
        std::vector<unsigned char> masks(states), neighbors(record_neighbors ? states : 0);
        std::vector<unsigned char> short_oracle(states, 255);
        Order order(k);
        std::iota(order.begin(), order.end(), 0);
        std::vector<int> increasing_run(record_run ? orders : 0);
        int rank = 0;
        do {
            if (record_run) {
                std::array<int,8> position{};
                for (int j=0; j<k; ++j) position[order[j]]=j;
                int& run=increasing_run[rank];
                while (run+1<k && position[run]<position[run+1]) ++run;
            }
            int mask = k==1 ? 0 : k==2 ? int(order[0]==0)
                                      : wrapped4_stable::OrderedPlacements::last_mask(order);
            for (int layout = 0; layout < radix; ++layout) for (int tail = 0; tail <= tail_limit; ++tail) {
                std::array<int, 8> gaps{};
                gaps[k-1] = tail;
                int digits = layout;
                for (int j = k-2; j >= 0; --j) { gaps[j] = digits%3; digits /= 3; }
                const int blanks = std::accumulate(gaps.begin(), gaps.end(), 0);
                int area = 0, code = 0, after = 0;
                for (int j = k-1; j >= 0; --j) {
                    after += gaps[j];
                    int depth = after;
                    for (int t = j+1; t < k; ++t) depth += order[t] < order[j];
                    area += depth;
                    code += rules.powers[order[j]]*(depth%3);
                }
                Word word{};
                int n = 0, blank = 0;
                for (int j = 0; j < k; ++j) {
                    word[n++] = blanks+order[j];
                    for (int t = 0; t < gaps[j]; ++t) word[n++] = blank++;
                }
                int id = index(rank, layout, tail, k);
                codes[id] = code;
                masks[id] = mask;
                if (record_neighbors) {
                    std::array<int,3> pos{};
                    for (int j = 0; j < n; ++j)
                        if (word[j] >= blanks && word[j] < blanks+3) pos[word[j]-blanks] = j;
                    auto consecutive = [&](int a,int b) {
                        return b==a+1 || (either_direction && a==b+1);
                    };
                    neighbors[id] = (k >= 2 && consecutive(pos[0],pos[1]))
                                  + 2*(k >= 3 && consecutive(pos[1],pos[2]));
                }
                int local = padded_excess(word, n, area);
                if (n <= 12)
                    short_oracle[id] = word[0] == 0 || word[n-1] == n-1
                                     ? padded_excess(word, n, area, false) : local;
                cost[id] = std::min(local, rules.costs[k][code][mask]);
                for (int small = 1; small < k; ++small) split_at_rank(id, word, n, small);
                auto short_form = compress(word, n, k);
                edge(id, short_form, 0);
                if (short_form.marks < k) continue;
                if (tail >= 3) edge(id, {k,id-3}, 0);
                add_turns(id, word, n);
            }
            ++rank;
        } while (std::next_permutation(order.begin(), order.end()));
        relax_all();
        const int claims = record_neighbors ? 4 : 1;
        std::vector<std::array<int,16>> worst(rules.powers[k]);
        using RunPrices = std::array<std::array<int,8>,16>;
        std::vector<RunPrices> by_run(record_run ? rules.powers[k] : 0);
        for (int i = 0; i < states; ++i) {
            int sum = 0;
            for (int r = codes[i]; r; r/=3) sum += r%3;
            if ((cost[i]-2*sum)%6) throw std::runtime_error("wrong inversion residue");
            if (short_oracle[i] != 255 && cost[i] < short_oracle[i])
                throw std::runtime_error("a path undercut the exact twelve-site oracle");
            if (i%(tail_limit+1) < guards) continue;
            const int variants = k==1 ? 1 : k==2 ? 2 : 4;
            for (int mask = masks[i]; mask < 4; mask += variants) {
                for (int a = 0; a < claims; ++a) {
                    if (a && ((a & (variants-1)) & ~neighbors[i])) continue;
                    auto& v = worst[codes[i]][claims*mask+a];
                    v = std::max(v, int(cost[i]));
                    if (record_run) {
                        int run=increasing_run[i/(radix*(tail_limit+1))];
                        int& price=by_run[codes[i]][claims*mask+a][run];
                        price=std::max(price,int(cost[i]));
                    }
                }
            }
        }
        solved[k] = std::move(cost);
        std::cerr << k << " marks, " << states << " states, " << edge_source.size() << " edges\n";
        for (int code=0; code<rules.powers[k]; ++code) for (int mask=0; mask<4*claims; ++mask) {
            if (record_run) {
                for (int run=0; run<k; ++run)
                    std::cout<<k<<' '<<code<<' '<<mask<<' '<<run<<' '<<by_run[code][mask][run]<<'\n';
            } else {
                std::cout<<k<<' '<<code<<' '<<mask<<' '<<worst[code][mask]<<'\n';
            }
        }
    }
};
}

int main(int argc, char** argv) {
    const bool run = argc==4 && std::string(argv[3])=="run-neighbors";
    const bool both = run || (argc==4 && std::string(argv[3])=="both-neighbors");
    if (argc != 3 && (argc != 4 || (!both && std::string(argv[3]) != "neighbors"))) {
        std::cerr << "Usage: verify_stable_placement_paths GUARDS TABLE [neighbors|both-neighbors|run-neighbors]\n";
        return 2;
    }
    int guards = std::stoi(argv[1]);
    if (guards < 0 || guards > 6) throw std::runtime_error("guard count out of range");
    wrapped4_stable::ResidueBounds base("stable_residue_bounds.txt");
    OrderRules rules(base, "stable_order_rules.txt");
    PlacementGraph graph(rules, guards, argv[2]);
    for (int k = 1; k <= 7; ++k) graph.build(k, argc == 4, both, run);
}
