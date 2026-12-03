// Stable placement of prescribed labels on a line of at least twelve sites.
#pragma once
#include "two_cut_census.hpp"
#include <array>

namespace wrapped4_batch {
inline int inversions(const Order& v) {
    int count = 0;
    for (int j = 0; j < int(v.size()); ++j)
        for (int i = 0; i < j; ++i) count += v[i] > v[j];
    return count;
}

struct LocalCosts {
    static constexpr int width = 9, max_batch = 6;
    std::array<std::vector<unsigned char>, max_batch + 1> excess;

    LocalCosts() {
        Census graph(width);
        Order identity(width);
        std::iota(identity.begin(), identity.end(), 0);
        const State root = graph.encode(identity);
        std::vector<unsigned char> distance(graph.total, 255);
        std::vector<State> queue{root};
        distance[root] = 0;
        for (std::size_t i = 0; i < queue.size(); ++i) {
            const State from = queue[i];
            graph.neighbors(from, [&](State to) {
                if (distance[to] == 255) {
                    distance[to] = distance[from] + 1;
                    queue.push_back(to);
                }
                return false;
            });
        }
        if (queue.size() != 362880) throw std::logic_error("Incomplete nine-site BFS");

        for (int k = 1; k <= max_batch; ++k) {
            int patterns = 1;
            for (int i = 0; i < k; ++i) patterns *= 3;
            Order marks(k);
            std::iota(marks.begin(), marks.end(), 0);
            do {
                for (int code = 0; code < patterns; ++code) {
                    int size = k, digits = code;
                    Order gaps(k);
                    for (int& gap : gaps) {
                        gap = digits % 3;
                        digits /= 3;
                        size += gap;
                    }
                    Order terminal;
                    int blank = 0;
                    for (int i = 0; i < k; ++i) {
                        terminal.push_back(size - k + marks[i]);
                        for (int j = 0; j < gaps[i]; ++j) terminal.push_back(blank++);
                    }
                    const int length = inversions(terminal);
                    // The six-label stable-placement lemma gives 14 at all widths.
                    // The excess is 2*length modulo six by generator parity.
                    int bound = 14 - (14 - 2 * (length % 3)) % 6;
                    if (size <= width) {
                        int worst = 0;
                        for (int left = 0; left <= width - size; ++left) {
                            Order padded = identity;
                            for (int j = 0; j < size; ++j) padded[left + j] = left + terminal[j];
                            worst = std::max(worst, 3 * int(distance[graph.encode(padded)]) - length);
                        }
                        bound = std::min(bound, worst);
                    }
                    excess[k].push_back(static_cast<unsigned char>(bound));
                }
            } while (std::next_permutation(marks.begin(), marks.end()));
        }
    }

    // Source positions in the order required at the left end. Source positions
    // fit a 64-bit mask in this implementation. The cost returned is 3J-I.
    int gather_excess(const int* positions, int count) const {
        std::array<int, 65> best;
        best.fill(10000);
        best[0] = 0;
        std::uint64_t removed = 0;
        for (int start = 0; start < count; ++start) {
            int sites[max_batch], ranks[max_batch];
            for (int k = 1; k <= std::min(max_batch, count - start); ++k) {
                const int site = positions[start + k - 1];
                int at = k - 1;
                while (at && sites[at - 1] < site) {
                    sites[at] = sites[at - 1];
                    ranks[at] = ranks[at - 1];
                    --at;
                }
                sites[at] = site;
                ranks[at] = k - 1;
                int rank = 0, gap_code = 0, power = 1;
                // View the source backwards, turning a left gathering into a right gathering.
                for (int i = 0; i < k; ++i) {
                    const int next = i + 1 < k ? sites[i + 1] : -1;
                    const auto between = (std::uint64_t(1) << sites[i]) -
                                         (std::uint64_t(1) << (next + 1));
                    const int gap = sites[i] - next - 1 - __builtin_popcountll(between & removed);
                    gap_code += power * (gap % 3);
                    power *= 3;
                    int smaller = 0;
                    for (int j = i + 1; j < k; ++j) smaller += ranks[j] > ranks[i];
                    rank = rank * (k - i) + smaller;
                }
                const int waste = excess[k][rank * power + gap_code];
                best[start + k] = std::min(best[start + k], best[start] + waste);
            }
            removed |= std::uint64_t(1) << positions[start];
        }
        return best[count];
    }
};
}  // namespace wrapped4_batch
