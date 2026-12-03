// Certify shifted products of three seven-site permutations by splitting the middle block.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"
#include <random>

namespace septet {
constexpr int orders = 5040;
struct Mid {
    int first, rest, distance;
};
using Seven = std::array<Byte, 7>;
// A cached short table is only a hint. Each price used below must have
// a generator path descending to the specified cyclic root.
struct ShortProfiles {
    Census graph;
    std::array<Bits, 6> dist;
    std::array<std::vector<bool>, 6> witnessed;
    ShortProfiles(int width, const char *directory) : graph(width) {
        for (int cut = 0; cut <= width / 2; ++cut) {
            auto file = std::string(directory) + "/w4_port_" + std::to_string(width) + "_" +
                        std::to_string(cut) + ".bin";
            std::ifstream in(file, std::ios::binary);
            if (in) {
                dist[cut].resize(graph.total);
                in.read(reinterpret_cast<char *>(dist[cut].data()), graph.total);
                require(in.gcount() == graph.total && in.peek() == EOF, "Incomplete local table: " + file);
            } else {
                dist[cut] = graph.explore(cut);
            }
            Order root(width);
            for (int i = 0; i < width; ++i)
                root[i] = (i + cut) % width;
            State root_index = graph.encode(root);
            require(dist[cut][root_index] == 0, "Incorrect local root");
            witnessed[cut].assign(graph.total, false);
            witnessed[cut][root_index] = true;
        }
    }
    int checked(int cut, State start) {
        State current = start;
        std::vector<State> chain;
        while (!witnessed[cut][current]) {
            int cost = dist[cut][current];
            require(cost > 0 && cost < 255, "Local price does not reach its root");
            chain.push_back(current);
            bool found = graph.neighbors(current, [&](State next) {
                if (dist[cut][next] + 1 != cost)
                    return false;
                current = next;
                return true;
            });
            require(found, "Local price lacks a decreasing generator");
        }
        for (auto v : chain)
            witnessed[cut][v] = true;
        return dist[cut][start];
    }
    Cost price(const Board &x) {
        State state = graph.encode(Order(x.begin(), x.begin() + graph.n)), inv = graph.inverse(state);
        Cost row{};
        for (int i = 0; i <= graph.n; ++i)
            row[i] = i <= graph.n / 2 ? checked(i, inv) : checked(graph.n - i, state);
        return row;
    }
};
struct Table {
    std::array<Seven, orders> order;
    std::array<std::array<int, orders>, 4> transform{};
    std::array<int, orders> sign{};
    std::array<Mid, orders> mid{};
    std::array<std::array<std::uint16_t, 8>, orders> neighbors{};
    std::vector<int> split_ready;
    std::vector<std::array<int, 3>> split_three;
    std::array<std::vector<Cost>, 6> head_three;
    std::array<std::vector<Cost>, 24> tail_four;
    std::array<Cost, 21> toll_three{};

    std::array<std::vector<Cost>, 2> left;
    std::array<std::vector<Cost>, 120> right;
    std::array<Cost, 21> toll{};
    Table(const char *dir) {
        Child nine(9, dir), twelve(12, dir);
        ShortProfiles ten(10, dir), eleven(11, dir);
        for (auto &row : head_three)
            row.resize(orders);
        for (auto &row : tail_four)
            row.resize(orders);
        std::array<Order, 128> path;
        std::vector<int> queue{3};
        auto turn = [](Seven p, int g) {
            Seven v = p;
            for (int j = 0; j < 4; ++j)
                v[std::abs(g) - 1 + j] = p[std::abs(g) - 1 + (j + (g > 0 ? 1 : 3)) % 4];
            return v;
        };
        for (int q = 0; q < int(queue.size()); ++q) {
            int m = queue[q];
            for (int i = 0; i <= 3; ++i)
                for (int dir : {1, -1}) {
                    int val = (m >> i) & 15;
                    int next =
                        (m & ~(15 << i)) |
                        ((dir > 0 ? ((val >> 1) | ((val & 1) << 3)) : (((val << 1) & 15) | (val >> 3)))
                         << i);
                    if (next == 3 || !path[next].empty())
                        continue;
                    path[next] = path[m];
                    path[next].insert(path[next].begin(), -dir * (i + 1));
                    queue.push_back(next);
                }
        }
        require(queue.size() == 21, "Incomplete two-label placements");
        Seven p{};
        std::iota(p.begin(), p.end(), 0);
        int ix = 0;
        for (auto &row : left)
            row.resize(orders);
        for (auto &row : right)
            row.resize(orders);
        do {
            order[ix] = p;
            for (int i = 0; i < 7; ++i)
                for (int j = 0; j < i; ++j)
                    sign[ix] ^= p[j] > p[i];
            int mask = 0;
            for (int i = 0; i < 7; ++i)
                if (p[i] < 2)
                    mask |= 1 << i;
            auto v = p;
            for (int g : path[mask])
                v = turn(v, g);
            require(v[0] < 2 && v[1] < 2, "Gather missed one of two labels");
            // The left group is the complete preceding block followed by these
            // two labels. The right group is the other five and the following block.
            mid[ix] = {v[0], rank_order(Order(v.begin() + 2, v.end())), int(path[mask].size())};
            if (mask == 3)
                split_ready.push_back(ix);
            for (int i = 0; i < 4; ++i)
                for (int d = 0; d < 2; ++d) {
                    auto next = turn(p, (d ? -1 : 1) * (i + 1));
                    neighbors[ix][2 * i + d] = rank_order(Order(next.begin(), next.end()));
                }
            if (p[0] < 3 && p[1] < 3 && p[2] < 3)
                split_three.push_back({ix, rank_order(Order(p.begin(), p.begin() + 3)),
                                       rank_order(Order(p.begin() + 3, p.end()))});
            for (int m : {3, 4}) {
                Order small(m);
                std::iota(small.begin(), small.end(), 0);
                int k = 0;
                do {
                    Board x{};
                    if (m == 3) {
                        std::copy(p.begin(), p.end(), x.begin());
                        for (int i = 0; i < 3; ++i)
                            x[7 + i] = 7 + small[i];
                        head_three[k++][ix] = ten.price(x);
                    } else {
                        for (int i = 0; i < 4; ++i)
                            x[i] = small[i];
                        for (int i = 0; i < 7; ++i)
                            x[4 + i] = 4 + p[i];
                        tail_four[k++][ix] = eleven.price(x);
                    }
                } while (std::next_permutation(small.begin(), small.end()));
            }
            for (int inv : {0, 1})
                for (int mir : {0, 1}) {
                    Order x(7);
                    for (int i = 0; i < 7; ++i) {
                        int k = mir ? 6 - i : i, j = mir ? 6 - p[i] : p[i];
                        if (inv)
                            x[j] = k;
                        else
                            x[k] = j;
                    }
                    transform[inv + 2 * mir][ix] = rank_order(x);
                }
            for (int parity : {0, 1}) {
                Board x{};
                for (int i = 0; i < 7; ++i)
                    x[i] = p[i];
                x[7] = 7 + parity;
                x[8] = 8 - parity;
                left[parity][ix] = nine.profile(x.data());
            }
            Seven five{};
            std::iota(five.begin(), five.begin() + 5, 0);
            int j = 0;
            do {
                Board x{};
                for (int i = 0; i < 5; ++i)
                    x[i] = five[i];
                for (int i = 0; i < 7; ++i)
                    x[5 + i] = 5 + p[i];
                right[j++][ix] = twelve.profile(x.data());
            } while (std::next_permutation(five.begin(), five.begin() + 5));
            ++ix;
        } while (std::next_permutation(p.begin(), p.end()));
        for (int s = 0; s < 21; ++s)
            for (int i = std::max(0, s - 12); i <= std::min(9, s); ++i)
                toll[s][i] = rectangle(9 - i, s - i) + rectangle(i, 12 - s + i);
        require(split_ready.size() == 240 && split_three.size() == 144,
                "Incorrect number of split-ready orders");
        for (int s = 0; s < 21; ++s)
            for (int i = std::max(0, s - 11); i <= std::min(10, s); ++i)
                toll_three[s][i] = rectangle(10 - i, s - i) + rectangle(i, 11 - s + i);
    }

    using Domain = std::vector<int>;
    struct Envelope {
        std::array<Cost, 2> left{};
        std::array<Cost, 120> right{};
        std::array<Cost, 6> three{};
        std::array<Cost, 24> four{};
    };
    Envelope combine(const Domain &d, int variant) const {
        Envelope e{};
        for (int u : d) {
            int v = transform[variant][u];
            for (int t = 0; t < 6; ++t)
                for (int k = 0; k <= 10; ++k)
                    e.three[t][k] = std::max(e.three[t][k], head_three[t][v][k]);
            for (int t = 0; t < 24; ++t)
                for (int k = 0; k <= 11; ++k)
                    e.four[t][k] = std::max(e.four[t][k], tail_four[t][v][k]);
            for (int t = 0; t < 2; ++t)
                for (int k = 0; k <= 9; ++k)
                    e.left[t][k] = std::max(e.left[t][k], left[t][v][k]);
            for (int t = 0; t < 120; ++t)
                for (int k = 0; k <= 12; ++k)
                    e.right[t][k] = std::max(e.right[t][k], right[t][v][k]);
        }
        return e;
    }
    bool wins(const Cost &l, const Cost &r, int offset, int g, int cap) const {
        for (int i = std::max(0, offset - 12); i <= std::min(9, offset); ++i)
            if (l[i] + r[offset - i] + toll[offset][i] + g <= cap)
                return true;
        return false;
    }
    // Every path from a middle order to one of the 2!5! split-ready
    // orders is a preparation contained in that seven-site block.
    std::array<Byte, orders> middle_prices(const Envelope &l, const Envelope &r, int offset, int cap) const {
        std::array<Byte, orders> price;
        price.fill(255);
        std::array<std::vector<int>, 39> levels;
        for (int v : split_ready) {
            const auto m = mid[v];
            int seed = 255;
            for (int i = std::max(0, offset - 12); i <= std::min(9, offset); ++i)
                seed = std::min(seed, l.left[m.first][i] + r.right[m.rest][offset - i] + toll[offset][i]);
            if (seed <= cap) {
                price[v] = seed;
                levels[seed].push_back(v);
            }
        }
        for (auto [v, a, b] : split_three) {
            int seed = 255;
            for (int i = std::max(0, offset - 11); i <= std::min(10, offset); ++i)
                seed = std::min(seed, l.three[a][i] + r.four[b][offset - i] + toll_three[offset][i]);
            if (seed <= cap && seed < price[v]) {
                price[v] = seed;
                levels[seed].push_back(v);
            }
        }
        for (int cost = 0; cost < cap; ++cost) {
            for (int v : levels[cost]) {
                if (price[v] < cost)
                    continue;
                for (int u : neighbors[v]) {
                    if (price[u] <= cost + 1)
                        continue;
                    price[u] = cost + 1;
                    levels[cost + 1].push_back(u);
                }
            }
        }
        return price;
    }
    // With both neighbor profiles replaced by componentwise maxima, a
    // successful cut discharges the entire product with this middle order.
    bool remove(std::array<Domain, 3> &d, int offset, int cap) const {
        bool change = false;
        for (int variant = 0; variant < 4; ++variant) {
            int s = (variant == 1 || variant == 2) ? (21 - offset) % 21 : offset;
            for (int b = 0; b < 3; ++b) {
                int a = (b + (variant >= 2 ? 1 : 2)) % 3, c = 3 - a - b;
                auto l = combine(d[a], variant), r = combine(d[c], variant);
                auto price = middle_prices(l, r, s, cap);
                Domain retained;
                for (int u : d[b]) {
                    if (price[transform[variant][u]] > cap)
                        retained.push_back(u);
                }
                if (retained.size() < d[b].size()) {
                    d[b].swap(retained);
                    change = true;
                }
                if (d[b].empty())
                    return change;
            }
        }
        return change;
    }
    std::array<std::uint64_t, 9> totals{};
    const travel::MaskPrices *masks = nullptr;
    const Charts *charts = nullptr;
    bool direct(const std::array<int, 3> &order_ids, int offset, int cap) const {
        for (int variant = 0; variant < 4; ++variant) {
            int s = (variant == 1 || variant == 2) ? (21 - offset) % 21 : offset;
            for (int b = 0; b < 3; ++b) {
                int a = (b + (variant >= 2 ? 1 : 2)) % 3, c = 3 - a - b;
                auto m = mid[transform[variant][order_ids[b]]];
                if (wins(left[m.first][transform[variant][order_ids[a]]],
                         right[m.rest][transform[variant][order_ids[c]]], s, m.distance, cap))
                    return true;
            }
        }
        return false;
    }
    // Removed rectangles and singleton checks partition the sign class.
    void solve(std::array<Domain, 3> d, int offset, int cap) {
        auto volume = [&]() { return std::uint64_t(d[0].size()) * d[1].size() * d[2].size(); };
        ++totals[0];
        auto before = volume();
        while (volume() && remove(d, offset, cap)) {
        }
        auto after = volume();
        totals[1] += before - after;
        if (!after)
            return;
        if (after > 250000) {
            int k = int(std::max_element(d.begin(), d.end(),
                                         [](const auto &v, const auto &w) { return v.size() < w.size(); }) -
                        d.begin());
            Domain other(d[k].begin() + d[k].size() / 2, d[k].end());
            d[k].resize(d[k].size() - other.size());
            solve(d, offset, cap);
            d[k].swap(other);
            solve(d, offset, cap);
            return;
        }
        for (int a : d[0])
            for (int b : d[1])
                for (int c : d[2]) {
                    if (direct({a, b, c}, offset, cap)) {
                        ++totals[2];
                        continue;
                    }
                    Board x{};
                    std::array<int, 3> ids{a, b, c};
                    for (int i = 0; i < 21; ++i)
                        x[i] = (7 * (i / 7) + order[ids[i / 7]][i % 7] + offset) % 21;
                    auto method = travel::cover(x, cap, *masks, *charts, true);
                    if (method != travel::Method::open) {
                        ++totals[3 + int(method)];
                        continue;
                    }
                    if (reversals::extend(x, cap, *masks, *charts, 2))
                        ++totals[6];
                    else if (reversals::extend(x, cap, *masks, *charts, 3))
                        ++totals[7];
                    else {
                        if (totals[8] < 10) {
                            std::cout << "Retained";
                            for (int v : x)
                                std::cout << ' ' << v;
                            std::cout << std::endl;
                        }
                        ++totals[8];
                    }
                }
    }
    void certify(int offset, int cap) {
        for (int odd = cap % 2; odd <= 3; odd += 2) {
            std::array<Domain, 3> d;
            for (int b = 0; b < 3; ++b)
                for (int i = 0; i < orders; ++i)
                    if (sign[i] == (b < odd))
                        d[b].push_back(i);
            totals = {};
            solve(d, offset, cap);
            require(std::accumulate(totals.begin() + 1, totals.end(), std::uint64_t(0)) ==
                        std::uint64_t(2520) * 2520 * 2520,
                    "Incomplete product");
            std::cout << "Complete offset " << offset << " budget " << cap << " odd bins " << odd
                      << " counts";
            for (auto v : totals)
                std::cout << ' ' << v;
            std::cout << std::endl;
            require(totals[8] == 0, "Uncertified board");
        }
    }
    Order preparation(int start, int target) const {
        std::array<int, orders> parent, step{};
        parent.fill(-1);
        parent[target] = target;
        std::vector<int> queue{target};
        for (std::size_t j = 0; parent[start] < 0 && j < queue.size(); ++j) {
            int v = queue[j];
            for (int d = 0; d < 8; ++d) {
                int u = neighbors[v][d];
                if (parent[u] >= 0)
                    continue;
                parent[u] = v;
                step[u] = (d % 2 ? 1 : -1) * (d / 2 + 1);
                queue.push_back(u);
            }
        }
        require(parent[start] >= 0, "No seven-site preparation");
        Order word;
        for (int v = start; v != target; v = parent[v])
            word.push_back(step[v]);
        return word;
    }
    void samples(const char *directory) const {
        Child nine(9, directory), twelve(12, directory);
        ShortProfiles ten(10, directory), eleven(11, directory);
        std::mt19937 generator(732115);
        auto emit = [](const Order &word) {
            std::cout << ' ' << word.size();
            for (int g : word)
                std::cout << ' ' << g;
        };
        auto local_word = [](const Child &child, const Order &p, int k) {
            return child.graph.recover(p, [&](State id) {
                int w = child.graph.n;
                return k <= w / 2 ? child.radius[k][id] : child.radius[w - k][child.graph.inverse(id)];
            });
        };
        auto short_word = [](ShortProfiles &child, const Order &p, int k) {
            return child.graph.recover(p, [&](State id) {
                int w = child.graph.n;
                return k <= w / 2 ? child.checked(k, id) : child.checked(w - k, child.graph.inverse(id));
            });
        };
        for (int index = 0; index < 168; ++index) {
            int offset = index % 21, head = 2 + (index / 21) % 2;
            std::array<Seven, 3> local{};
            std::array<int, 3> ids{};
            for (int b = 0; b < 3; ++b) {
                ids[b] = generator() % orders;
                local[b] = order[ids[b]];
            }
            int target = head == 2 ? split_ready[generator() % split_ready.size()]
                                   : split_three[generator() % split_three.size()][0];
            auto word = preparation(ids[1], target);
            auto middle = order[target];
            Order a(local[0].begin(), local[0].end()), b;
            for (int i = 0; i < head; ++i)
                a.push_back(7 + middle[i]);
            for (int i = head; i < 7; ++i)
                b.push_back(middle[i] - head);
            for (int v : local[2])
                b.push_back(7 - head + v);
            int low = std::max(0, offset - int(b.size())), high = std::min(int(a.size()), offset);
            int pick = low + generator() % (high - low + 1);
            auto first = head == 2 ? local_word(nine, a, pick) : short_word(ten, a, pick);
            auto second =
                head == 2 ? local_word(twelve, b, offset - pick) : short_word(eleven, b, offset - pick);
            int prefix = rank_order(Order(middle.begin(), middle.begin() + head));
            int suffix = rank_order(Order(middle.begin() + head, middle.end()));
            int local_price =
                head == 2 ? left[prefix][ids[0]][pick] + right[suffix][ids[2]][offset - pick]
                          : head_three[prefix][ids[0]][pick] + tail_four[suffix][ids[2]][offset - pick];
            int price =
                int(word.size()) + local_price + (head == 2 ? toll[offset][pick] : toll_three[offset][pick]);
            std::cout << "Sample " << offset << ' ' << head << ' ' << pick << ' ' << price;
            for (auto p : local)
                for (int v : p)
                    std::cout << ' ' << v;
            emit(word);
            emit(first.first);
            emit(first.second);
            emit(second.first);
            emit(second.second);
            std::cout << '\n';
        }
    }
};
} // namespace septet
int main(int argc, char **argv) {
    if (argc == 3 && std::string(argv[1]) == "--samples") {
        septet::Table table(argv[2]);
        table.samples(argv[2]);
        return 0;
    }
    require(argc == 6, "Pass profiles, tables, first offset, last offset, and signed budget");
    int first = std::stoi(argv[3]), last = std::stoi(argv[4]), cap = std::stoi(argv[5]);
    require(first >= 0 && first <= last && last <= 10 && cap >= 34 && cap <= 38,
            "Invalid offset or signed budget");
    septet::Table table(argv[2]);
    auto masks = short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]), argv[2]);
    table.masks = &masks;
    table.charts = &charts;
    for (int e = first; e <= last; ++e)
        table.certify(e, cap);
}
