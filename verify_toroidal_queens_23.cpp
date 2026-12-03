// Verify the 23-site physical bound by exact cover and an 11+12 sorting word.
#include "two_cut_census.hpp"
#include <array>
#include <filesystem>
#include <fstream>
#include <limits>

namespace {
constexpr int sites = 23, half = sites / 2, budget = 45;
using Mask = std::uint32_t;
using Byte = unsigned char;
using Board = std::array<Byte, sites>;
constexpr Mask full = (1u << sites) - 1;

constexpr int residue(int x) { return (x + 2 * sites) % sites; }
Mask bit(int x) { return 1u << x; }
Mask rotate(Mask m, int offset) {
    return ((m << offset) & full) | (m >> (sites - offset));
}

struct Line {
    Census graph;
    std::vector<int> low, high;
    std::vector<Byte> prices;
    std::vector<bool> witnessed;

    static std::vector<int> half_ranks(const SmallOrders& half_orders) {
        std::vector<int> lookup(1u << (3 * half_orders.orders.front().size()));
        for (int r = 0; r < half_orders.size; ++r) {
            int key = 0;
            for (int v : half_orders.orders[r]) key = 8 * key + v;
            lookup[key] = r;
        }
        return lookup;
    }

    Line(int width, const std::filesystem::path& directory) :
        graph(width), low(half_ranks(graph.low)), high(half_ranks(graph.high)),
        witnessed(graph.total, false) {
        auto file = directory / ("w4_port_" + std::to_string(width) + "_0.bin");
        if (std::filesystem::exists(file)) {
            std::ifstream input(file, std::ios::binary);
            prices.resize(graph.total);
            input.read(reinterpret_cast<char*>(prices.data()), graph.total);
            if (!input || input.peek() != EOF) throw std::runtime_error("Invalid line table " + file.string());
        } else {
            prices = graph.explore(0);
        }
        Order identity(width);
        std::iota(identity.begin(), identity.end(), 0);
        State root = graph.encode(identity);
        if (prices[root] != 0) throw std::runtime_error("Incorrect line root");
        witnessed[root] = true;
    }

    State encode(const Byte* order) const {
        int a = 0, b = 0, mask = 0;
        for (int i = 0; i < graph.n; ++i) {
            int v = order[i];
            if (v < graph.split) {
                a = 8 * a + v;
                mask |= 1 << i;
            } else {
                b = 8 * b + v - graph.split;
            }
        }
        return State(graph.mask_index[mask]) * graph.chunk + low[a] * graph.high.size + high[b];
    }

    // Prices are just hints until actual descending generators reach the known root.
    void witness(State id) {
        std::array<State, 255> chain;
        int length = 0;
        while (!witnessed[id]) {
            int price = prices[id];
            if (price == 0 || price == 255) throw std::runtime_error("Unwitnessed line price");
            chain[length++] = id;
            bool found = graph.neighbors(id, [&](State next) {
                if (prices[next] + 1 != price) return false;
                id = next;
                return true;
            });
            if (!found) throw std::runtime_error("Missing descending line turn");
        }
        while (length) witnessed[chain[--length]] = true;
    }
};

struct HalfSort {
    Line first, second;
    std::vector<Byte> distance;
    std::vector<Board> destination;

    explicit HalfSort(const std::filesystem::path& directory) :
        first(half, directory), second(sites-half, directory),
        distance(1u << sites, 255), destination(1u << sites) {
        Mask root = bit(half) - 1;
        distance[root] = 0;
        std::iota(destination[root].begin(), destination[root].end(), 0);
        std::vector<Mask> queue{root};
        for (std::size_t index = 0; index < queue.size(); ++index) {
            Mask parent = queue[index];
            for (int start = 0; start < sites; ++start) {
                int bits = rotate(parent, residue(-start)) & 15;
                for (int direction : {1, 3}) {
                    int turned = direction == 1 ? (bits >> 1) | (bits << 3) : (bits << 1) | (bits >> 3);
                    Mask child = parent ^ rotate((turned & 15) ^ bits, start);
                    if (distance[child] != 255) continue;
                    distance[child] = distance[parent] + 1;
                    destination[child] = destination[parent];
                    for (int j = 0; j < 4; ++j)
                        destination[child][(start+j) % sites] = destination[parent][(start+(j+direction)%4) % sites];
                    queue.push_back(child);
                }
            }
        }
        if (queue.size() != 1352078) throw std::runtime_error("Incomplete binary graph");
        for (Mask m : queue) {
            Mask occupied = 0, slots = 0;
            for (int i = 0; i < sites; ++i) {
                Mask slot = bit(destination[m][i]);
                slots |= slot;
                if (m & bit(i)) occupied |= slot;
            }
            if (occupied != root || slots != full) throw std::runtime_error("Incorrect transport");
        }
    }

    bool fits(const Board& p, int cap) {
        Board pos{};
        for (int i = 0; i < sites; ++i) pos[p[i]] = i;
        Mask window = 0;
        for (int v = 0; v < half; ++v) window |= bit(pos[v]);
        for (int origin = 0; origin < sites; ++origin) {
            Mask m = rotate(window, residue(-origin));
            Board order{};
            for (int i = 0; i < sites; ++i) {
                int slot = destination[m][i];
                int v = residue(p[(origin+i) % sites]-origin);
                order[slot] = v - (slot >= half ? half : 0);
            }
            State a = first.encode(order.data()), b = second.encode(order.data()+half);
            if (distance[m] + first.prices[a] + second.prices[b] <= cap) {
                first.witness(a);
                second.witness(b);
                return true;
            }
            window ^= bit(pos[origin]) | bit(pos[(origin+half) % sites]);
        }
        return false;
    }
};

struct FreeLines {
    Mask row=full, col=full, difference=full, sum=full;
    Mask negative_col=full, negative_difference=full, minus_half_difference=full, half_sum=full;
    static int halve(int i) { return (half+1) * i % sites; }
    void place(int i, int x) {
        int d = residue(x-i), s = residue(x+i);
        row ^= bit(i);
        col ^= bit(x);
        difference ^= bit(d);
        sum ^= bit(s);
        negative_col ^= bit(residue(-x));
        negative_difference ^= bit(residue(-d));
        minus_half_difference ^= bit(residue(-halve(d)));
        half_sum ^= bit(halve(s));
    }

    // For a row, return legal columns. For a column or diagonal, return legal rows.
    Mask candidates(int family, int j) const {
        int neg = residue(-j), h = halve(j);
        switch (family) {
            case 0: return col & rotate(difference,j) & rotate(sum,neg);
            case 1: return row & rotate(negative_difference,j) & rotate(sum,neg);
            case 2: return row & rotate(col,neg) & rotate(half_sum,residue(-h));
            default: return row & rotate(negative_col,j) & rotate(minus_half_difference,h);
        }
    }
};

struct Queens {
    HalfSort chart;
    Board p{};
    std::uint64_t nodes=0, count=0, analytic=0, direct=0;
    explicit Queens(const std::filesystem::path& directory) : chart(directory) {}

    void price() {
        ++count;
        int defect = 0;
        Mask seen = 0;
        for (int i = 0; i < sites; ++i) {
            int x = p[i];
            defect += std::abs(x-i) - __builtin_popcount(seen >> (x+1));
            seen |= bit(x);
        }
        int d = half * (half+1) - defect;
        int bound = (45*d + 67*sites + 1059) / 135;
        bound -= (bound-d) & 1;
        if (bound <= budget) {
            ++analytic;
        } else if (chart.fits(p, budget)) {
            ++direct;
        } else {
            for (int v : p) std::cerr << v << ' ';
            throw std::runtime_error("Uncertified queens board");
        }
    }

    void extend(const FreeLines& f) {
        ++nodes;
        if (!f.row) { price(); return; }
        std::array<Mask,4> lines{f.row, f.col, f.difference, f.sum};
        int best = sites+1, family = -1, line = -1;
        Mask choices = 0;
        for (int k = 0; k < 4; ++k) {
            for (Mask available = lines[k]; available; available &= available-1) {
                int j = __builtin_ctz(available);
                Mask cells = f.candidates(k,j);
                int size = __builtin_popcount(cells);
                if (size == 0) return;
                if (size < best) { best = size; family = k; line = j; choices = cells; }
            }
        }
        for (; choices; choices &= choices-1) {
            int marker = __builtin_ctz(choices);
            int row = family == 0 ? line : marker;
            int col;
            switch (family) {
                case 0: col = marker; break;
                case 1: col = line; break;
                case 2: col = residue(line+row); break;
                default: col = residue(line-row); break;
            }
            FreeLines after = f;
            after.place(row,col);
            p[row] = col;
            extend(after);
        }
    }

    void run(int second_col) {
        FreeLines f;
        f.place(0,0);
        f.place(1,second_col);
        p[0]=0;
        p[1]=second_col;
        extend(f);
    }
};
}

int main(int argc, char** argv) {
    if (argc != 2 && argc != 4) {
        std::cerr << "Usage: verify_toroidal_queens_23 TABLE_DIRECTORY [FIRST_COLUMN LAST_COLUMN]\n";
        return 2;
    }
    int first = argc == 4 ? std::stoi(argv[2]) : 2;
    int last = argc == 4 ? std::stoi(argv[3]) : sites-2;
    if (first < 2 || last >= sites-1 || first > last) return 2;
    Queens queens(argv[1]);
    for (int x = first; x <= last; ++x) {
        queens.run(x);
        std::cout << "Through " << x << " nodes " << queens.nodes << " normalized " << queens.count
                  << " analytic " << queens.analytic << " physical " << queens.direct << std::endl;
    }
    if (first == 2 && last == sites-2)
        return queens.nodes == 2305592936ULL && queens.count == 5602176 &&
               queens.analytic == 2801088 && queens.direct == 2801088 ? 0 : 1;
}
