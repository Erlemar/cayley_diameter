// Three arbitrary labels travel each way across a balanced cut.
// Group positions into boxes and certify each box by an actual boundary word.
#define WRAPPED4_BRIDGE_LIBRARY
#include "verify_three_crossing_bridges.cpp"

namespace {
constexpr int endpoint_count = 32;
constexpr int name_orders = 6;
using ArcPrices = std::array<std::array<Byte, name_orders>, endpoint_count>;
using GroupPrices = std::array<Byte, endpoint_count>;

struct ArcBox {
    ArcPrices upper{};
    int size = 0, span = 0, orientation = 0;
    std::array<int, 2> children{};
};

// A source list names the three labels in increasing order of their sites.
// The corresponding target list may put these same names in any order.
struct ArcBoxes {
    std::vector<ArcBox> boxes;
    ArcPrices endpoint_signs{};

    ArcBoxes(ParityPlacements& arc, const std::vector<Endpoint>& shapes, int end) {
        require(shapes.size() == endpoint_count && orders.size() == name_orders,
                "Unexpected three-turn endpoint family");
        std::vector<Marks> sites;
        for (const auto& subset : arc.subsets) {
            if (end == 0) sites.push_back(subset);
            else for (const auto& order : orders) sites.push_back(reorder(subset, order));
        }

        std::vector<ArcPrices> distances(sites.size());
        for (int c = 0; c < endpoint_count; ++c) for (int j = 0; j < name_orders; ++j) {
            auto goal = reorder(shapes[c][end], orders[j]);
            endpoint_signs[c][j] = ParityPlacements::orientation(goal);
            auto rename = Placements::names(goal);
            const auto& table = arc.table(reorder(goal, rename));
            for (std::size_t i = 0; i < sites.size(); ++i)
                distances[i][c][j] = table[arc.encode(reorder(sites[i], rename))];
        }

        std::vector<int> ids(sites.size());
        std::iota(ids.begin(), ids.end(), 0);
        boxes.reserve(2 * sites.size() - 1);
        auto build = [&](auto&& self, int lo, int hi) -> int {
            int id = int(boxes.size());
            boxes.emplace_back();
            auto& box = boxes[id];
            box.size = hi - lo;
            if (box.size == 1) {
                box.upper = distances[ids[lo]];
                box.orientation = ParityPlacements::orientation(sites[ids[lo]]);
                return id;
            }
            // Bisect the most widely separated named coordinate. Ties have a
            // fixed ordering so the printed counts are reproducible.
            int axis = 0;
            for (int k = 0; k < marks; ++k) {
                int first = arc.width, last = -1;
                for (int i = lo; i < hi; ++i) {
                    first = std::min(first, sites[ids[i]][k]);
                    last = std::max(last, sites[ids[i]][k]);
                }
                if (last - first > box.span) { box.span = last - first; axis = k; }
            }
            int mid = (lo + hi) / 2;
            std::nth_element(ids.begin() + lo, ids.begin() + mid, ids.begin() + hi,
                             [&](int a, int b) {
                if (sites[a][axis] == sites[b][axis]) return a < b;
                return sites[a][axis] < sites[b][axis];
            });
            box.children = {self(self, lo, mid), self(self, mid, hi)};
            const auto& left = boxes[box.children[0]].upper;
            const auto& right = boxes[box.children[1]].upper;
            for (int c = 0; c < endpoint_count; ++c) for (int j = 0; j < name_orders; ++j)
                box.upper[c][j] = std::max(left[c][j], right[c][j]);
            return id;
        };
        build(build, 0, int(sites.size()));
    }

    int singleton_sign(int id, int c, int j) const {
        const auto& box = boxes[id];
        return (box.upper[c][j] ^ box.orientation ^ endpoint_signs[c][j]) & 1;
    }
};

struct GroupBox {
    GroupPrices upper{};
    int from, to, span;
    std::uint64_t size;
    std::array<int, 2> children{-1,-1};
};

// The same naming must be used at departure and arrival. Every entry
// bounds the cost of the two trips for every matched triple in this box.
struct GroupBoxes {
    const ArcBoxes& source;
    const ArcBoxes& target;
    std::vector<GroupBox> boxes;
    GroupBoxes(const ArcBoxes& a, const ArcBoxes& b) : source(a), target(b) { add(0,0); }

    int add(int from, int to) {
        const auto& a = source.boxes[from];
        const auto& b = target.boxes[to];
        GroupBox box;
        box.from = from; box.to = to;
        box.span = std::max(a.span, b.span);
        box.size = std::uint64_t(a.size) * b.size;
        for (int c = 0; c < endpoint_count; ++c) {
            int best = 255;
            for (int j = 0; j < name_orders; ++j)
                best = std::min(best, a.upper[c][j] + b.upper[c][j]);
            box.upper[c] = Byte(best);
        }
        boxes.push_back(box);
        return int(boxes.size()) - 1;
    }

    std::array<int,2> split(int id) {
        auto box = boxes[id];
        if (box.children[0] >= 0) return box.children;
        const auto& a = source.boxes[box.from];
        const auto& b = target.boxes[box.to];
        bool split_source = a.size > 1 && (b.size == 1 || a.span > b.span ||
                                           (a.span == b.span && a.size >= b.size));
        require(box.size > 1, "Cannot split a singleton");
        std::array<int,2> children;
        for (int j = 0; j < 2; ++j)
            children[j] = split_source ? add(a.children[j],box.to) : add(box.from,b.children[j]);
        boxes[id].children = children;
        return children;
    }
};

// At a singleton the trip distances and the signs of all four induced
// orders are exact. Each initial pair of core signs may choose its own word.
bool singleton_covered(const GroupBoxes& out, int i, const GroupBoxes& in, int k,
                       const Bridges& bridges, int da, int db, int allowance) {
    const auto& x = out.boxes[i];
    const auto& y = in.boxes[k];
    int covered = 0;
    for (const auto& bridge : bridges.rows) {
        int c = bridge.first, d = bridge.second;
        for (int p = 0; p < name_orders; ++p) for (int q = 0; q < name_orders; ++q) {
            int cost = bridge.turns + out.source.boxes[x.from].upper[c][p]
                                    + out.target.boxes[x.to].upper[c][p]
                                    + in.source.boxes[y.from].upper[d][q]
                                    + in.target.boxes[y.to].upper[d][q];
            if (cost > allowance+2) continue;
            int sa = out.source.singleton_sign(x.from,c,p) ^ in.target.singleton_sign(y.to,d,q);
            int sb = in.source.singleton_sign(y.from,d,q) ^ out.target.singleton_sign(x.to,c,p);
            for (int initial = 0; initial < 4; ++initial) {
                int saving = ((da ^ sa ^ initial) & 1) + ((db ^ sb ^ (initial >> 1)) & 1);
                if (cost - saving <= allowance) covered |= 1 << initial;
            }
            if (covered == 15) return true;
        }
    }
    return false;
}

bool certify_size(int size) {
    n = size;
    int width = n / 2;
    set_mark_count(3);
    Bridges bridges(width, 3);
    ParityPlacements a(width), b(n-width);
    ArcBoxes from_a(a, bridges.endpoints[0], 0), to_b(b, bridges.endpoints[0], 1);
    ArcBoxes from_b(b, bridges.endpoints[1], 0), to_a(a, bridges.endpoints[1], 1);
    GroupBoxes out(from_a,to_b), in(from_b,to_a);
    auto radius = [](int w) { return (w*(w-1)/2 + 4)/3; };
    int cap = (n*n + 15)/12;
    int da = radius(width-3), db = radius(n-width-3), allowance = cap-da-db;
    std::uint64_t visits = 0, covered = 0, individual = 0, missed = 0;

    auto check = [&](auto&& self, int i, int j) -> void {
        ++visits;
        const auto& x = out.boxes[i];
        const auto& y = in.boxes[j];
        for (const auto& bridge : bridges.rows)
            if (x.upper[bridge.first] + y.upper[bridge.second] + bridge.turns <= allowance) {
                covered += x.size*y.size;
                return;
            }
        if (x.size == 1 && y.size == 1) {
            ++individual;
            if (singleton_covered(out,i,in,j,bridges,da,db,allowance)) ++covered;
            else ++missed;
            return;
        }
        if (x.size > 1 && (y.size == 1 || x.span > y.span ||
                            (x.span == y.span && x.size >= y.size))) {
            for (int k : out.split(i)) self(self,k,j);
        } else {
            for (int k : in.split(j)) self(self,i,k);
        }
    };
    check(check,0,0);
    auto expected = out.boxes[0].size * in.boxes[0].size;
    require(covered + missed == expected, "The box partition lost configurations");
    std::cout << "Size " << n << " budget " << cap << " visited boxes " << visits
              << " matched configurations " << expected << " individual sign tests " << individual
              << " uncovered " << missed << '\n';
    return missed == 0;
}
}

int main(int argc, char** argv) {
    if (argc != 2) { std::cerr << "Usage: verify_balanced_three_placements size\n"; return 2; }
    int size = std::stoi(argv[1]);
    require(27 <= size && size <= 44, "Use 27 through 44");
    return certify_size(size) ? 0 : 1;
}
