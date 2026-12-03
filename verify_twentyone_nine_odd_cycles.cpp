// High-travel odd permutations on 21 sites with nine or more odd cycles.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"

bool covered_sharp_board(const int*, int);

namespace {
struct Cycle {
    int sites = 0, length = 0, loss = 0;
    array<int, 7> order{};
    uint64_t first_loss = 0, second_loss = 0;
};

struct NineOdd {
    const Graph& graph;
    int fixed, budget;
    array<int, 3> counts;
    const int free = all ^ bit(0) ^ bit(10);
    array<array<vector<Cycle>, 3>,n> by_first;
    array<const Cycle*, 5> selected{};
    Board p{};
    uint64_t geometric = 0, layouts = 0, signs = 0, chart = 0, open = 0;

    NineOdd(const Graph& g, int f, array<int,3> q, int loss)
        : graph(g), fixed(f), budget(loss), counts(q) {
        iota(p.begin(), p.end(), 0);
        swap(p[0],p[10]);
        if (fixed+counts[0]+counts[1]+counts[2] != 9 ||
            fixed+3*counts[0]+5*counts[1]+7*counts[2] != 19)
            throw runtime_error("Invalid nine-cycle profile");
    }

    static int distance(int i, int j) {
        return min(abs(i-j), n-abs(i-j));
    }

    static void cuts(Cycle& c) {
        for (int width : {9, 10}) {
            for (int start = 0; start < n; ++start) {
                int leaves = 0;
                for (int j = 0; j < c.length; ++j)
                    leaves += norm(c.order[j]-start) < width
                           && norm(c.order[(j+1)%c.length]-start) >= width;
                int loss = c.length/2-leaves;
                uint64_t b = uint64_t(1) << ((width-9)*n+start);
                if (loss >= 1) c.first_loss |= b;
                if (loss >= 2) c.second_loss |= b;
            }
        }
    }

    void catalogue() {
        for (int sites = free; sites; sites = (sites-1)&free) {
            int length = __builtin_popcount(unsigned(sites));
            if (length != 3 && length != 5 && length != 7) continue;
            int kind = (length-3)/2;
            if (!counts[kind]) continue;
            Cycle c;
            c.sites = sites; c.length = length;
            int size = 0;
            for (int m = sites; m; m &= m-1)
                c.order[size++] = __builtin_ctz(unsigned(m));
            do {
                if (c.order[1] > c.order[length-1]) continue;
                c.loss = 21*(length/2);
                for (int i=0; i<length; ++i)
                    c.loss -= distance(c.order[i],c.order[(i+1)%length]);
                if (c.loss > budget) continue;
                if (c.loss < 0) throw runtime_error("Negative cycle deficit");
                c.first_loss = c.second_loss = 0;
                cuts(c);
                by_first[c.order[0]][kind].push_back(c);
            } while (next_permutation(c.order.begin()+1,c.order.begin()+length));
        }
    }

    void orientations(int index, int size) {
        if (index == size) {
            ++signs;
            if (!graph.escapes(p) || !graph.escapes(inverse_of(p))) return;
            ++chart;
            if (!covered_sharp_board(p.data(),37)) {
                ++open;
                cout << "Unresolved";
                for (int x : p) cout << ' ' << x;
                cout << endl;
                throw runtime_error("Uncovered nine-cycle board");
            }
            return;
        }
        const auto& c = *selected[index];
        // Simultaneous reversal of every cycle is inversion of the board.
        for (int direction : {1,-1}) {
            if (index == 0 && direction < 0) continue;
            for (int i = 0; i < c.length; ++i)
                p[c.order[i]] = c.order[(i+direction+c.length)%c.length];
            orientations(index+1,size);
        }
        for (int i = 0; i < c.length; ++i) p[c.order[i]] = c.order[i];
    }

    void fill(int unused, int singles, int remaining, int size, uint64_t prior) {
        if (!unused) {
            if (singles || counts != array<int,3>{0,0,0})
                throw runtime_error("Invalid completed layout");
            ++layouts;
            orientations(0,size);
            return;
        }
        int start = __builtin_ctz(unsigned(unused));
        if (singles) fill(unused^bit(start),singles-1,remaining,size,prior);
        for (int k = 0; k < 3; ++k) {
            if (!counts[k]) continue;
            --counts[k];
            for (const auto& c : by_first[start][k]) {
                if ((unused & c.sites) != c.sites || c.loss > remaining) continue;
                // At most six arrows can leave any set in a completed board.
                if (c.second_loss || (prior & c.first_loss)) {
                    ++geometric;
                    continue;
                }
                selected[size] = &c;
                fill(unused^c.sites, singles, remaining-c.loss, size+1, prior|c.first_loss);
            }
            ++counts[k];
        }
    }

    void run() {
        catalogue();
        Cycle swap; swap.length = 2; swap.order[0] = 0; swap.order[1] = 10; cuts(swap);
        fill(free,fixed,budget,0,swap.first_loss);
        cout << "Fixed " << fixed << " moving cycles " << counts[0] << ' ' << counts[1] << ' ' << counts[2]
             << " geometric prefixes " << geometric << " surviving layouts " << layouts
             << " signed representatives " << signs << " physical charts " << chart << " unresolved " << open << endl;
    }
};
}
int main(int argc, char** argv) {
    if (argc != 3) return 2;
    Graph graph(argv[1]);
    int row = stoi(argv[2]);
    if (row < 0 || row > 3) return 2;
    const array<int,4> fixed{4,5,6,6};
    const array<array<int,3>,4> counts{{{5,0,0},{3,1,0},{2,0,1},{1,2,0}}};
    NineOdd(graph, fixed[row], counts[row],1).run();
}
