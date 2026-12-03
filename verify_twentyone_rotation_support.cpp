// Check all orders on a moving support around each 21-site rotation.
// Link with verify_twentyone_rotation_charts.cpp.
#define WRAPPED4_HIGH_LAYER_LIBRARY
#include "verify_twentyone_high_layers.cpp"

struct RankOrder {
    vector<int> image;
    int odd;
    int defect;
};

vector<RankOrder> rank_orders(int m) {
    vector<int> image(m);
    iota(image.begin(), image.end(), 0);
    vector<RankOrder> orders;
    do {
        int inversions = 0, travel = 0;
        for (int i = 0; i < m; ++i) {
            travel += abs(image[i]-i);
            for (int j = 0; j < i; ++j)
                inversions += image[j] > image[i];
        }
        bool active = true;
        for (int i = 0; i < m; ++i)
            active &= image[i] != i;
        if (active)
            orders.push_back({image, inversions % 2, travel-inversions});
    } while (next_permutation(image.begin(), image.end()));
    return orders;
}

int main(int argc, char **argv) {
    const bool sparse = argc == 8 && string(argv[7]) == "--even-36";
    const bool fourth = argc == 8 && string(argv[7]) == "--defect-four-36";
    if (argc != 7 && !sparse && !fourth) {
        cerr << "Expected ODD_GRAPH EVEN_GRAPH MOVED WIDTH SHARD SHARDS [--even-36|--defect-four-36]\n";
        return 2;
    }
    const int m = stoi(argv[3]), width = stoi(argv[4]), part = stoi(argv[5]), parts = stoi(argv[6]);
    if ((sparse ? m < 3 || m > 6 : m < 7 || m > 9) || width < 0 || width > 10 ||
        parts < 1 || part < 0 || part >= parts)
        return 2;
    const Graph odd(argv[1]), even(argv[2]);
    auto orders = rank_orders(m);
    if (sparse)
        orders.erase(remove_if(orders.begin(), orders.end(), [](const RankOrder &o) {
            return o.odd != 0;
        }), orders.end());
    if (fourth) {
        if (m > 8 || width < 9)
            return 2;
        orders.erase(remove_if(orders.begin(), orders.end(), [](const RankOrder &o) {
            return o.defect != 4;
        }), orders.end());
    }
    array<array<uint64_t, 4>, 2> counts{};
    uint64_t supports = 0, used = 0;
    for (int mask = 0; mask <= all; ++mask) {
        if (__builtin_popcount(unsigned(mask)) != m || !first_support(mask))
            continue;
        if (supports++ % parts != static_cast<unsigned>(part))
            continue;
        ++used;
        vector<int> sites;
        for (int i = 0; i < n; ++i)
            if (mask & bit(i))
                sites.push_back(i);
        Board board;
        for (int i = 0; i < n; ++i)
            board[i] = norm(i+width);
        for (const auto &order : orders) {
            auto &row = counts[order.odd];
            // The score at this width is a lower bound on adjacent distance.
            // (628) supplies both signed radii at every score of at least 100.
            if (!sparse && !fourth && width*(n-width)-order.defect >= 100) {
                ++row[0];
                continue;
            }
            for (int j = 0; j < m; ++j)
                board[sites[j]] = norm(sites[order.image[j]]+width);
            const auto &graph = order.odd ? odd : even;
            if (!graph.escapes(board) || !graph.escapes(inverse_of(board))) {
                ++row[1];
            } else if (covered_sharp_board(board.data(), sparse || fourth ? 36 : 38-order.odd)) {
                ++row[2];
            } else {
                ++row[3];
                cout << "Open";
                for (int label : board)
                    cout << ' ' << label;
                cout << endl;
            }
        }
    }
    uint64_t total = 0;
    for (const auto &row : counts)
        total = accumulate(row.begin(), row.end(), total);
    if (total != used * orders.size())
        throw runtime_error("incomplete census");
    cout << "Done " << m << ' ' << width << ' ' << part << ' ' << parts << ' '
         << supports << ' ' << used << ' ' << orders.size();
    for (const auto &row : counts)
        for (auto count : row)
            cout << ' ' << count;
    cout << endl;
    return 0;
}
