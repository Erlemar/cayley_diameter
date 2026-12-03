// Replay full signed bounds at the remaining widths of a circular adjacent layer.
// Link with signed-hall-terminal.cpp from twentyone_two_ended_sources.zip.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"

bool covered_sharp_board(const int *labels, int cap);

bool first_support(int mask) {
    int mirror = 0;
    for (int i = 0; i < n; ++i)
        if (mask & bit(i))
            mirror |= bit(norm(-i));
    int direct = mask;
    for (int t = 0; t < n; ++t) {
        if (direct < mask || mirror < mask)
            return false;
        direct = clockwise(direct);
        mirror = clockwise(mirror);
    }
    return true;
}

#ifndef WRAPPED4_HIGH_LAYER_LIBRARY
int main(int argc, char **argv) {
    if (argc != 7) {
        cerr << "Expected GRAPH MOVED DEFECT WIDTH SHARD SHARDS\n";
        return 2;
    }
    const int m = stoi(argv[2]), q = stoi(argv[3]), width = stoi(argv[4]);
    const int part = stoi(argv[5]), parts = stoi(argv[6]);
    const int layer = width*(n-width)-q, cap = 38-(layer%2);
    if ((layer < 100 || layer > 102) || width < 8 || width > 10 || q < 6 ||
        m < 7 || m >= 2*q || parts < 1 || part < 0 || part >= parts)
        return 2;
    Graph target(argv[1]);
    const auto patterns = cores(m, q);
    vector<int> supports;
    for (int mask = 0; mask <= all; ++mask)
        if (__builtin_popcount(unsigned(mask)) == m && first_support(mask))
            supports.push_back(mask);

    // For layer 102 the preceding odd case at width ten is (626), and at
    // width nine it has defect at most five. For layer 100 the preceding odd
    // case is layer 101 or higher. An odd budget of 37 needs its own charts.
    array<uint64_t, 4> counts{};
    uint64_t tested = 0;
    for (size_t v = part; v < supports.size(); v += parts) {
        vector<int> sites;
        for (int i = 0; i < n; ++i)
            if (supports[v] & bit(i))
                sites.push_back(i);
        Board relative;
        iota(relative.begin(), relative.end(), 0);
        for (const auto &order : patterns) {
            for (int j = 0; j < m; ++j)
                relative[sites[j]] = sites[order[j]];
            Board physical;
            for (int i = 0; i < n; ++i)
                physical[i] = norm(relative[i]+width);
            ++tested;
            if (!target.escapes(physical) || !target.escapes(inverse_of(physical))) {
                ++counts[0];
            } else if (cap == 38 && (has_defect_decreasing_turn(relative) ||
                                     has_defect_decreasing_turn(inverse_of(relative)))) {
                ++counts[1];
            } else if (covered_sharp_board(physical.data(), cap)) {
                ++counts[2];
            } else {
                ++counts[3];
                cout << "Open " << m;
                for (int label : physical)
                    cout << ' ' << label;
                cout << endl;
            }
        }
    }
    if (accumulate(counts.begin(), counts.end(), uint64_t(0)) != tested)
        throw runtime_error("incomplete support census");
    cout << q << ' ' << width << ' ' << m << ' ' << part << ' ' << parts << ' '
         << patterns.size() << ' ' << supports.size() << ' ' << tested;
    for (auto value : counts)
        cout << ' ' << value;
    cout << '\n';
    return counts[3] ? 1 : 0;
}
#endif
