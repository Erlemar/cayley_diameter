// Check physical budgets for labeled terminal boards from the 21-site walk.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"
#include <map>

int main(int argc, char **argv) {
    bool has_phase = argc == 5 && std::string(argv[4]) == "--phase-column";
    require(argc == 4 || has_phase, "Supply grid profiles, tables, the signed budget and optionally --phase-column");
    int cap = std::stoi(argv[3]);
    require(cap >= 35 && cap <= 39, "The supported signed budgets are 35 through 39");
    Charts charts(read_profiles(argv[1]), argv[2]);
    auto masks = short_intervals::after_four_crossings(true);
    std::map<int, std::array<std::uint64_t, 6>> counts;
    std::uint64_t open = 0;
    int root;
    while (std::cin >> root) {
        if (has_phase) {
            int phase;
            require(bool(std::cin >> phase) && phase >= 0 && phase < n, "Invalid target phase");
        }
        Board x{};
        unsigned used = 0;
        int sign = 0;
        for (auto &site : x) {
            int rank;
            require(bool(std::cin >> rank) && rank >= 0 && rank < n && !(used & (1u << rank)),
                    "Expected a permutation of the 21 ranks");
            sign ^= __builtin_popcount(used >> rank) % 2;
            used |= 1u << rank;
            site = rank;
        }
        require(sign == cap % 2, "Terminal permutation has the wrong sign for the walk");
        auto method = travel::cover(x, cap, masks, charts, true);
        int column = static_cast<int>(method);
        if (method == travel::Method::open) {
            if (reversals::extend(x, cap, masks, charts, 2)) {
                column = 3;
            } else if (reversals::extend(x, cap, masks, charts, 3)) {
                column = 4;
            } else {
                column = 5;
                ++open;
                std::cout << "Open " << root;
                for (int v : x)
                    std::cout << ' ' << v;
                std::cout << std::endl;
            }
        }
        ++counts[root][column];
    }
    require(std::cin.eof(), "Invalid terminal input");
    for (const auto &[mask, methods] : counts) {
        std::cout << "Root " << mask;
        for (auto value : methods)
            std::cout << ' ' << value;
        std::cout << '\n';
    }
    return open ? 1 : 0;
}
