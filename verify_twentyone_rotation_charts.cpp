// Use the exact nine-plus-twelve prices also used in the high-layer certificates.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"
#include <cstdlib>

bool covered_sharp_board(const int *labels, int cap) {
    const char *directory = std::getenv("WRAPPED4_TABLES");
    if (!directory)
        throw std::runtime_error("Set WRAPPED4_TABLES to the twelve-site table directory");
    static const Charts charts(read_profiles("shortened_grid_profiles.txt"), directory);
    static const auto prices = short_intervals::after_four_crossings(true);
    Board board;
    std::copy_n(labels, board.size(), board.begin());
    if (travel::cover(board, cap, prices, charts, true) != travel::Method::open)
        return true;
    return cap > 36 && (reversals::extend(board, cap, prices, charts, 2) ||
                        reversals::extend(board, cap, prices, charts, 3));
}
