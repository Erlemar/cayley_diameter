// Link this translation unit for the optional physical leaf checks in the root search.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"
#include <memory>

namespace {
struct LeafCharts {
    travel::MaskPrices prices;
    Charts charts;
    LeafCharts(const char* profiles,const char* directory)
        : prices(short_intervals::after_four_crossings(true)),charts(read_profiles(profiles),directory) {}
};
std::unique_ptr<LeafCharts> leaf_charts;
}

void initialize_leaf_charts(const char* profiles,const char* directory) {
    leaf_charts=std::make_unique<LeafCharts>(profiles,directory);
}

bool physical_leaf_covered(const std::array<int,21>& positions) {
    Board board{};
    for(int r=0;r<21;++r) board[positions[r]]=r;
    return travel::cover(board,39,leaf_charts->prices,leaf_charts->charts,true)!=travel::Method::open
        || reversals::extend(board,39,leaf_charts->prices,leaf_charts->charts,2);
}
