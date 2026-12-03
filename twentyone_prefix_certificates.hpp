#pragma once
// Two-part signed bounds for any completion of an ordered partial assignment.
// Uses the frozen ten- and eleven-site profile tables and physical charts.
#include "uniform_bridge_prices.hpp"
namespace price_prefixes {
constexpr int n = 21, K = 1 << n, full = K-1;
int pc(int m) { return __builtin_popcount(unsigned(m)); }
int rot(int m) { return (m >> 1) | ((m & 1) << 20); }
#include "w4variedchart.hpp"
#include "alternate-pref-checked.hpp"

bool covers(int mask, const std::array<int,21>& positions, int cap) {
    static JointChart chart(10, cap);
    static const bool prepared = (chart.alternatives(2), true);
    static AlternatingTest prices(chart);
    if (!prepared || chart.cap != cap)
        throw std::runtime_error("The two-part prices require a fixed budget");
    return !prices.escapes(mask, positions, 0);
}
}
