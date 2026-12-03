// Stable removals when at least two unrequested entries lie beyond every mark.
#pragma once
#include "stable_order_rules.hpp"

namespace wrapped4_stable {
class GuardedPlacements {
    const OrderRules& rules;
    OrderedPlacements::Test direct;
    std::array<std::unordered_map<std::uint64_t, int>, 7> memo;

    int certify(const Order& order, int code) {
        const int size = int(order.size());
        const auto key = std::uint64_t(rank_order(order)) * rules.powers[size] + code;
        auto& entries = memo[size];
        auto known = entries.find(key);
        if (known != entries.end()) return known->second;

        int mask = size >= 3 ? OrderedPlacements::last_mask(order) : 0;
        int best = rules.costs[size][code][mask];
        for (int low = 1; low < size; ++low) {
            auto [first, second] = OrderedPlacements::split_order(order, low);
            best = std::min(best, certify(first, code / rules.powers[low])
                                 + certify(second, code % rules.powers[low]));
        }

        Order reduced = OrderedPlacements::terminal_order(order, code);
        const int blanks = int(reduced.size()) - size;
        int tail = 0;
        while (reduced[reduced.size()-1-tail] < blanks) ++tail;
        // If the residue is zero or one, an actual tail of at least two
        // contains another triple. Both normalizations realize the same batch.
        for (int extra = 0; extra <= (tail < 2 ? 3 : 0); extra += 3) {
            if (reduced.size() + extra > 12) continue;
            Order local = reduced;
            for (int& value : local) if (value >= blanks) value += extra;
            for (int j = 0; j < extra; ++j) local.push_back(blanks+j);
            while (best >= 6 && direct(local, best-6)) best -= 6;
        }
        entries.emplace(key, best);
        return best;
    }

public:
    GuardedPlacements(const OrderRules& original, OrderedPlacements::Test check)
        : rules(original), direct(std::move(check)) {}

    void fill(OrderRules& result) {
        constexpr int expected[] = {0, 4, 24, 76, 193, 368, 1170};
        for (int size = 1; size <= 6; ++size) {
            std::vector<std::array<int, 4>> worst(rules.powers[size]);
            Order order(size);
            std::iota(order.begin(), order.end(), 0);
            do {
                int mask = size >= 3 ? OrderedPlacements::last_mask(order) : 0;
                for (int code = 0; code < rules.powers[size]; ++code) {
                    int value = certify(order, code);
                    if (size >= 3) worst[code][mask] = std::max(worst[code][mask], value);
                    else for (int& entry : worst[code]) entry = std::max(entry, value);
                }
            } while (std::next_permutation(order.begin(), order.end()));
            int improved = 0;
            for (int code = 0; code < rules.powers[size]; ++code)
                for (int mask = 0; mask < 4; ++mask)
                    improved += worst[code][mask] < rules.costs[size][code][mask];
            if (improved != expected[size]) throw std::runtime_error("guarded rule count");
            result.costs[size] = std::move(worst);
        }
    }
};
} // namespace wrapped4_stable
