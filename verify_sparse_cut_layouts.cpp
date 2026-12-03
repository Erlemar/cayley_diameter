// Check the twelve-site interval covering lemma for at most eleven marked cuts.
// Compile with c++ -std=c++17 -O3 and run without arguments.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <unordered_map>

namespace {
constexpr int offsets = 11;
constexpr int cut_limit = 11;
constexpr int largest_gap = 25;
constexpr int absent = -10000;
using Mask = std::uint16_t;
using Relation = std::array<Mask, offsets>;

struct RelationHash {
    std::size_t operator()(const Relation& rows) const {
        std::uint64_t hash = 1469598103934665603ULL;
        for (Mask row : rows) {
            hash ^= row;
            hash *= 1099511628211ULL;
        }
        return hash;
    }
};

// k and j are offsets of two successive marked cuts in their twelve-site bins.
Relation transition(int distance, int stationary, bool require_new_bin) {
    Relation rows{};
    for (int k = 1; k <= offsets; ++k) {
        for (int j = 1; j <= offsets; ++j) {
            const int spare = distance - (12 - k) - stationary - j;
            const bool same_bin = !require_new_bin && j == k + distance;
            if (same_bin || (spare >= 0 && spare % 6 == 0))
                rows[k - 1] |= Mask(1 << (j - 1));
        }
    }
    return rows;
}

Relation transpose(const Relation& rows) {
    Relation result{};
    for (int i = 0; i < offsets; ++i)
        for (int j = 0; j < offsets; ++j)
            if (rows[i] & (1 << j)) result[j] |= Mask(1 << i);
    return result;
}

bool closes(const Relation& prefix, const Relation& last_transposed) {
    for (int i = 0; i < offsets; ++i)
        if (prefix[i] & last_transposed[i]) return true;
    return false;
}

using ImageTable = std::array<std::array<Mask, 1 << offsets>, largest_gap + 1>;

void build_images(ImageTable& image) {
    for (int d = 1; d <= largest_gap; ++d) {
        const Relation rows = transition(d, 0, false);
        for (int j = 0; j < offsets; ++j) {
            for (int mask = 0; mask < (1 << j); ++mask)
                image[d][(1 << j) + mask] = image[d][mask] | rows[j];
        }
    }
}

struct Lengths {
    int all = absent;
    int with_unit_gap = absent;
};
using States = std::unordered_map<Relation, Lengths, RelationHash>;

// Before the closing gap G there are count-1 gaps with total length length.
// No ordinary gap exceeds G. Since G >= 13, the largest possible margin
// above 12*count-10 for a descendant occurs at the maximum depth of eleven.
bool can_reach_test(const Lengths& lengths, int count, int G) {
    const int remaining = cut_limit - count;
    int possible = lengths.with_unit_gap + (remaining + 1) * G;
    if (remaining > 0)
        possible = std::max(possible, lengths.all + 1 + remaining * G);
    return possible >= 12 * cut_limit - 10;
}

void check_largest_gap(const ImageTable& image, int G) {
    std::array<Relation, 6> closing;
    for (int r = 0; r < 6; ++r)
        closing[r] = transpose(transition(G, r == 1 ? 7 : r, true));

    Relation identity{};
    for (int i = 0; i < offsets; ++i) identity[i] = Mask(1 << i);
    States states;
    states[identity] = {0, absent};
    std::size_t peak = 0;
    std::uint64_t tested = 0;
    for (int count = 1; count <= cut_limit; ++count) {
        peak = std::max(peak, states.size());
        States next;
        for (const auto& [rows, length] : states) {
            const int circumference = length.with_unit_gap + G;
            if (circumference >= 12 * count - 10) {
                ++tested;
                if (!closes(rows, closing[circumference % 6]))
                    throw std::runtime_error("Uncovered circumference in the claimed range");
            }
            if (count == cut_limit) continue;
            for (int d = 1; d <= G; ++d) {
                Lengths candidate{length.all + d, length.with_unit_gap};
                if (d == 1) candidate.with_unit_gap = length.all;
                if (candidate.with_unit_gap != absent) candidate.with_unit_gap += d;
                if (!can_reach_test(candidate, count + 1, G)) continue;
                Relation product{};
                Mask occupied = 0;
                for (int i = 0; i < offsets; ++i) {
                    product[i] = image[d][rows[i]];
                    occupied |= product[i];
                }
                if (occupied == 0) throw std::runtime_error("Empty ordinary relation");
                auto [it, is_new] = next.try_emplace(product, candidate);
                if (is_new) continue;
                Lengths& old = it->second;
                if ((old.all - candidate.all) % 6)
                    throw std::runtime_error("The length residue was lost");
                old.all = std::max(old.all, candidate.all);
                old.with_unit_gap = std::max(old.with_unit_gap, candidate.with_unit_gap);
            }
        }
        states.swap(next);
    }
    std::printf("largest gap %2d: %9llu closing checks, %8zu peak states\n",
                G, static_cast<unsigned long long>(tested), peak);
    std::fflush(stdout);
}
} // namespace

int main() {
    ImageTable image{};
    build_images(image);
    for (int G = 13; G <= largest_gap; ++G) check_largest_gap(image, G);
    std::puts("All tested marked-cut patterns have a closed layout.");
}
