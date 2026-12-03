#pragma once
#include <array>
#include <cstdint>
#include <string>

// Certificate dimensions and integer potentials for the two published twelve-letter inputs.
struct TightRingWindowSet {
    std::uint32_t edges, vertices, outside_edges, binary_rows, stability_rows, facet_rows;
    int off_scale, deficit_scale;
    std::array<int, 3> facet_limits;

    int outside_length_limit(int deficit) const {
        return deficit_scale * deficit / off_scale;
    }
};

inline TightRingWindowSet window_set(bool round_one) {
    if (round_one)
        return {7960559, 2302591, 7960540, 1117863, 1527396, 1388660, 3, 25, {53, 27, 13}};
    return {7805687, 2258186, 7805668, 1088400, 1489342, 1377282, 1, 8, {38, 22, 11}};
}

inline bool remove_round_one_flag(int &argc, char **argv) {
    if (argc > 1 && std::string(argv[argc - 1]) == "--round-one") {
        --argc;
        return true;
    }
    return false;
}
