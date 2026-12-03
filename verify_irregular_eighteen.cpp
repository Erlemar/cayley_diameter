// Certify that the eighteen-site example cannot be sorted in 26 four-turns.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
constexpr int size = 18;
using Lift = std::array<std::int8_t, size>;

int at(const Lift& w, int site) {
    const int residue = site % size;
    return w[residue] + site - residue;
}

int length(const Lift& w) {
    int sum = 0;
    for (int i = 0; i < size; ++i) for (int j = i+1; j < size; ++j) {
        int difference = w[j]-w[i];
        int floor = difference >= 0 ? difference/size : -((-difference+size-1)/size);
        sum += std::abs(floor);
    }
    return sum;
}

struct LiftHash {
    std::size_t operator()(const Lift& w) const {
        std::uint64_t result = 14695981039346656037ull;
        for (auto value : w) {
            result ^= static_cast<std::uint8_t>(value);
            result *= 1099511628211ull;
        }
        return result;
    }
};

class CorrectingSearch {
    Lift identity{};
    std::unordered_set<Lift, LiftHash> dead;
public:
    CorrectingSearch() { std::iota(identity.begin(), identity.end(), 0); }

    bool reaches_identity(const Lift& w) {
        if (w == identity) return true;
        if (dead.find(w) != dead.end()) return false;
        for (int start = 0; start < size; ++start) {
            for (int shift : {1, 3}) {
                const int pivot = start + (shift == 1 ? 0 : 3);
                bool correcting = true;
                for (int j = start; j < start+4; ++j) if (j != pivot) {
                    if (shift == 1 ? at(w,pivot) <= at(w,j) : at(w,pivot) >= at(w,j))
                        correcting = false;
                }
                if (!correcting) continue;
                Lift child = w;
                for (int j = 0; j < 4; ++j) {
                    int i = start+j;
                    int next = at(w,start+(j+shift)%4) - (i-i%size);
                    if (next < -127 || next > 127) throw std::runtime_error("lift outside byte range");
                    child[i%size] = static_cast<std::int8_t>(next);
                }
                if (reaches_identity(child)) return true;
            }
        }
        dead.insert(w);
        return false;
    }

    std::size_t states() const { return dead.size(); }
};
}

int main() {
    const Lift x{8,7,11,12,13,14,15,16,0,17,1,2,3,4,5,6,10,9};
    std::vector<Lift> shortest;
    int smallest = 1000, zero_degree = 0;
    for (unsigned mask = 0; mask < (1u<<size); ++mask) {
        Lift w{};
        int total = 0;
        for (int i = 0; i < size; ++i) {
            int displacement = (x[i]-i+size)%size;
            if (mask & (1u<<i)) displacement -= size;
            total += displacement;
            w[i] = static_cast<std::int8_t>(i+displacement);
        }
        if (total != 0) continue;
        ++zero_degree;
        const int adjacent = length(w);
        if (adjacent < smallest) {
            smallest = adjacent;
            shortest.clear();
        }
        if (adjacent == smallest) shortest.push_back(w);
    }
    if (zero_degree != 48620 || smallest != 78 || shortest.size() != 924)
        throw std::runtime_error("minimum adjacent lifts differ");
    CorrectingSearch search;
    for (const auto& w : shortest) if (search.reaches_identity(w))
        throw std::runtime_error("a correcting circular word was found");
    if (search.states() != 5632175) throw std::runtime_error("unexpected reachable set");
    std::cout << zero_degree << " degree-zero lifts, " << shortest.size()
              << " at adjacent length " << smallest << ", " << search.states()
              << " distinct states with no correcting circular completion\n";
}
