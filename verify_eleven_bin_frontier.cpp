// Count the eleven-bin coarse orders surviving (600), by adjacent distance.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

int main() {
    constexpr int n = 11;
    using Board = std::array<int,n>;
    std::array<std::uint64_t,31> by_distance{};
    std::uint64_t orbits = 0, labeled = 0, boundary = 0;
    Board board;
    std::iota(board.begin(),board.end(),0);
    do {
        bool first = true, fixed = true;
        for (int j=1; j<n && first; ++j) {
            for (int i=0; i<n; ++i) {
                int v = (board[(i+j)%n]+n-j)%n;
                if (v == board[i]) continue;
                if (j == 1) fixed = false;
                first = v > board[i];
                break;
            }
        }
        if (!first) continue;
        ++orbits;
        const int orbit_size = fixed ? 1 : n; // Every nonidentity rotation generates C_11.
        labeled += orbit_size;
        Board residue{}, histogram{}, lift{};
        int sum = 0;
        for (int i=0; i<n; ++i) {
            residue[i] = (board[i]+n-i)%n;
            sum += residue[i];
            ++histogram[residue[i]];
        }
        assert(sum%n == 0);
        int winding = sum/n, cut = n-1;
        while (cut > 0 && histogram[cut] <= winding) winding -= histogram[cut--];
        // Winding the largest residues minimizes the range; ties give equivalent adjacent lengths.
        int low = n, high = -n;
        for (int i=0; i<n; ++i) {
            int d = residue[i];
            if (d > cut) d -= n;
            else if (d == cut && winding > 0) { d -= n; --winding; }
            lift[i] = i+d;
            low = std::min(low,d);
            high = std::max(high,d);
        }
        assert(winding == 0 && high-low <= n);
        int distance = 0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j)
            distance += lift[i]>lift[j] || lift[j]>lift[i]+n;
        assert(distance <= 30);
        if (high-low == n-1 && distance >= 21) ++boundary;
        if (high-low == n && distance >= 22) ++by_distance[distance];
    } while (std::next_permutation(board.begin(),board.end()));
    assert(orbits == 3628810 && labeled == 39916800 && boundary == 307567);
    std::cout << "All cyclic orbits " << orbits << ", labeled coarse orders " << labeled
              << ", range-ten small-deficit orbits " << boundary << '\n';
    for (int t=22; t<=30; ++t) std::cout << t << ' ' << by_distance[t] << '\n';
    std::cout << "Remaining after (600) " << std::accumulate(by_distance.begin(),by_distance.end(),std::uint64_t{0}) << '\n';
}
