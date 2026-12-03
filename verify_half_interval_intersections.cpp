// Reconstruct a permutation on an odd circle from its half-interval counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

void require(bool ok) {
    if (!ok) throw std::runtime_error("Half-interval identity failed");
}

template<int N>
struct HalfIntervals {
    static_assert(N >= 3 && N % 2 == 1 && N < 32);
    static constexpr int h = N / 2;
    using Board = std::array<int, N>;
    using Matrix = std::array<Board, N>;
    using Table = std::array<std::array<int, 3>, 3>;
    Board omitted{};
    Matrix category{};
    std::array<unsigned, N> arc{};

    HalfIntervals() {
        for (int t = 0; t < N; ++t) {
            int start = h * t % N;
            omitted[t] = (start + N - 1) % N;
            for (int i = 0; i < N; ++i) {
                int d = (i - start + N) % N;
                category[t][i] = d < h ? 0 : d < 2*h ? 1 : 2;
                if (d < h) arc[t] |= 1u << i;
            }
        }
    }

    // The membership test uses only integrality, the total, and four-cell sums.
    bool decode(const Matrix& counts, Board& board) const {
        int total = 0;
        board.fill(-1);
        for (int t = 0; t < N; ++t) {
            for (int u = 0; u < N; ++u) {
                total += counts[t][u];
                int next_t = (t+1)%N, next_u = (u+1)%N;
                int bit = counts[t][u] + counts[next_t][u] + counts[t][next_u]
                          + counts[next_t][next_u] - (N-2);
                if (bit < 0 || bit > 1) return false;
                if (bit) board[omitted[u]] = omitted[t];
            }
        }
        return total == N*h*h;
    }

    Matrix encode(const Board& board) const {
        Matrix counts{};
        for (int t = 0; t < N; ++t) {
            unsigned sites = 0;
            for (int i = 0; i < N; ++i)
                if (category[t][board[i]] == 0) sites |= 1u << i;
            for (int u = 0; u < N; ++u)
                counts[t][u] = __builtin_popcount(sites & arc[u]);
        }
        return counts;
    }

    void check(const Board& board, bool check_tables) const {
        Matrix counts = encode(board);
        Board recovered{}, inverse{};
        require(decode(counts,recovered) && recovered == board);
        if (!check_tables) return;
        for (int i = 0; i < N; ++i) inverse[board[i]] = i;
        Matrix other = encode(inverse);
        for (int t = 0; t < N; ++t) {
            for (int u = 0; u < N; ++u) {
                require(other[u][t] == counts[t][u]);
                Table literal{}, from_edges{};
                for (int i = 0; i < N; ++i) ++literal[category[t][board[i]]][category[u][i]];
                int p = category[u][inverse[omitted[t]]];
                int q = category[t][board[omitted[u]]];
                from_edges[2][p] = from_edges[q][2] = 1;
                from_edges[0][0] = counts[t][u];
                from_edges[0][1] = h - from_edges[0][0] - from_edges[0][2];
                from_edges[1][0] = h - from_edges[0][0] - from_edges[2][0];
                from_edges[1][1] = h - from_edges[1][0] - from_edges[1][2];
                require(from_edges == literal);
            }
        }
    }
};

template<int N>
void exhaustive() {
    HalfIntervals<N> half;
    typename HalfIntervals<N>::Board board{};
    std::iota(board.begin(),board.end(),0);
    std::uint64_t count = 0;
    do {
        half.check(board,N < 9 || count % 257 == 0);
        ++count;
    } while (std::next_permutation(board.begin(),board.end()));
    std::cout << N << " sites, " << count << " labeled boards reconstructed\n";
}

int main() {
    exhaustive<3>();
    exhaustive<5>();
    exhaustive<7>();
    exhaustive<9>();
    HalfIntervals<3> three;
    HalfIntervals<3>::Matrix x{};
    HalfIntervals<3>::Board recovered{};
    int accepted = 0;
    for (unsigned code = 0; code < (1u << 18); ++code) {
        unsigned value = code;
        for (auto& row : x) for (int& cell : row) {
            cell = int(value & 3) - 1;
            value >>= 2;
        }
        if (three.decode(x,recovered)) {
            require(std::all_of(recovered.begin(),recovered.end(),[](int i){return 0 <= i && i < 3;}));
            require(three.encode(recovered) == x);
            ++accepted;
        }
    }
    require(accepted == 6);
    std::cout << "Three-site integer matrices tested 262144, accepted " << accepted << '\n';
    HalfIntervals<21> large;
    HalfIntervals<21>::Board board{};
    std::iota(board.begin(),board.end(),0);
    std::mt19937 random(20261124);
    for (int i = 0; i < 1000; ++i) {
        std::shuffle(board.begin(),board.end(),random);
        large.check(board,true);
    }
    std::cout << "Reconstructed 1000 labeled 21-site boards and all their local intersection tables\n";
}
