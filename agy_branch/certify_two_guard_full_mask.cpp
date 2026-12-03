// certify_two_guard_full_mask.cpp
// Standalone C++17 builder and finite-state rate verifier for Task AGY-3:
// The Two-Guard Full (k-1)-Bit Comparison-Mask + 4-Claim Batch Table (1 <= k <= 8).
//
// Zero external workspace header dependencies (uses standard C++17 + zlib -lz).
//
// Compile:
//   clang++ -O3 -std=c++17 -pthread agy_branch/certify_two_guard_full_mask.cpp -lz -o certify_two_guard_full_mask
//
// Modes (all dispatched from main):
//   1. Rebuild full table from the 12-site physical line table + 0-guard width-8 table:
//        ./certify_two_guard_full_mask build <w4_packet_radius_0.bin> <bit_cost_w8.bin[.gz]> <out_claims4.bin[.gz]> [max_k=8]
//   2. Verify stored table parity, monotonicity, 72 binary erasure words, and k=1..6 physical oracle:
//        ./certify_two_guard_full_mask verify-table <w4_packet_radius_0.bin> <two_guard_w8_claims4.bin[.gz]>
//   3. Verify exact 1-phase (10/9) and 3-phase (2C + 2P + N_+ + 3D + N_- <= 6s + 40) finite-state closures
//      and extremal periodic obstruction certificates:
//        ./certify_two_guard_full_mask verify-rates <two_guard_w8_claims4.bin[.gz]>
//   4. Run both verify-table and verify-rates:
//        ./certify_two_guard_full_mask all <w4_packet_radius_0.bin> <two_guard_w8_claims4.bin[.gz]>

#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using State = std::uint32_t;
using Order = std::vector<int>;
using Word = std::array<int, 32>;

constexpr int W = 8;
constexpr int kGuards = 2;
constexpr int kTailLimit = kGuards + 2; // 4 (5 tail residues: 0, 1, 2, 3, 4)

// --- Transparent raw / .gz binary file I/O ---

bool ends_with_gz(const std::string& path) {
    return path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
}

std::vector<unsigned char> read_binary_auto(const std::string& path) {
    if (ends_with_gz(path)) {
        gzFile gz = gzopen(path.c_str(), "rb");
        if (!gz) throw std::runtime_error("cannot open gzip file: " + path);
        std::vector<unsigned char> out;
        unsigned char buf[65536];
        int n = 0;
        while ((n = gzread(gz, buf, sizeof(buf))) > 0) {
            out.insert(out.end(), buf, buf + n);
        }
        int err = Z_OK;
        gzerror(gz, &err);
        gzclose(gz);
        if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
            throw std::runtime_error("error reading gzip file: " + path);
        return out;
    }
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) throw std::runtime_error("cannot open binary file: " + path);
    std::streamsize sz = f.tellg();
    f.seekg(0, std::ios::beg);
    std::vector<unsigned char> out(static_cast<std::size_t>(sz));
    if (sz > 0 && !f.read(reinterpret_cast<char*>(out.data()), sz))
        throw std::runtime_error("error reading binary file: " + path);
    return out;
}

void write_binary_auto(const std::string& path, const std::vector<unsigned char>& data) {
    if (ends_with_gz(path)) {
        gzFile gz = gzopen(path.c_str(), "wb9");
        if (!gz) throw std::runtime_error("cannot open gzip output: " + path);
        std::size_t off = 0;
        while (off < data.size()) {
            unsigned chunk = static_cast<unsigned>(std::min<std::size_t>(data.size() - off, 1u << 20));
            if (gzwrite(gz, data.data() + off, chunk) != int(chunk)) {
                gzclose(gz);
                throw std::runtime_error("failed writing gzip output: " + path);
            }
            off += chunk;
        }
        if (gzclose(gz) != Z_OK) throw std::runtime_error("failed closing gzip output: " + path);
        return;
    }
    std::ofstream f(path, std::ios::binary);
    if (!f || (!data.empty() && !f.write(reinterpret_cast<const char*>(data.data()), data.size())))
        throw std::runtime_error("failed writing binary output: " + path);
}

// --- Self-contained 12-site split-rank encoder matching w4_packet_radius_0.bin ---

int rank_order(const Order& order) {
    int rank = 0;
    for (std::size_t i = 0; i < order.size(); ++i) {
        int smaller = 0;
        for (std::size_t j = i + 1; j < order.size(); ++j) smaller += (order[j] < order[i]);
        rank = rank * int(order.size() - i) + smaller;
    }
    return rank;
}

struct Line12Encoder {
    static constexpr int n = 12;
    static constexpr int split = 6;
    static constexpr int half_fact = 720;
    static constexpr int chunk = half_fact * half_fact; // 518,400
    std::array<int, 1 << n> mask_index{};
    State total = 0;

    Line12Encoder() {
        mask_index.fill(-1);
        int idx = 0;
        for (int mask = 0; mask < (1 << n); ++mask) {
            if (__builtin_popcount(unsigned(mask)) == split) mask_index[mask] = idx++;
        }
        total = State(idx) * chunk; // 924 * 518,400 = 479,001,600 (12!)
    }

    State encode(const Order& p) const {
        Order a, b;
        a.reserve(split);
        b.reserve(split);
        int mask = 0;
        for (int i = 0; i < n; ++i) {
            if (p[i] < split) { a.push_back(p[i]); mask |= (1 << i); }
            else b.push_back(p[i] - split);
        }
        return State(mask_index[mask]) * chunk + rank_order(a) * half_fact + rank_order(b);
    }
};

// --- 72 certified literal binary erasure words (replayed on distinct labels) ---

const char* kLiteralBinaryWords[] = {
    "001001011010101011 -9 -11 -13 10 8 6 3 -7 6 -9",
    "001001011010101101 -14 11 12 9 -11 8 6 3 -9 6 -8",
    "001010010110101011 5 3 -6 -9 -11 -13 -10 8 -9 7",
    "001010100101101011 -11 -13 10 7 5 3 6 -8 7 -9",
    "001010101001011011 7 5 3 -6 -8 -10 -13 9 -10 7",
    "001010101010101101 -7 -9 -11 8 5 3 -14 -11 8 -5 7",
    "001010110101010011 3 -6 -8 -10 -12 9 -13 10 7 4 7 -9",
    "001011010010110101 8 6 5 3 -12 -14 11 -8 11 -8 6 -9",
    "001011010100101101 -6 -5 -8 -9 6 3 -11 -14 -11 -9 6 -9",
    "001101001011010011 6 4 3 8 -10 -12 -13 11 8 7 6 -9",
    "001101001011010101 -10 -12 -14 -11 9 6 4 3 -8 -10 7 6 -9",
    "001101010100101011 -13 10 8 6 4 -7 3 -6 -9 -12 -9 7",
    "001101010100101101 10 8 6 4 3 -11 9 7 6 -14 11 12 -9",
    "010010101001011011 2 -5 -4 -7 5 -8 -10 -13 7 -10 8",
    "010010101010101011 9 7 5 -8 -11 -13 2 5 -8 11 -9",
    "010010110101001011 10 11 8 7 -10 -13 5 2 5 7 -10 7",
    "010010110101010011 -6 -8 -10 -12 -13 5 -7 -9 -10 2 -5 -4 7",
    "010010110101010110 -8 -10 -12 9 7 5 2 -6 5 -8 -15 -12 -9",
    "010010110101011010 -13 -15 12 10 8 7 5 2 -9 -11 -8 5 -7 -8",
    "010100101011010101 4 2 -5 -7 -10 -12 -14 11 9 11 8 6 -9",
    "010100101101001011 -8 -10 -11 -13 4 2 -5 8 -5 8 -10 7",
    "010100101101010110 4 2 -5 -8 -10 -12 -9 7 -8 6 -15 -12 -9",
    "010101001010110101 -12 -14 11 9 6 4 2 -5 -7 -5 -8 -10 7",
    "010101001011010011 6 4 2 5 -7 -10 -12 -13 8 6 -9 -10 7",
    "010101010101010101 2 10 8 6 3 -9 6 4 -12 -9 -14 12 -10 7",
    "010110100101101010 7 5 4 2 -11 -13 10 -7 10 -7 5 -8 -15 -12 -9",
    "010110101001011010 -5 -4 -7 -8 5 2 -10 -13 -10 -8 5 -8 -15 -12 -9",
    "011010010110100110 -9 -7 5 3 2 -4 -11 -12 9 -6 -15 -12 9 8 7",
    "011010010110101001 -9 -11 8 5 3 2 -13 -14 -11 8 -5 7 6 -11 -8",
    "011010010110101010 -9 -11 -13 -10 8 5 3 2 -7 -9 6 5 -8 -15 -12 -9",
    "011010100101101001 7 5 -8 -11 -13 -14 3 2 5 -8 11 -9 -10 5 8",
    "011010101001010110 -12 9 7 5 3 2 -15 12 12 10 8 6 5 -7 -9",
    "011010101001011010 9 7 5 3 2 -10 -13 -15 12 -11 8 6 5 -10 8 8",
    "011011010101001001 6 -8 -10 7 5 3 2 -4 -6 -11 -8 -13 -14 11 -9 -10 7",
    "100101010010110101 -12 -14 11 8 6 4 7 -9 8 -10 1 4 7",
    "100101010100101101 8 6 4 -7 -9 -11 -14 10 -11 8 1 4 7",
    "100101010101010110 8 6 4 1 -7 4 -10 -7 -12 10 -8 -15 -12 -9",
    "100101011010101001 4 -7 -9 -11 -13 -14 1 -4 -4 -6 -8 -10 -11 9 7",
    "100101101001011010 9 7 6 4 1 -13 -15 12 -9 12 -9 7 4 -10 7",
    "100101101010010110 1 -7 -6 -9 -10 7 4 3 6 -12 -9 6 -15 -12 -9",
    "100101101101010100 -8 -10 7 6 -4 1 -3 -12 -9 6 5 -14 -11 -8 -15 -12 -9",
    "100110100101101001 7 9 -11 -13 -14 12 5 4 -7 10 1 4 -7 -8 -9",
    "101001010100101101 3 1 -4 -6 -8 -9 -11 -14 7 5 8 -11 9 8",
    "101001011010010110 -7 -9 -10 -12 -15 3 1 -4 7 -4 7 -9 -12 6 -9",
    "101001011010100101 11 12 9 8 -11 -14 6 3 6 8 -11 8 1 4 7",
    "101001011010101001 -7 -9 -11 -13 -14 6 3 1 -4 5 -8 -10 -11 6 -8 -8",
    "101010010101101010 1 8 5 4 2 -11 9 -13 -15 -12 -11 8 7 5 -10 8",
    "101010010110100101 -9 -11 -12 -14 5 3 -6 9 -6 9 -11 8 1 4 7",
    "101010100101101001 7 5 3 6 -8 -11 -13 -14 9 7 -10 -11 8 1 4 7",
    "101010101010101010 1 9 7 5 2 -8 5 3 -11 -8 -13 11 -9 6 -15 -12 -9",
    "101101001011010100 -10 -12 9 6 4 3 1 -14 -15 -12 9 -6 8 7 4 -12 -9 7",
    "101101010010110100 -12 -10 8 6 4 3 1 -14 -15 12 11 9 -6 8 7 4 -10 7",
    "101101101010100100 7 -9 -11 8 6 4 3 1 -5 -7 4 -12 -9 -14 -15 12 -10 -11 8 7",
    "110011010010110100 2 -4 1 -6 -7 5 -9 -12 -9 -7 4 -14 -11 -15 -12 9 8 7",
    "110100101101001100 -14 12 -15 10 9 -11 7 4 7 9 -12 2 5 1 4 -7 -8 -9",
    "110100101101010010 4 6 -8 -10 -12 -13 -15 2 1 -4 -5 -7 10 -8 -9 -12 6 -9",
    "110100101101010100 -8 -10 -12 -9 -7 4 2 1 8 7 5 4 -6 -14 -11 -8 -15 -12 -9",
    "110101001011010010 6 4 -7 -10 -12 -13 -15 2 1 4 -7 10 -8 -9 -12 4 7 -9",
    "110101010010010110 8 6 -9 -10 12 -15 13 4 7 -10 -11 2 5 8 1 4 7",
    "110101010010110100 8 6 4 7 9 -12 -14 -15 -8 -9 -11 -12 10 2 5 8 1 4 7",
    "110110101010010010 -9 7 5 -8 -10 -12 -13 -15 11 9 -12 4 7 2 1 -4 6 5 -8 -9",
    "001010101001001001101 7 5 3 -6 -8 -10 -11 9 7 -13 -14 12 -17 -14 11 10",
    "001011011011010101101 -10 -12 9 8 5 5 3 -14 -11 8 -5 -17 -14 -11 8 7",
    "001101101101010101101 -10 -12 -14 11 9 7 6 4 3 -8 -5 -10 -17 -14 -11 8 7",
    "010010101001001001011 9 7 -10 -11 -14 -14 -16 5 8 -11 14 2 5 8 -11 -12",
    "010010101010010010011 9 7 5 -8 -10 -12 -13 -15 -16 11 14 9 2 5 8 -11 -12",
    "010011011011010101011 -12 -14 -16 13 11 9 8 -10 -12 6 5 -7 2 5 -8 -9",
    "100101010010010010110 8 6 4 1 -9 -10 7 4 -12 -13 -15 -18 -15 14 11 10 7 -12 10",
    "100101010100100100110 8 6 4 1 -7 4 -9 -11 -12 10 8 7 -14 -15 13 -18 -15 12 11 10",
    "100101101101101010110 -11 -13 -15 -18 10 9 -12 -15 7 6 4 1 4 -5 -8 -9 -12 7 -9",
    "100110110110101010110 -11 -13 -15 -18 12 -15 10 8 7 -9 -11 -12 5 4 -6 1 4 -7 -8 -9",
    "001001011010101001011011 3 9 -11 -13 10 8 6 5 -7 -9 -14 -16 13 -10 -12 -19 -16 -13 11"
};

void rotate_linear(std::vector<int>& a, int letter) {
    int i = std::abs(letter) - 1;
    if (i < 0 || i + 4 > int(a.size())) throw std::runtime_error("linear window out of range");
    std::rotate(a.begin() + i, a.begin() + i + (letter > 0 ? 1 : 3), a.begin() + i + 4);
}

void rotate_linear_inv(std::vector<int>& a, int letter) {
    int i = std::abs(letter) - 1;
    if (i < 0 || i + 4 > int(a.size())) throw std::runtime_error("linear window out of range");
    std::rotate(a.begin() + i, a.begin() + i + (letter > 0 ? 3 : 1), a.begin() + i + 4);
}

int binary_inversions(const std::string& bits) {
    int ones = 0, area = 0;
    for (char c : bits) {
        if (c == '1') ++ones;
        else area += ones;
    }
    return area;
}

std::vector<int> labeled_binary(const std::string& bits) {
    int zc = 0;
    for (char c : bits) zc += (c == '0');
    int c0 = 0, c1 = zc;
    std::vector<int> v;
    v.reserve(bits.size());
    for (char c : bits) v.push_back(c == '0' ? c0++ : c1++);
    return v;
}

struct IncreasingPricer {
    const Line12Encoder& line;
    const std::vector<unsigned char>& line_dist;
    std::unordered_map<std::string, int> literal_len;
    std::unordered_map<int, int> exch_memo;
    std::unordered_map<std::string, int> base_memo;
    std::unordered_map<std::string, int> eras_memo;

    IncreasingPricer(const Line12Encoder& l, const std::vector<unsigned char>& ld) : line(l), line_dist(ld) {
        for (const char* row : kLiteralBinaryWords) {
            std::istringstream iss(row);
            std::string bits;
            iss >> bits;
            std::vector<int> moves;
            int m = 0;
            while (iss >> m) moves.push_back(m);
            auto v1 = labeled_binary(bits), v2 = v1;
            for (int step : moves) rotate_linear(v1, step);
            for (int step : moves) rotate_linear_inv(v2, step);
            if (!std::is_sorted(v1.begin(), v1.end()) && !std::is_sorted(v2.begin(), v2.end()))
                throw std::runtime_error("literal binary word failed physical replay: " + bits);
            literal_len[bits] = int(moves.size());
        }
    }

    int local_cost_12(const std::string& bits) const {
        const int len = int(bits.size());
        int worst = 0;
        for (int left = 0; left <= 12 - len; ++left) {
            std::string padded = std::string(left, '0') + bits + std::string(12 - len - left, '1');
            auto vec = labeled_binary(padded);
            Order ord(vec.begin(), vec.end());
            worst = std::max(worst, int(line_dist[line.encode(ord)]));
        }
        return worst;
    }

    int exchange_plan(int u, int v) {
        if (!u || !v) return 0;
        int key = (u << 8) | v;
        auto it = exch_memo.find(key);
        if (it != exch_memo.end()) return it->second;
        int best = 1000000;
        if (u + v <= 12) {
            best = local_cost_12(std::string(v, '1') + std::string(u, '0'));
        } else {
            if (u >= 3) best = std::min(best, v + exchange_plan(u - 3, v));
            if (v >= 3) best = std::min(best, u + exchange_plan(u, v - 3));
        }
        exch_memo[key] = best;
        return best;
    }

    int base_plan(const std::string& bits) {
        std::size_t lo = 0, hi = bits.size();
        while (lo < hi && bits[lo] == '0') ++lo;
        while (lo < hi && bits[hi - 1] == '1') --hi;
        if (lo >= hi) return 0;
        if (lo > 0 || hi < bits.size()) return base_plan(bits.substr(lo, hi - lo));
        auto it = base_memo.find(bits);
        if (it != base_memo.end()) return it->second;
        if (bits.size() <= 12) {
            int res = local_cost_12(bits);
            base_memo[bits] = res;
            return res;
        }
        int best = 1000000;
        for (std::size_t j = 0; j + 3 <= bits.size(); ++j) {
            if (j > 0 && bits[j - 1] == bits[j]) continue;
            if (bits[j] == bits[j + 1] && bits[j + 1] == bits[j + 2]) {
                bool zeros = (bits[j] == '0');
                int toll = 0;
                if (zeros) for (std::size_t x = 0; x < j; ++x) toll += (bits[x] == '1');
                else for (std::size_t x = j + 3; x < bits.size(); ++x) toll += (bits[x] == '0');
                std::string child = bits.substr(0, j) + bits.substr(j + 3);
                best = std::min(best, toll + base_plan(child));
            }
        }
        for (std::size_t j = 1; j < bits.size(); ++j) {
            std::string left = bits.substr(0, j), right = bits.substr(j);
            int l_ones = 0, r_zeros = 0;
            for (char c : left) l_ones += (c == '1');
            for (char c : right) r_zeros += (c == '0');
            best = std::min(best, base_plan(left) + base_plan(right) + exchange_plan(r_zeros, l_ones));
        }
        base_memo[bits] = best;
        return best;
    }

    int local_excess(const std::string& bits) {
        int len = base_plan(bits);
        auto it = literal_len.find(bits);
        if (it != literal_len.end()) len = std::min(len, it->second);
        return 3 * len - binary_inversions(bits);
    }

    int erasure(const std::string& bits) {
        auto it = eras_memo.find(bits);
        if (it != eras_memo.end()) return it->second;
        int best = local_excess(bits);
        const int n = int(bits.size());
        for (int i = 0; i <= n - 3; ++i) {
            for (int j = i + 3; j <= n; j += 3) {
                if (i == 0 && j == n) continue;
                int zc = 0;
                for (int x = i; x < j; ++x) zc += (bits[x] == '0');
                if (zc % 3 != 0) continue;
                std::string piece = bits.substr(i, j - i);
                std::string rem = bits.substr(0, i) + bits.substr(j);
                best = std::min(best, erasure(piece) + erasure(rem));
            }
        }
        eras_memo[bits] = best;
        return best;
    }

    int batch_price(int k, int code) {
        std::vector<int> res(k);
        int tmp = code;
        for (int j = k - 1; j >= 0; --j) {
            res[j] = tmp % 3;
            tmp /= 3;
        }
        std::vector<int> gaps(k);
        gaps[0] = res[0];
        for (int j = 0; j + 1 < k; ++j) gaps[j + 1] = (res[j + 1] - res[j] + 3) % 3;
        std::string reduced;
        for (int v : gaps) reduced += std::string(v, '1') + '0';
        int price = erasure(reduced);
        if (gaps[0] < 2) price = std::min(price, erasure("111" + reduced));
        return price;
    }
};

// --- Physical PlacementGraph solver & oracle ---

struct Position { int marks, index; };

class TwoGuardSolver {
    Line12Encoder line;
    std::vector<unsigned char> line_distance;
    std::array<int, 10> pow3{};
    std::array<std::vector<std::vector<unsigned char>>, 9> bit_cost_0guard;
    bool has_0guard = false;
    std::array<std::vector<unsigned char>, 9> inc_price;
    std::array<std::vector<unsigned char>, 9> solved;

    std::size_t state_index(int rank, int layout, int tail, int k) const {
        return (std::size_t(rank) * std::size_t(pow3[k - 1]) + std::size_t(layout))
             * std::size_t(kTailLimit + 1) + std::size_t(tail);
    }

    Position compress(const Word& word, int n, int k) const {
        const int blanks = n - k;
        while (k && word[n - 1] == n - 1) { --k; --n; }
        if (!k) return {0, 0};
        int unused = (1 << k) - 1, rank = 0, gaps = 0, gap = 0, seen = 0;
        for (int j = 0; j < n; ++j) {
            int mark = word[j] - blanks;
            if (mark < 0) { ++gap; continue; }
            if (seen) gaps = 3 * gaps + (gap % 3);
            gap = 0;
            rank = rank * (k - seen) + __builtin_popcount(unsigned(unused & ((1 << mark) - 1)));
            unused ^= (1 << mark);
            ++seen;
        }
        if (gap > kTailLimit) gap = kTailLimit - (kTailLimit + 3 - (gap % 3)) % 3;
        return {k, int(state_index(rank, gaps, gap, k))};
    }

    int padded_excess(const Word& word, int n, int area, bool trim = true) const {
        int lo = 0, hi = n;
        while (trim && lo < hi && word[lo] == lo) ++lo;
        while (trim && lo < hi && word[hi - 1] == hi - 1) --hi;
        if (hi - lo > 12) return 100;
        int worst = 0;
        for (int pad = 0; pad <= 12 - (hi - lo); ++pad) {
            Order full(12);
            std::iota(full.begin(), full.end(), 0);
            for (int j = lo; j < hi; ++j) full[pad + j - lo] = pad + word[j] - lo;
            worst = std::max(worst, 3 * int(line_distance[line.encode(full)]) - area);
        }
        return worst;
    }

public:
    explicit TwoGuardSolver(const std::string& packet0_path, const std::string& w8_0guard_path = "")
        : line_distance(line.total) {
        pow3[0] = 1;
        for (int k = 1; k <= 9; ++k) pow3[k] = 3 * pow3[k - 1];

        std::ifstream f(packet0_path, std::ios::binary);
        if (!f.read(reinterpret_cast<char*>(line_distance.data()), line_distance.size()) || f.peek() != EOF)
            throw std::runtime_error("failed reading 12-site packet0 table: " + packet0_path);

        if (!w8_0guard_path.empty() && w8_0guard_path != "-" && w8_0guard_path != "none") {
            auto raw0 = read_binary_auto(w8_0guard_path);
            std::size_t off = 0;
            for (int k = 1; k <= 8; ++k) {
                int masks = 1 << (k - 1);
                bit_cost_0guard[k].assign(pow3[k], std::vector<unsigned char>(masks, 100));
                for (int c = 0; c < pow3[k]; ++c) {
                    if (off + masks > raw0.size()) throw std::runtime_error("incomplete bit_cost_w8 file");
                    std::memcpy(bit_cost_0guard[k][c].data(), raw0.data() + off, masks);
                    off += masks;
                }
            }
            if (off != raw0.size()) throw std::runtime_error("unexpected trailing bytes in bit_cost_w8 file");
            has_0guard = true;
        }

        IncreasingPricer ip(line, line_distance);
        for (int k = 1; k <= 8; ++k) {
            inc_price[k].resize(pow3[k]);
            for (int c = 0; c < pow3[k]; ++c) {
                int p = ip.batch_price(k, c);
                int sum = 0;
                for (int x = c; x; x /= 3) sum += x % 3;
                if (p < 0 || (p - 2 * sum) % 6 != 0) throw std::runtime_error("bad increasing price parity");
                inc_price[k][c] = static_cast<unsigned char>(p);
            }
        }
        solved[0] = {0};
    }

    const std::array<std::vector<unsigned char>, 9>& increasing_prices() const { return inc_price; }

    std::vector<unsigned char> solve_widths(int max_k) {
        if (max_k < 1 || max_k > 8) throw std::runtime_error("max_k must be in 1..8");
        const unsigned nthreads = std::min(10u, std::max(1u, std::thread::hardware_concurrency()));
        std::vector<unsigned char> all_claims4;

        for (int k = 1; k <= max_k; ++k) {
            auto t0 = std::chrono::steady_clock::now();
            const int radix = pow3[k - 1];
            int orders = 1;
            for (int j = 2; j <= k; ++j) orders *= j;
            const std::size_t states = std::size_t(orders) * std::size_t(radix) * std::size_t(kTailLimit + 1);

            std::vector<Order> perms(orders, Order(k));
            std::vector<int> fmasks(orders, 0);
            {
                Order ord(k);
                std::iota(ord.begin(), ord.end(), 0);
                for (int r = 0; r < orders; ++r) {
                    perms[r] = ord;
                    std::array<int, 8> pos{};
                    for (int j = 0; j < k; ++j) pos[ord[j]] = j;
                    int fm = 0;
                    for (int m = 0; m < k - 1; ++m) if (pos[m] < pos[m + 1]) fm |= (1 << m);
                    fmasks[r] = fm;
                    std::next_permutation(ord.begin(), ord.end());
                }
            }

            std::vector<unsigned char> cost(states, 100);
            std::vector<unsigned char> lb(states, 0);

            // Pass 0: Parallel initialization from 12-site oracle, 0-guard table, 2-guard binary erasure, and rank splits
            {
                std::atomic<int> next_r{0};
                std::vector<std::thread> workers;
                for (unsigned tid = 0; tid < nthreads; ++tid) {
                    workers.emplace_back([&]() {
                        while (true) {
                            int r = next_r.fetch_add(16, std::memory_order_relaxed);
                            if (r >= orders) break;
                            int r_end = std::min(orders, r + 16);
                            for (int rank = r; rank < r_end; ++rank) {
                                const Order& order = perms[rank];
                                const int fm = fmasks[rank];
                                for (int layout = 0; layout < radix; ++layout) {
                                    for (int tail = 0; tail <= kTailLimit; ++tail) {
                                        std::array<int, 8> gaps{};
                                        gaps[k - 1] = tail;
                                        int digits = layout;
                                        for (int j = k - 2; j >= 0; --j) { gaps[j] = digits % 3; digits /= 3; }
                                        int blanks = 0;
                                        for (int j = 0; j < k; ++j) blanks += gaps[j];

                                        int area = 0, code = 0, after = 0, rsum = 0;
                                        for (int j = k - 1; j >= 0; --j) {
                                            after += gaps[j];
                                            int depth = after;
                                            for (int t = j + 1; t < k; ++t) depth += (order[t] < order[j]);
                                            area += depth;
                                            int dig = depth % 3;
                                            rsum += dig;
                                            code += pow3[order[j]] * dig;
                                        }

                                        Word word{};
                                        int n = 0, blank = 0;
                                        for (int j = 0; j < k; ++j) {
                                            word[n++] = blanks + order[j];
                                            for (int t = 0; t < gaps[j]; ++t) word[n++] = blank++;
                                        }

                                        const std::size_t id = state_index(rank, layout, tail, k);
                                        int min_poss = (2 * rsum) % 6;
                                        int local = padded_excess(word, n, area);
                                        if (n <= 12) {
                                            int oracle = (word[0] == 0 || word[n - 1] == n - 1)
                                                       ? padded_excess(word, n, area, false) : local;
                                            min_poss = std::max(min_poss, oracle);
                                        }
                                        lb[id] = static_cast<unsigned char>(min_poss);

                                        int best = local;
                                        if (has_0guard) best = std::min<int>(best, bit_cost_0guard[k][code][fm]);
                                        if (rank == 0 && tail >= kGuards) best = std::min<int>(best, inc_price[k][code]);

                                        for (int small = 1; small < k; ++small) {
                                            Word high{}, low{};
                                            int next_blank = 0, low_size = 0, first_high = n - k + small;
                                            for (int j = 0; j < n; ++j) {
                                                if (word[j] >= first_high) high[j] = word[j];
                                                else { high[j] = next_blank++; low[low_size++] = word[j]; }
                                            }
                                            auto a = compress(high, n, k - small);
                                            auto b = compress(low, low_size, small);
                                            best = std::min<int>(best, solved[a.marks][a.index] + solved[b.marks][b.index]);
                                        }
                                        auto sf = compress(word, n, k);
                                        if (sf.marks < k) best = std::min<int>(best, solved[sf.marks][sf.index]);
                                        cost[id] = static_cast<unsigned char>(best);
                                    }
                                }
                            }
                        }
                    });
                }
                for (auto& th : workers) th.join();
            }

            // Pull relaxation on physical 4-cycle moves using an immutable previous-pass snapshot (race-free)
            while (true) {
                const std::vector<unsigned char>& prev_cost = cost;
                std::vector<unsigned char> next_cost = prev_cost;
                std::atomic<std::size_t> changed{0};
                std::atomic<int> next_r{0};
                std::vector<std::thread> workers;
                for (unsigned tid = 0; tid < nthreads; ++tid) {
                    workers.emplace_back([&]() {
                        std::size_t loc_ch = 0;
                        while (true) {
                            int r = next_r.fetch_add(16, std::memory_order_relaxed);
                            if (r >= orders) break;
                            int r_end = std::min(orders, r + 16);
                            for (int rank = r; rank < r_end; ++rank) {
                                const Order& order = perms[rank];
                                for (int layout = 0; layout < radix; ++layout) {
                                    for (int tail = 0; tail <= kTailLimit; ++tail) {
                                        const std::size_t id = state_index(rank, layout, tail, k);
                                        int cur = prev_cost[id];
                                        if (cur <= lb[id]) continue;
                                        if (tail == 0 && order[k - 1] == k - 1) continue;
                                        if (tail >= 3 && prev_cost[id - 3] < cur) cur = prev_cost[id - 3];

                                        if (cur > lb[id]) {
                                            std::array<int, 8> gaps{};
                                            gaps[k - 1] = tail;
                                            int digits = layout;
                                            for (int j = k - 2; j >= 0; --j) { gaps[j] = digits % 3; digits /= 3; }
                                            int blanks = 0;
                                            for (int j = 0; j < k; ++j) blanks += gaps[j];

                                            Word word{};
                                            int n = 0, blank = 0;
                                            for (int j = 0; j < k; ++j) {
                                                word[n++] = blanks + order[j];
                                                for (int t = 0; t < gaps[j]; ++t) word[n++] = blank++;
                                            }
                                            auto sf = compress(word, n, k);
                                            if (sf.marks == k && std::size_t(sf.index) != id)
                                                cur = std::min<int>(cur, prev_cost[sf.index]);

                                            if (sf.marks == k && cur > lb[id]) {
                                                for (bool on_values : {false, true}) {
                                                    Word ord_w = word;
                                                    if (on_values) for (int j = 0; j < n; ++j) ord_w[word[j]] = j;
                                                    const int first = on_values ? std::max(0, blanks - 3) : 0;
                                                    for (int at = first; at + 4 <= n; ++at) {
                                                        for (int shift : {1, 3}) {
                                                            int pivot = at + (shift == 1 ? 0 : 3), corrected = 0;
                                                            for (int j = at; j < at + 4; ++j) if (j != pivot)
                                                                corrected += (shift == 1) ? (ord_w[pivot] > ord_w[j])
                                                                                          : (ord_w[pivot] < ord_w[j]);
                                                            const int waste = 6 - 2 * corrected;
                                                            if (waste >= cur) continue;
                                                            Word child = word;
                                                            for (int j = 0; j < 4; ++j) {
                                                                int from = at + (j + shift) % 4, to = at + j;
                                                                if (on_values) child[ord_w[from]] = to;
                                                                else child[to] = word[from];
                                                            }
                                                            int next_blank = 0;
                                                            for (int j = 0; j < n; ++j) if (child[j] < blanks) {
                                                                if (child[j] != next_blank) break;
                                                                ++next_blank;
                                                            }
                                                            if (next_blank == blanks) {
                                                                auto tgt = compress(child, n, k);
                                                                int cand = waste + (tgt.marks == k ? prev_cost[tgt.index]
                                                                                                   : solved[tgt.marks][tgt.index]);
                                                                if (cand < cur) cur = cand;
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (cur < prev_cost[id]) {
                                            next_cost[id] = static_cast<unsigned char>(cur);
                                            ++loc_ch;
                                        }
                                    }
                                }
                            }
                        }
                        changed.fetch_add(loc_ch, std::memory_order_relaxed);
                    });
                }
                for (auto& th : workers) th.join();
                cost.swap(next_cost);
                if (changed.load() == 0) break;
            }

            // Aggregate worst-case allowances for tail >= 2 across (code, fmask, claims4)
            const int num_masks = 1 << (k - 1);
            std::vector<unsigned char> table_cl4(std::size_t(pow3[k]) * num_masks * 4, 0);
            std::vector<std::vector<unsigned char>> loc_cl4(nthreads, std::vector<unsigned char>(table_cl4.size(), 0));
            {
                std::atomic<int> next_r{0};
                std::vector<std::thread> workers;
                for (unsigned tid = 0; tid < nthreads; ++tid) {
                    workers.emplace_back([&, tid]() {
                        auto& tc = loc_cl4[tid];
                        while (true) {
                            int r = next_r.fetch_add(16, std::memory_order_relaxed);
                            if (r >= orders) break;
                            int r_end = std::min(orders, r + 16);
                            for (int rank = r; rank < r_end; ++rank) {
                                const Order& order = perms[rank];
                                const int fm = fmasks[rank];
                                for (int layout = 0; layout < radix; ++layout) {
                                    for (int tail = 0; tail <= kTailLimit; ++tail) {
                                        const std::size_t id = state_index(rank, layout, tail, k);
                                        const int cval = cost[id];
                                        if (cval < lb[id]) throw std::runtime_error("cost undercut oracle/parity lb");

                                        std::array<int, 8> gaps{};
                                        gaps[k - 1] = tail;
                                        int digits = layout;
                                        for (int j = k - 2; j >= 0; --j) { gaps[j] = digits % 3; digits /= 3; }
                                        int blanks = 0;
                                        for (int j = 0; j < k; ++j) blanks += gaps[j];

                                        int code = 0, after = 0, rsum = 0;
                                        for (int j = k - 1; j >= 0; --j) {
                                            after += gaps[j];
                                            int depth = after;
                                            for (int t = j + 1; t < k; ++t) depth += (order[t] < order[j]);
                                            int dig = depth % 3;
                                            rsum += dig;
                                            code += pow3[order[j]] * dig;
                                        }
                                        if ((cval - 2 * rsum) % 6 != 0) throw std::runtime_error("wrong cost parity");
                                        if (tail < kGuards) continue;

                                        Word word{};
                                        int n = 0, blank = 0;
                                        for (int j = 0; j < k; ++j) {
                                            word[n++] = blanks + order[j];
                                            for (int t = 0; t < gaps[j]; ++t) word[n++] = blank++;
                                        }
                                        std::array<int, 3> pos{};
                                        for (int j = 0; j < n; ++j)
                                            if (word[j] >= blanks && word[j] < blanks + 3) pos[word[j] - blanks] = j;
                                        int nb = (k >= 2 && std::abs(pos[0] - pos[1]) == 1)
                                               + 2 * (k >= 3 && std::abs(pos[1] - pos[2]) == 1);

                                        const std::size_t base_f = std::size_t(code) * num_masks + fm;
                                        for (int cl = 0; cl < 4; ++cl) {
                                            if ((cl & ~nb) == 0) {
                                                const std::size_t idx_c = base_f * 4 + cl;
                                                if (cval > tc[idx_c]) tc[idx_c] = static_cast<unsigned char>(cval);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    });
                }
                for (auto& th : workers) th.join();
                for (unsigned tid = 0; tid < nthreads; ++tid)
                    for (std::size_t i = 0; i < table_cl4.size(); ++i)
                        table_cl4[i] = std::max(table_cl4[i], loc_cl4[tid][i]);
            }

            all_claims4.insert(all_claims4.end(), table_cl4.begin(), table_cl4.end());
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            int max_full = 0;
            for (std::size_t i = 0; i < table_cl4.size(); i += 4) max_full = std::max<int>(max_full, table_cl4[i]);
            std::printf("  [build k=%d] %zu physical states solved & verified in %.2fs (max cl=0 excess = %d)\n",
                        k, states, el, max_full);

            if (k < max_k) solved[k] = std::move(cost);
        }
        return all_claims4;
    }
};

// --- Loaded Table Wrapper (single claims4 binary serves both cl=0 full-mask and cl=0..3 claims) ---

struct Claims4Table {
    std::array<int, 10> pow3{};
    std::array<std::vector<unsigned char>, 9> cl4;

    explicit Claims4Table(const std::string& path) {
        pow3[0] = 1;
        for (int k = 1; k <= 9; ++k) pow3[k] = 3 * pow3[k - 1];
        auto raw = read_binary_auto(path);
        std::size_t off = 0;
        for (int k = 1; k <= 8; ++k) {
            std::size_t sz = std::size_t(pow3[k]) * (1u << (k - 1)) * 4;
            if (off + sz > raw.size()) throw std::runtime_error("truncated claims4 table: " + path);
            cl4[k].assign(raw.begin() + off, raw.begin() + off + sz);
            off += sz;
        }
        if (off != raw.size()) throw std::runtime_error("unexpected extra bytes in claims4 table: " + path);
    }

    int get_full(int k, int code, int fmask) const {
        return cl4[k][(std::size_t(code) * (1u << (k - 1)) + fmask) * 4];
    }
    int get_cl4(int k, int code, int fmask, int cl) const {
        return cl4[k][(std::size_t(code) * (1u << (k - 1)) + fmask) * 4 + cl];
    }
};

void run_verify_table(const std::string& packet0_path, const std::string& claims4_path) {
    std::cout << "=== [1/2] Verifying Two-Guard Full-Mask + 4-Claim Table Against Physical Oracle ===\n";
    Claims4Table ts(claims4_path);

    // 1. Check parity and claim monotonicity on all 4,031,076 entries
    std::size_t total_entries = 0;
    for (int k = 1; k <= 8; ++k) {
        const int masks = 1 << (k - 1);
        for (int code = 0; code < ts.pow3[k]; ++code) {
            int rsum = 0;
            for (int x = code; x; x /= 3) rsum += x % 3;
            for (int fm = 0; fm < masks; ++fm) {
                for (int cl = 0; cl < 4; ++cl) {
                    int v = ts.get_cl4(k, code, fm, cl);
                    if (cl == 0) {
                        if ((v - 2 * rsum) % 6 != 0)
                            throw std::runtime_error("parity check failed in cl=0 full-mask table");
                    } else if (v != 0 && (v - 2 * rsum) % 6 != 0) {
                        throw std::runtime_error("parity check failed in nonempty cl>0 entry");
                    }
                    for (int sup = 0; sup < 4; ++sup) {
                        if ((cl & ~sup) == 0 && ts.get_cl4(k, code, fm, sup) > v)
                            throw std::runtime_error("claim monotonicity failed in stored table");
                    }
                    ++total_entries;
                }
            }
        }
    }
    std::printf("  [PASS] All %zu table entries (k=1..8) satisfy (cost - 2*rsum) %% 6 == 0 and claim monotonicity.\n",
                total_entries);

    // 2. Replay all 72 binary erasure words on distinct labels, verify 9,840 increasing prices,
    //    and solve k = 1..6 (926,945 physical states) directly from w4_packet_radius_0.bin to cross-check!
    TwoGuardSolver oracle(packet0_path);
    const auto& inc = oracle.increasing_prices();
    for (int k = 1; k <= 8; ++k) {
        int all_ones = (1 << (k - 1)) - 1;
        for (int code = 0; code < ts.pow3[k]; ++code) {
            if (ts.get_full(k, code, all_ones) > inc[k][code])
                throw std::runtime_error("stored increasing allowance exceeds 2-guard binary erasure price");
        }
    }
    std::printf("  [PASS] All 72 literal binary words replayed on distinct labels; all 9,840 increasing allowances <= inc_price.\n");

    auto fresh_k6 = oracle.solve_widths(6);
    std::size_t off = 0;
    for (int k = 1; k <= 6; ++k) {
        std::size_t sz = ts.cl4[k].size();
        for (std::size_t i = 0; i < sz; ++i) {
            // Note: fresh_k6 did not load bit_cost_w8.bin, whereas k <= 6 fits inside n <= 12..30; check stored <= fresh_k6
            // AND at k <= 4 (n <= 12 + tail), exact equality!
            if (ts.cl4[k][i] > fresh_k6[off + i])
                throw std::runtime_error("stored table exceeds unseeded physical PlacementGraph at k <= 6");
            if (k <= 4 && ts.cl4[k][i] != fresh_k6[off + i])
                throw std::runtime_error("stored table mismatches exact oracle at k <= 4");
        }
        off += sz;
    }
    std::printf("  [PASS] Exact oracle equality through k=4 and one-sided comparison (stored <= unseeded) through k=6 (926,945 states).\n"
                "         (Use `build <packet0.bin> <bit_cost_w8.bin.gz|none> <out.bin.gz>` for full two-sided rebuild verification.)\n\n");
}

// --- Exact Finite-State Rate & Extremal Periodic Pattern Certifiers ---

void prove_1phase_10_9(const Claims4Table& ts, unsigned nthreads) {
    constexpr int STATES = 2187 * 64; // 139,968
    using Hist1 = std::array<int, W>;
    auto dom1 = [](const Hist1& a, const Hist1& b) {
        for (int j = 0; j < W; ++j) if (a[j] < b[j]) return false;
        return true;
    };
    auto retain1 = [&](std::vector<Hist1>& vec, const Hist1& h) {
        for (const auto& a : vec) if (dom1(a, h)) return;
        vec.erase(std::remove_if(vec.begin(), vec.end(), [&](const Hist1& a) { return dom1(h, a); }), vec.end());
        vec.push_back(h);
    };

    std::vector<Hist1> batch1(6561 * 128);
    for (int rw = 0; rw < 6561; ++rw)
        for (int bw = 0; bw < 128; ++bw)
            for (int k = 1; k <= W; ++k)
                batch1[rw * 128 + bw][W - k] = ts.get_full(k, rw % ts.pow3[k], bw & ((1 << (k - 1)) - 1));

    std::vector<std::vector<Hist1>> cur(STATES), snap50;
    Hist1 init{};
    init.fill(10000);
    init[W - 1] = 0;
    cur[0].push_back(init);

    int max_ic = 0, max_ic_geq4 = 0;
    for (int s = 1; s <= 59; ++s) {
        std::vector<std::vector<Hist1>> nxt(STATES);
        std::atomic<int> next_dst{0};
        std::vector<std::thread> workers;
        for (unsigned tid = 0; tid < nthreads; ++tid) {
            workers.emplace_back([&]() {
                while (true) {
                    int d0 = next_dst.fetch_add(256, std::memory_order_relaxed);
                    if (d0 >= STATES) break;
                    int d1 = std::min(STATES, d0 + 256);
                    for (int dst = d0; dst < d1; ++dst) {
                        int r_dst = dst >> 6, b_dst = dst & 63;
                        int nr = r_dst % 3, nb = b_dst & 1;
                        if (s == 1 && nb != 0) continue;
                        int r_low6 = r_dst / 3, b_low5 = b_dst >> 1;
                        auto& dvec = nxt[dst];
                        for (int top_r = 0; top_r < 3; ++top_r) {
                            int r_suf = top_r * 729 + r_low6, rw = 3 * r_suf + nr;
                            for (int top_b = 0; top_b < 2; ++top_b) {
                                int b_suf = (top_b << 5) | b_low5;
                                int st = (r_suf << 6) | b_suf;
                                if (cur[st].empty()) continue;
                                const Hist1& bc = batch1[rw * 128 + (((b_suf << 1) | nb) & 127)];
                                for (const auto& old : cur[st]) {
                                    Hist1 h{};
                                    int best = 100000;
                                    for (int j = 0; j < W; ++j) best = std::min(best, old[j] + bc[j]);
                                    for (int j = 0; j < W - 1; ++j) h[j] = old[j + 1];
                                    h[W - 1] = best;
                                    retain1(dvec, h);
                                }
                            }
                        }
                        std::sort(dvec.begin(), dvec.end());
                    }
                }
            });
        }
        for (auto& th : workers) th.join();
        cur.swap(nxt);

        int mv = 0;
        std::size_t hc = 0;
        for (const auto& g : cur) {
            hc += g.size();
            for (const auto& h : g) mv = std::max(mv, h[W - 1]);
        }
        max_ic = std::max(max_ic, 9 * mv - 10 * s);
        if (s >= 4) max_ic_geq4 = std::max(max_ic_geq4, 9 * mv - 10 * s);
        if (s == 50) snap50 = cur;
        if (s == 59) {
            for (int st = 0; st < STATES; ++st) {
                if (cur[st].size() != snap50[st].size())
                    throw std::runtime_error("1-phase s=50 -> s=59 size mismatch");
                for (std::size_t i = 0; i < cur[st].size(); ++i)
                    for (int j = 0; j < W; ++j)
                        if (cur[st][i][j] - snap50[st][i][j] != 10)
                            throw std::runtime_error("1-phase s=50 -> s=59 shift != +10");
            }
            if (max_ic != 80 || max_ic_geq4 != 44)
                throw std::runtime_error("unexpected 1-phase intercepts");
            std::printf("  [PASS 1-PHASE] Exact history-set invariance s0=50 -> s=59 (+10, %zu Pareto histories):\n", hc);
            std::printf("                 9 * H_2^{full}(s) <= 10 * s + 80 (s >= 0);  <= 10 * s + 44 (s >= 4).\n");
        }
    }
}

using Hist3 = std::array<int, 3 * W>;
bool dom3(const Hist3& a, const Hist3& b) {
    int sum = 0;
    for (int p = 0; p < 3; ++p) {
        int least = 10000000;
        for (int j = p * W; j < (p + 1) * W; ++j) least = std::min(least, a[j] - b[j]);
        sum += least;
    }
    return sum >= 0;
}
void retain3(std::vector<Hist3>& dest, const Hist3& h) {
    for (const auto& a : dest) if (dom3(a, h)) return;
    dest.erase(std::remove_if(dest.begin(), dest.end(), [&](const Hist3& a) { return dom3(h, a); }), dest.end());
    dest.push_back(h);
}
Hist3 normalize_one(Hist3 h, int slope_shift) {
    int sum = -slope_shift;
    for (int p = 0; p < 2; ++p) {
        int shift = h[(p + 1) * W - 1];
        for (int j = p * W; j < (p + 1) * W; ++j) h[j] -= shift;
        sum += shift;
    }
    for (int j = 2 * W; j < 3 * W; ++j) h[j] += sum;
    return h;
}

void prove_3phase_PDN(const Claims4Table& ts, int scale, int wP, int wNplus, int wD, int wNminus,
                      int expected_ic, unsigned nthreads) {
    auto t0 = std::chrono::steady_clock::now();
    constexpr int NUM_R = 2187;
    constexpr int NUM_SUB = 32 * 4;
    constexpr int TOT_ST = NUM_R * NUM_SUB; // 279,936

    std::vector<Hist3> batch3(6561 * 128 * 4);
    for (int rw = 0; rw < 6561; ++rw) {
        for (int bw = 0; bw < 128; ++bw) {
            for (int cl = 0; cl < 4; ++cl) {
                Hist3& c = batch3[(rw * 128 + bw) * 4 + cl];
                for (int ph = 0; ph < 3; ++ph) {
                    int t = rw, code = 0;
                    for (int k = 1; k <= W; ++k) {
                        code += ((t % 3 + ph) % 3) * ts.pow3[k - 1];
                        t /= 3;
                        int fm = bw & ((1 << (k - 1)) - 1);
                        int eff_cl = (k == 1) ? 0 : ((k == 2) ? (cl & 1) : cl);
                        c[(ph + 1) * W - k] = scale * ts.get_cl4(k, code, fm, eff_cl);
                    }
                }
            }
        }
    }

    std::vector<std::vector<Hist3>> cur(TOT_ST), earlier(TOT_ST);
    Hist3 init{};
    for (int ph = 0; ph < 3; ++ph) {
        std::fill_n(init.begin() + ph * W, W - 1, 10000000);
        init[(ph + 1) * W - 1] = 0;
    }
    cur[0].push_back(init);

    int max_ic = 0;
    for (int s = 1; s <= 60; ++s) {
        std::vector<std::vector<Hist3>> nxt(TOT_ST);
        std::atomic<int> next_dst{0};
        std::vector<std::thread> workers;
        for (unsigned tid = 0; tid < nthreads; ++tid) {
            workers.emplace_back([&]() {
                while (true) {
                    int d0 = next_dst.fetch_add(256, std::memory_order_relaxed);
                    if (d0 >= TOT_ST) break;
                    int d1 = std::min(TOT_ST, d0 + 256);
                    for (int dst = d0; dst < d1; ++dst) {
                        int r_dst = dst / NUM_SUB, sub_dst = dst % NUM_SUB;
                        int b_new5 = sub_dst >> 2, kind = sub_dst & 3, nr = r_dst % 3;
                        if (s == 1 && kind != 0) continue;

                        int r_low6 = r_dst / 3, prev_r = r_low6 % 3;
                        if (kind == 2 && nr != prev_r) continue;
                        if (kind == 3 && nr != (prev_r + 2) % 3) continue;
                        if (wNminus == 0 && kind == 3) continue;
                        if (wNplus == 0 && kind == 2) continue;

                        int prev_bit_req = b_new5 & 1, b_low4 = b_new5 >> 1;
                        int nb = (kind == 1 || kind == 2) ? 1 : 0;
                        int reward = 0;
                        if (s > 1) {
                            if (nb == 1 && nr == prev_r) reward += wP + (kind == 2 ? wNplus : 0);
                            if (nb == 0) reward += wD + (kind == 3 ? wNminus : 0);
                        }

                        auto& dvec = nxt[dst];
                        for (int top_r = 0; top_r < 3; ++top_r) {
                            int r_suf = top_r * 729 + r_low6, rw = 3 * r_suf + nr;
                            for (int last_kind = 0; last_kind < 4; ++last_kind) {
                                int lbit = (last_kind == 1 || last_kind == 2) ? 1 : 0;
                                if (s > 2 && lbit != prev_bit_req) continue;
                                if (s == 2 && (last_kind != 0 || prev_bit_req != 0)) continue;
                                if ((last_kind == 2 && kind == 3) || (last_kind == 3 && kind == 2)) continue;
                                int cl = (s == 2) ? (kind >= 2 ? 1 : 0) : (2 * (last_kind >= 2) + (kind >= 2));
                                for (int top_b = 0; top_b < 2; ++top_b) {
                                    int b_old5 = (top_b << 4) | b_low4;
                                    int st = r_suf * NUM_SUB + ((b_old5 << 2) | last_kind);
                                    if (cur[st].empty()) continue;
                                    int bw = (b_old5 << 2) | (lbit << 1) | nb;
                                    const Hist3& bc = batch3[(rw * 128 + bw) * 4 + cl];
                                    for (const auto& old : cur[st]) {
                                        Hist3 h{};
                                        for (int ph = 0; ph < 3; ++ph) {
                                            int start = ph * W, best = 10000000;
                                            for (int j = start; j < start + W; ++j) best = std::min(best, old[j] + bc[j]);
                                            std::copy_n(old.begin() + start + 1, W - 1, h.begin() + start);
                                            h[start + W - 1] = best;
                                        }
                                        for (int j = 0; j < W; ++j) h[j] += reward;
                                        retain3(dvec, h);
                                    }
                                }
                            }
                        }
                    }
                }
            });
        }
        for (auto& th : workers) th.join();
        cur.swap(nxt);

        int step_max = -10000000;
        for (int st = 0; st < TOT_ST; ++st)
            for (const auto& h : cur[st])
                step_max = std::max(step_max, h[W - 1] + h[2 * W - 1] + h[3 * W - 1] - 3 * scale * s);
        max_ic = std::max(max_ic, step_max);

        if (s >= 16 && s % 2 == 0) {
            std::atomic<int> next_st{0};
            std::atomic<std::size_t> surviving{0};
            std::vector<std::thread> pworkers;
            const int shift = 3 * scale * s;
            for (unsigned tid = 0; tid < nthreads; ++tid) {
                pworkers.emplace_back([&]() {
                    std::size_t loc_surv = 0;
                    while (true) {
                        int s0 = next_st.fetch_add(256, std::memory_order_relaxed);
                        if (s0 >= TOT_ST) break;
                        int s1 = std::min(TOT_ST, s0 + 256);
                        for (int st = s0; st < s1; ++st) {
                            if (cur[st].empty()) continue;
                            auto& ear = earlier[st];
                            std::vector<Hist3> kept_raw;
                            for (const auto& h : cur[st]) {
                                Hist3 hn = normalize_one(h, shift);
                                bool cov = false;
                                for (const auto& a : ear) if (dom3(a, hn)) { cov = true; break; }
                                if (!cov) kept_raw.push_back(h);
                            }
                            for (const auto& h : kept_raw) retain3(ear, normalize_one(h, shift));
                            cur[st].swap(kept_raw);
                            loc_surv += cur[st].size();
                        }
                    }
                    surviving.fetch_add(loc_surv, std::memory_order_relaxed);
                });
            }
            for (auto& th : pworkers) th.join();
            if (surviving.load() == 0) {
                std::size_t tot_ear = 0;
                for (const auto& ear : earlier) tot_ear += ear.size();
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (max_ic != expected_ic)
                    throw std::runtime_error("unexpected 3-phase intercept: got " + std::to_string(max_ic));
                std::printf("  [PASS 3-PHASE] %d*(C0+C1+C2) + %d*P + %d*N_+ + %d*D + %d*N_- <= %d*s + %d\n"
                            "                 (closed at s=%d, %zu normalized histories, %.1fs).\n",
                            scale, wP, wNplus, wD, wNminus, 3 * scale, max_ic, s, tot_ear, el);
                return;
            }
        }
    }
    throw std::runtime_error("3-phase finite-state induction failed to close by s=60");
}

std::pair<int, int> exact_periodic_phase(const Claims4Table& ts, const int* r, const int* b, int L, int ph) {
    int bc[16][9]{};
    for (int t = 0; t < L; ++t) {
        for (int k = 1; k <= W; ++k) {
            int code = 0, fm = 0;
            for (int m = 0; m < k; ++m) {
                int idx = (t - m + 8 * L) % L;
                code += ((r[idx] + ph) % 3) * ts.pow3[m];
                if (m < k - 1 && b[idx]) fm |= (1 << m);
            }
            bc[t][k] = ts.get_full(k, code, fm);
        }
    }
    constexpr int MAX_M = 64;
    std::vector<int> dp(MAX_M * L + 1, 100000000);
    dp[0] = 0;
    std::array<std::array<int, W - 1>, MAX_M + 1> diffs{};
    for (int m = 1; m <= MAX_M; ++m) {
        for (int step = (m - 1) * L + 1; step <= m * L; ++step) {
            int t = (step - 1) % L, best = 100000000;
            for (int k = 1; k <= W && k <= step; ++k) best = std::min(best, dp[step - k] + bc[t][k]);
            dp[step] = best;
        }
        int base = m * L;
        if (base >= W) {
            for (int j = 0; j < W - 1; ++j) diffs[m][j] = dp[base] - dp[base - 1 - j];
            for (int m0 = 2; m0 < m; ++m0) {
                if (m0 * L >= W && diffs[m0] == diffs[m]) {
                    int num = dp[m * L] - dp[m0 * L], den = m - m0;
                    int g = std::gcd(num, den);
                    return {num / g, den / g};
                }
            }
        }
    }
    throw std::runtime_error("periodic DP failed to converge");
}

void verify_extremal_patterns(const Claims4Table& ts) {
    // 1. Extremal 3-phase pure increasing pattern: L=3, r=(2,1,0), b=(1,1,1) -> (C0,C1,C2) = (3,3,3), rate 1
    const int r3[3] = {2, 1, 0}, b3[3] = {1, 1, 1};
    auto a0 = exact_periodic_phase(ts, r3, b3, 3, 0);
    auto a1 = exact_periodic_phase(ts, r3, b3, 3, 1);
    auto a2 = exact_periodic_phase(ts, r3, b3, 3, 2);
    if (a0 != std::make_pair(3, 1) || a1 != std::make_pair(3, 1) || a2 != std::make_pair(3, 1))
        throw std::runtime_error("unexpected rate on L=3 r=210 b=111");

    // 2. Simultaneous extremal 1-phase (10/9) AND 3-phase descent-ceiling (w_D = 3) pattern:
    //    L=9, r=(1,0,2,1,0,0,1,0,0), b=(1,1,1,1,1,0,1,1,0) -> P=0, D=2, C0=10, C0+C1+C2=24 -> 2*24 + 3*2 = 54 = 6*9!
    const int r9[9] = {1, 0, 2, 1, 0, 0, 1, 0, 0};
    const int b9[9] = {1, 1, 1, 1, 1, 0, 1, 1, 0};
    auto p0 = exact_periodic_phase(ts, r9, b9, 9, 0);
    auto p1 = exact_periodic_phase(ts, r9, b9, 9, 1);
    auto p2 = exact_periodic_phase(ts, r9, b9, 9, 2);
    if (p0 != std::make_pair(10, 1) || p1.second != 1 || p2.second != 1 || (p0.first + p1.first + p2.first) != 24)
        throw std::runtime_error("unexpected rate on L=9 r=102100100 b=111110110");
    std::printf("  [PASS CYCLES]  Extremal L=3 (r=210, b=111): (C0,C1,C2)=(%d,%d,%d) -> 3-phase slope = 1 (P=0, D=0).\n",
                a0.first, a1.first, a2.first);
    std::printf("  [PASS CYCLES]  Extremal L=9 (r=102100100, b=111110110): (C0,C1,C2)=(%d,%d,%d), sum=24, P=0, D=2\n"
                "                 -> 1-phase slope = 10/9 (sharp) AND 2*(C0+C1+C2) + 3*D = 54 = 6*L (w_D=3 sharp!).\n",
                p0.first, p1.first, p2.first);
}

void run_verify_rates(const std::string& claims4_path) {
    std::cout << "=== [2/2] Certifying Exact Finite-State Rates & Extremal Periodic Obstructions ===\n";
    const unsigned nthreads = std::min(10u, std::max(1u, std::thread::hardware_concurrency()));
    Claims4Table ts(claims4_path);
    prove_1phase_10_9(ts, nthreads);
    prove_3phase_PDN(ts, 1, 1, 0, 1, 0, 19, nthreads);
    prove_3phase_PDN(ts, 2, 2, 1, 3, 1, 40, nthreads);
    verify_extremal_patterns(ts);
}

void usage(const char* prog) {
    std::cerr << "Usage:\n"
              << "  " << prog << " build <packet0.bin> <bit_cost_w8.bin[.gz]> <out_claims4.bin[.gz]> [max_k=8]\n"
              << "  " << prog << " verify-table <packet0.bin> <claims4.bin[.gz]>\n"
              << "  " << prog << " verify-rates <claims4.bin[.gz]>\n"
              << "  " << prog << " all <packet0.bin> <claims4.bin[.gz]>\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 3) {
            usage(argv[0]);
            return 1;
        }
        const std::string mode = argv[1];
        if (mode == "build") {
            if (argc < 5 || argc > 6) { usage(argv[0]); return 1; }
            int max_k = (argc == 6) ? std::stoi(argv[5]) : 8;
            std::printf("=== Building Two-Guard Full-Mask + 4-Claim Batch Table (1 <= k <= %d) ===\n", max_k);
            TwoGuardSolver solver(argv[2], argv[3]);
            auto blob = solver.solve_widths(max_k);
            write_binary_auto(argv[4], blob);
            std::printf("[SUCCESS] Wrote %zu uncompressed bytes to %s\n", blob.size(), argv[4]);
            return 0;
        }
        if (mode == "verify-table") {
            if (argc != 4) { usage(argv[0]); return 1; }
            run_verify_table(argv[2], argv[3]);
            return 0;
        }
        if (mode == "verify-rates") {
            if (argc != 3) { usage(argv[0]); return 1; }
            run_verify_rates(argv[2]);
            return 0;
        }
        if (mode == "all") {
            if (argc != 4) { usage(argv[0]); return 1; }
            run_verify_table(argv[2], argv[3]);
            run_verify_rates(argv[3]);
            return 0;
        }
        usage(argv[0]);
        return 1;
    } catch (const std::exception& ex) {
        std::cerr << "[FATAL] " << ex.what() << "\n";
        return 1;
    }
}
