// Finite upper bounds for stable gatherings, retaining literal depths zero and one.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace wrapped4_depth {
using Byte = std::uint8_t;
using History = std::array<Byte, 8>;
using Layer = std::vector<std::vector<History>>;

std::vector<Byte> read_block(std::ifstream& in, int size) {
    std::vector<Byte> bytes(size);
    if (!in.read(reinterpret_cast<char*>(bytes.data()), size))
        throw std::runtime_error("Incomplete batch price file");
    return bytes;
}

struct DepthPrices {
    std::array<int, 9> radix{1};
    std::array<std::vector<Byte>, 9> prices;
    std::array<std::vector<Byte>, 9> zero_cost, one_cost, two_cost;

    int concrete(int size, int code, int mask, int guards, int claims) const {
        int key = (code << (size-1))+mask;
        int price = zero_cost[size][key];
        if (guards >= 1 && size <= 7)
            price = std::min<int>(price, one_cost[size][4*code+(mask&3)]);
        if (guards >= 2)
            price = std::min<int>(price, two_cost[size][4*key+claims]);
        return price;
    }

    DepthPrices(const char* zero_path, const char* one_path, const char* two_path) {
        std::ifstream zero(zero_path, std::ios::binary), one(one_path, std::ios::binary),
                      two(two_path, std::ios::binary);
        int ternary = 1;
        for (int size = 1; size <= 8; ++size) {
            ternary *= 3;
            radix[size] = 5 * radix[size-1];
            int masks = 1 << (size-1);
            zero_cost[size] = read_block(zero, ternary*masks);
            if (size <= 7) one_cost[size] = read_block(one, 4*ternary);
            two_cost[size] = read_block(two, 4*ternary*masks);
            prices[size].resize(radix[size]);
            for (int word = 0; word < radix[size]; ++word) {
                std::array<int, 8> digits{};
                int quotient = word;
                for (int j = size-1; j >= 0; --j) {
                    digits[j] = quotient % 5;
                    quotient /= 5;
                }
                int guards = 2, code = 0, required = 0, allowed = 0;
                for (int j = 0; j < size; ++j) {
                    int current = digits[j];
                    guards = std::min(guards, current);
                    code = 3*code + (current < 2 ? current : current-2);
                    if (j) {
                        int previous = digits[j-1];
                        bool determined = previous < 2 || current < 2;
                        bool decreasing_source = previous <= current;
                        required = 2*required + (determined && decreasing_source);
                        allowed = 2*allowed + (!determined || decreasing_source);
                    }
                }
                int worst = 0;
                for (int mask = required; mask < masks; ++mask) {
                    if ((mask & required) != required || (mask & ~allowed)) continue;
                    worst = std::max(worst, concrete(size, code, mask, guards, 0));
                }
                prices[size][word] = worst;
            }
        }
        if (zero.peek() != EOF || one.peek() != EOF || two.peek() != EOF)
            throw std::runtime_error("Unexpected trailing prices");
    }

    int individual(const std::vector<int>& depths) const {
        std::vector<int> best(depths.size()+1, 0);
        for (std::size_t end = 1; end <= depths.size(); ++end) {
            best[end] = 10000;
            int word = 0;
            for (int k = 1; k <= 8 && std::size_t(k) <= end; ++k) {
                int d = depths[end-k];
                if (d < 0) throw std::runtime_error("Negative removal depth");
                int digit = d < 2 ? d : 2+d%3;
                word += radix[k-1]*digit;
                best[end] = std::min(best[end], best[end-k]+prices[k][word]);
            }
        }
        return best.back();
    }
};

bool dominates(const History& upper, const History& lower) {
    for (int j = 0; j < 8; ++j)
        if (upper[j] < lower[j]) return false;
    return true;
}

void insert(std::vector<History>& histories, const History& current) {
    for (const auto& item : histories)
        if (dominates(item, current)) return;
    histories.erase(std::remove_if(histories.begin(), histories.end(),
        [&](const History& h) { return dominates(current, h); }), histories.end());
    histories.push_back(current);
}

void bounds(const DepthPrices& table, int guard, int length) {
    History start{};
    start.fill(250);
    start.back() = 0;
    Layer previous(1);
    previous[0].push_back(start);
    for (int s = 1; s <= length; ++s) {
        Layer next(table.radix[std::min(s, 7)]);
        int worst = 0;
        for (std::size_t suffix = 0; suffix < previous.size(); ++suffix) {
            if (previous[suffix].empty()) continue;
            for (int digit = guard; digit < 5; ++digit) {
                int word = 5*int(suffix)+digit;
                auto& destination = next[word % table.radix[7]];
                std::array<int, 9> price{};
                int limit = std::min(s, 8);
                for (int k = 1; k <= limit; ++k)
                    price[k] = table.prices[k][word % table.radix[k]];
                for (const History& old : previous[suffix]) {
                    History candidate{};
                    std::copy(old.begin()+1, old.end(), candidate.begin());
                    int value = 250;
                    for (int k = 1; k <= limit; ++k)
                        value = std::min(value, old[8-k]+price[k]);
                    candidate.back() = value;
                    worst = std::max(worst, value);
                    insert(destination, candidate);
                }
            }
        }
        std::cout << "Guard " << guard << " length " << s << " excess " << worst << '\n';
        previous = std::move(next);
    }
}

// Any partition of a suffix gives a valid upper bound on its optimal price.
std::vector<int> suffix_bounds(const DepthPrices& table, int guard, int size) {
    std::vector<int> upper(size+1, 0);
    for (int k = 1; k <= std::min(size, 8); ++k) {
        for (int code = 0; code < table.radix[k]; ++code) {
            std::vector<int> depths(k);
            int digits = code;
            bool allowed = true;
            for (int j = k-1; j >= 0; --j) {
                int symbol = digits%5;
                digits /= 5;
                if (symbol < guard) { allowed = false; break; }
                depths[j] = symbol < 2 ? symbol : symbol == 4 ? 2 : symbol+1;
            }
            if (allowed) upper[k] = std::max(upper[k], table.individual(depths));
        }
    }
    for (int k = 9; k <= size; ++k) {
        upper[k] = 250;
        for (int j = 1; j <= k/2; ++j)
            upper[k] = std::min(upper[k], upper[j]+upper[k-j]);
    }
    return upper;
}

void high_words(const DepthPrices& table, int guard, int threshold, std::string& word,
                int filled, int suffix, const History& old, const std::vector<int>& upper) {
    if (old.back()+upper[word.size()-filled] < threshold) return;
    if (filled == int(word.size())) {
        if (old.back() >= threshold) std::cout << int(old.back()) << ' ' << word << '\n';
        return;
    }
    for (int digit = guard; digit < 5; ++digit) {
        int extended = 5*suffix+digit, best = 250;
        for (int k = 1; k <= std::min(filled+1, 8); ++k)
            best = std::min(best, old[8-k]+table.prices[k][extended % table.radix[k]]);
        History next;
        std::copy(old.begin()+1, old.end(), next.begin());
        next.back() = best;
        word[filled] = char('0'+digit);
        high_words(table, guard, threshold, word, filled+1, extended % table.radix[7], next, upper);
    }
}
}

#ifndef WRAPPED4_DEPTH_LIBRARY
int main(int argc, char** argv) {
    using namespace wrapped4_depth;
    if (argc != 5 && argc != 8) {
        std::cerr << "Usage: verify_stable_depth_bounds ZERO ONE TWO LENGTH|probe|words GUARD SIZE MINIMUM\n";
        return 2;
    }
    DepthPrices prices(argv[1], argv[2], argv[3]);
    if (argc == 8) {
        if (std::string(argv[4]) != "words") return 2;
        int guard = std::stoi(argv[5]), size = std::stoi(argv[6]), threshold = std::stoi(argv[7]);
        if (size < 1 || size > 20 || guard < 0 || guard > 1 || threshold < 1) return 2;
        std::string word(size, '0');
        History init;
        init.fill(250);
        init.back() = 0;
        high_words(prices, guard, threshold, word, 0, 0, init, suffix_bounds(prices, guard, size));
        return 0;
    }
    if (std::string(argv[4]) == "probe") {
        int size;
        while (std::cin >> size) {
            if (size < 0 || size > 53) return 2;
            std::vector<int> depths(size);
            for (int& d : depths) if (!(std::cin >> d)) return 2;
            std::cout << prices.individual(depths) << '\n';
        }
        return std::cin.eof() ? 0 : 2;
    }
    int length = std::stoi(argv[4]);
    if (length < 1 || length > 26) return 2;
    for (int guard : {0, 1}) bounds(prices, guard, length);
}
#endif
