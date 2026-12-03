#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <vector>

// A state retains the last two letter-pairs and boundary bank sets at
// the last three pair positions.  There are exactly 2^20 possible states.
static uint32_t pack(unsigned last, unsigned before, unsigned a, unsigned b, unsigned c) {
  return last | (before << 4) | (a << 8) | (b << 12) | (c << 16);
}
static unsigned image(unsigned mask, unsigned matrix) {
  unsigned result = 0;
  for (unsigned i = 0; i < 4; ++i)
    if (mask & (1u << i)) result |= (matrix >> (4 * i)) & 15;
  return result;
}
static std::string pair_word(unsigned pair) {
  const std::string alphabet = "IABC";
  return std::string(1, alphabet[pair / 4]) + alphabet[pair % 4];
}

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  std::ifstream input(argv[1]);
  std::vector<unsigned> t2(16), t4(256), t6(4096), anchor(256);
  for (auto* row : {&t2, &t4, &t6, &anchor})
    for (auto& value : *row) if (!(input >> value)) return 3;
  const uint32_t unset = 0xffffffffu, initial = 0xfffffffeu;
  std::vector<uint32_t> parent(1u << 20, unset);
  std::queue<uint32_t> pending;
  for (unsigned first = 0; first < 16; ++first) for (unsigned last = 0; last < 16; ++last) {
    const unsigned word = 16 * first + last;
    if (word == 4 * (4 * (4 * 2 + 1) + 0) + 0 ||
        word == 4 * (4 * (4 * 2 + 0) + 3) + 3) continue; // BAII, BICC
    const auto state = pack(last, first, anchor[word], 0, 0);
    if (parent[state] == unset) {
      parent[state] = initial;
      pending.push(state);
    }
  }
  uint64_t states = 0, transitions = 0;
  while (!pending.empty()) {
    const auto state = pending.front(); pending.pop(); ++states;
    const unsigned last = state & 15, before = (state >> 4) & 15;
    const unsigned a = (state >> 8) & 15, b = (state >> 12) & 15, c = (state >> 16) & 15;
    if (last % 4 == 0 && !(a & 1)) {
      std::vector<unsigned> suffix;
      auto at = state;
      while (parent[at] != initial) {
        suffix.push_back(at & 15);
        at = parent[at];
      }
      std::string word = pair_word((at >> 4) & 15) + pair_word(at & 15);
      for (auto it = suffix.rbegin(); it != suffix.rend(); ++it) word += pair_word(*it);
      std::cout << "{\"universal_good_anchor_language\":false,\"states_checked\":" << states
                << ",\"transitions_checked\":" << transitions << ",\"rejected_word\":\"" << word
                << "\",\"scope\":\"anchored bank language only\"}\n";
      return 0;
    }
    for (unsigned next = 0; next < 16; ++next) {
      const unsigned reached = image(a, t2[next]) | image(b, t4[16 * last + next]) |
                               image(c, t6[256 * before + 16 * last + next]);
      const auto child = pack(next, last, reached, a, b);
      ++transitions;
      if (parent[child] == unset) {
        parent[child] = state;
        pending.push(child);
      }
    }
  }
  std::cout << "{\"universal_good_anchor_language\":true,\"states_checked\":" << states
            << ",\"transitions_checked\":" << transitions
            << ",\"scope\":\"anchored bank language only; physical kernel height gates separate\"}\n";
}
