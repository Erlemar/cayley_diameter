// Exhaustive guarded tilings of two exceptional triple intervals with arbitrary
// swaps.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
constexpr int min_delta = -6, max_delta = 9, deltas = max_delta - min_delta + 1;
constexpr int min_price = -15, max_price = 21, inf = 63;
constexpr int half_count = 6 * 6 * 6 * 6;
using Row = std::array<std::array<std::int8_t, 2>, deltas>;
using Anchors = std::array<std::string, 8>;

void require(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}

int symbol(char c) {
  const auto index = std::string("ABCM").find(c);
  require(index < 4, "unrecognized letter");
  return static_cast<int>(index);
}

Row unreachable() {
  Row r;
  for (auto &pair : r)
    pair = {inf, inf};
  return r;
}

struct Tile {
  int delta, price;
  bool wide;
};
struct Prefix {
  std::array<int, 4> next{-1, -1, -1, -1};
  std::vector<Tile> tiles;
};

class ChartTable {
  std::vector<Prefix> trie{1};

public:
  ChartTable(const char *name, int expected) {
    std::ifstream input(name);
    require(bool(input), "missing physically validated chart table");
    std::string word;
    int offset, price, count = 0;
    while (input >> word >> offset >> price) {
      require(price % 3 == 0, "invalid phase-zero price");
      int node = 0, quota = 0;
      for (char c : word) {
        quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1);
        const int child = symbol(c);
        if (trie[node].next[child] < 0) {
          trie[node].next[child] = static_cast<int>(trie.size());
          trie.emplace_back();
        }
        node = trie[node].next[child];
      }
      trie[node].tiles.push_back({offset - quota, price, offset >= 3});
      ++count;
    }
    require(input.eof() && count == expected, "incomplete chart table");
  }

  Row menu(const std::string &word) const {
    // Eight anchors of at most two letters and eight runs of at most five
    // swaps.
    const int n = static_cast<int>(word.size());
    require(n <= 56, "word exceeds the reduced domain");
    std::array<int, 56> letters;
    std::array<Row, 57> dp;
    for (int i = 0; i < n; ++i)
      letters[i] = symbol(word[i]);
    std::fill_n(dp.begin(), n + 1, unreachable());
    dp[0][-min_delta][0] = 0;
    for (int i = 0; i < n; ++i) {
      int node = 0;
      for (int j = i; j < n; ++j) {
        node = trie[node].next[letters[j]];
        if (node < 0)
          break;
        for (auto tile : trie[node].tiles) {
          for (int k = std::max(0, -tile.delta);
               k < std::min(deltas, deltas - tile.delta); ++k) {
            for (int wide = 0; wide < 2; ++wide) {
              const int old = dp[i][k][wide];
              if (old == inf)
                continue;
              const int cost = std::max(min_price, old + tile.price);
              auto &best = dp[j + 1][k + tile.delta][wide || tile.wide];
              if (cost <= max_price && cost < best)
                best = static_cast<std::int8_t>(cost);
            }
          }
        }
      }
    }
    return dp[n];
  }

  bool circular(const std::string &word, int allowance) const {
    for (std::size_t k = 0; k < word.size(); ++k) {
      const auto row = menu(word.substr(k) + word.substr(0, k));
      if (row[3 - min_delta][1] <= allowance)
        return true;
    }
    return false;
  }
};

struct Segment {
  std::string word;
  int swaps;
  Row row;
};

Segment segment(const ChartTable &table, const Anchors &anchors, int start,
                int index) {
  std::string word;
  int swaps = 0;
  for (int step = 0, place = half_count / 6; step < 4; ++step, place /= 6) {
    const int run = (index / place) % 6;
    word += anchors[(start + step) % 8] + std::string(run, 'A');
    swaps += run;
  }
  return {word, swaps, table.menu(word)};
}

bool compatible(const Row &left, const Row &right, int target, int allowance) {
  for (int i = 0; i < deltas; ++i) {
    // The two unshifted discrepancies must sum to the requested target.
    const int j = target - (i + min_delta) - min_delta;
    if (j < 0 || j >= deltas)
      continue;
    if (left[i][1] + std::min(right[j][0], right[j][1]) <= allowance ||
        left[i][0] + right[j][1] <= allowance)
      return true;
  }
  return false;
}

struct Counts {
  long long total = 0, circular = 0;
};

void check(const ChartTable &table, const Anchors &anchors, Counts &counts) {
  std::array<std::vector<Segment>, 8> halves;
  for (int k = 0; k < 8; ++k) {
    halves[k].reserve(half_count);
    for (int h = 0; h < half_count; ++h)
      halves[k].push_back(segment(table, anchors, k, h));
  }
  for (int h = 0; h < half_count; ++h) {
    for (int t = 0; t < half_count; ++t) {
      const int swaps = halves[0][h].swaps + halves[4][t].swaps;
      if (swaps % 3)
        continue;
      const int cap = 3 * (swaps % 2);
      int l = h, r = t;
      bool found = false;
      for (int k = 0; k < 4; ++k) {
        if (compatible(halves[k][l].row, halves[k + 4][r].row, 3, cap)) {
          found = true;
          break;
        }
        // Rotate the eight base-six digits one place, preserving their circular
        // order.
        const int lead_l = l / (half_count / 6), lead_r = r / (half_count / 6);
        l = (l % (half_count / 6)) * 6 + lead_r;
        r = (r % (half_count / 6)) * 6 + lead_l;
      }
      ++counts.total;
      if (found)
        continue;
      ++counts.circular;
      auto core = halves[0][h].word + halves[4][t].word;
      if (table.circular(core, cap))
        continue;
      throw std::runtime_error("uncovered core: " + core);
    }
  }
}
struct Gap {
  std::string word;
  Row row;
  int paired_price, runs;
};

void simple_gaps(const ChartTable &table, const std::string &path, int a, int d,
                 unsigned seen, int runs, std::array<int, 7> &histogram,
                 std::vector<Gap> &out) {
  require(runs <= 6, "two different triple runs reused a row");
  ++histogram[runs];
  auto row = table.menu("M" + path);
  int zero = row[-min_delta][1], one = row[1 - min_delta][1];
  if (runs >= 3)
    require(zero < inf && one < inf, "missing a dense marked-gap offset");
  const int sum = zero == inf || one == inf ? 1000 : zero + one;
  out.push_back({path, row, sum, runs});
  for (char ch : std::string("ABC")) {
    const int next_a = (a + (ch == 'A')) % 6;
    const int next_d = (d + (ch == 'B') + 2 * (ch == 'C')) % 3;
    const auto bit = 1U << (3 * next_a + next_d);
    if (seen & bit)
      continue;
    const int next_runs =
        runs + (ch != 'A' && (path.empty() || path.back() == 'A'));
    simple_gaps(table, path + ch, next_a, next_d, seen | bit, next_runs,
                histogram, out);
  }
}

void check_pairs(const ChartTable &table, const char *residual_file) {
  std::array<int, 7> histogram{};
  std::vector<Gap> gaps;
  simple_gaps(table, "", 0, 0, 1, 0, histogram, gaps);
  require(histogram ==
              std::array<int, 7>{6, 144, 1110, 4080, 9966, 12352, 6826},
          "incorrect enumeration of vertex-simple fiber paths");
  long long beyond_average = 0, joint = 0, dense_beyond = 0, dense_joint = 0;
  int dense_adverse = 0;
  std::vector<std::tuple<std::string, std::string, int>> residual;
  auto check_order = [&](const Gap &a, const Gap &b) {
    ++beyond_average;
    const bool dense = a.runs >= 3 && b.runs >= 3;
    dense_beyond += dense;
    if (compatible(a.row, b.row, 1, 0))
      return;
    ++joint;
    dense_joint += dense;
    auto row = table.menu("M" + a.word + "M" + b.word);
    const int cost = row[1 - min_delta][1];
    if (cost > 0) {
      require(a.runs + b.runs <= 5 && std::max(a.runs, b.runs) <= 4,
              "an uncovered pair violates the residue-run bound");
      residual.emplace_back(a.word.empty() ? "_" : a.word,
                            b.word.empty() ? "_" : b.word, cost);
    }
  };
  for (const auto &a : gaps) {
    if (a.paired_price <= 0)
      continue;
    dense_adverse += a.runs >= 3;
    for (const auto &b : gaps) {
      if (a.paired_price + b.paired_price <= 0)
        continue;
      check_order(a, b);
      if (b.paired_price <= 0)
        check_order(b, a);
    }
  }
  std::sort(residual.begin(), residual.end());
  std::ofstream output(residual_file);
  require(bool(output), "cannot open residual output");
  for (const auto &[a, b, price] : residual)
    output << a << '\t' << b << '\t' << price << '\n';
  require(bool(output), "failed to write residual output");
  const long long ordered = static_cast<long long>(gaps.size()) * gaps.size();
  require(ordered == 1189146256 && beyond_average == 5542968 &&
              joint == 1242046 && residual.size() == 27971,
          "incorrect pair accounting");
  require(dense_adverse == 116 && dense_beyond == 435232 &&
              dense_joint == 102682,
          "incorrect dense pair accounting");
  std::cout << "1,103,834,176 ordered pairs of gaps with at least three runs "
               "each certified.\n"
            << ordered - residual.size() << " / " << ordered
            << " unrestricted ordered pairs certified; " << residual.size()
            << " left in the residual table.\n";
}
} // namespace

int main(int argc, char **argv) {
  try {
    require(argc == 4, "usage: six_swap_transfer validated-core-table "
                       "validated-pair-table residual-output");
    ChartTable table(argv[1], 7495);
    Counts counts;
    for (std::string x : {"B", "CC"})
      for (std::string y : {"C", "BB"}) {
        for (int j = 0; j <= 6; ++j) {
          Anchors anchors;
          anchors.fill("M");
          anchors[0] = x;
          anchors[1 + j] = y;
          check(table, anchors, counts);
        }
      }
    require(counts.total == 15676416, "incorrect coverage denominator");
    std::cout << counts.total << " reduced descriptions covered, "
              << counts.circular << " required a circular search.\n";
    check_pairs(ChartTable(argv[2], 19229), argv[3]);
  } catch (const std::exception &ex) {
    std::cerr << ex.what() << '\n';
    return 1;
  }
  return 0;
}
