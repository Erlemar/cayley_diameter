// Recognition of guarded circular tilings for two arbitrary marked gaps.
// The Python entry point physically validates the chart table before this run.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int min_delta = -6, max_delta = 9, deltas = max_delta - min_delta + 1;
constexpr int min_price = -15, max_price = 21, inf = 63;
constexpr int thresholds = (max_price - min_price) / 3 + 1;
using PriceRow = std::array<std::array<std::int8_t, 2>, deltas>;
using Bits = std::vector<std::uint64_t>;
using Profiles = std::array<std::array<PriceRow, 7>, 7>;
constexpr char letters[] = "ABCM";

void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}
int code(char c) {
  const auto index = std::string("ABCM").find(c);
  require(index < 4, "invalid letter");
  return static_cast<int>(index);
}
PriceRow empty_row() {
  PriceRow row;
  for (auto &pair : row)
    pair = {inf, inf};
  return row;
}
struct Tile {
  int length, delta, price, wide;
};
struct Node {
  std::array<int, 4> edge{-1, -1, -1, -1}, next{};
  std::vector<Tile> ending;
};
struct Path {
  std::string word;
  int swaps, imbalance;
  std::array<int, 3> child{-1, -1, -1};
  Profiles menu{};
};

class Recognizer {
  std::vector<Node> nodes{1};
  // At most six paths of 17 letters and six marks.
  std::array<PriceRow, 109> history;
  std::array<int, 109> state{};

  void match_suffixes() {
    std::vector<int> queue{0}, fail(nodes.size());
    for (std::size_t k = 0; k < queue.size(); ++k) {
      const int parent = queue[k];
      for (int c = 0; c < 4; ++c) {
        const int child = nodes[parent].edge[c];
        const int suffix = parent == 0 ? 0 : nodes[fail[parent]].next[c];
        if (child < 0) {
          nodes[parent].next[c] = suffix;
          continue;
        }
        nodes[parent].next[c] = child;
        fail[child] = suffix;
        const auto &inherited = nodes[suffix].ending;
        nodes[child].ending.insert(nodes[child].ending.end(), inherited.begin(),
                                   inherited.end());
        queue.push_back(child);
      }
    }
  }

  void extend(int position, int c) {
    const int end = position + 1;
    state[end] = nodes[state[position]].next[c];
    auto &next = history[end];
    next = empty_row();
    for (const auto &t : nodes[state[end]].ending) {
      const auto &prev = history[end - t.length];
      for (int i = std::max(0, -t.delta);
           i < std::min(deltas, deltas - t.delta); ++i) {
        for (int wide = 0; wide < 2; ++wide) {
          if (prev[i][wide] == inf)
            continue;
          const int cost = std::max(min_price, prev[i][wide] + t.price);
          auto &best = next[i + t.delta][wide | t.wide];
          if (cost <= max_price && cost < best)
            best = static_cast<std::int8_t>(cost);
        }
      }
    }
  }
  int add_path(const std::string &word, int a, int b, unsigned seen) {
    const int id = static_cast<int>(paths.size());
    paths.push_back({word, a, b});
    group[3 * a + b].push_back(id);
    for (int c = 0; c < 3; ++c) {
      const int na = (a + (c == 0)) % 6, nb = (b + (c == 1) + 2 * (c == 2)) % 3;
      const unsigned bit = 1U << (3 * na + nb);
      if (!(seen & bit)) {
        const int next = add_path(word + letters[c], na, nb, seen | bit);
        paths[id].child[c] = next;
      }
    }
    return id;
  }
  void fill_menu(int id, int prefix, int position) {
    for (int suffix = 0; suffix <= 6 - prefix; ++suffix) {
      if (suffix)
        extend(position + suffix - 1, 3);
      paths[id].menu[prefix][suffix] = history[position + suffix];
    }
    for (int c = 0; c < 3; ++c) {
      const int next = paths[id].child[c];
      if (next >= 0) {
        extend(position, c);
        fill_menu(next, prefix, position + 1);
      }
    }
  }

public:
  std::vector<Path> paths;
  std::array<std::vector<int>, 18> group;

  explicit Recognizer(const char *table) {
    std::ifstream input(table);
    require(bool(input), "missing verified charts");
    std::string word;
    int offset, price, tiles = 0;
    while (input >> word >> offset >> price) {
      int node = 0, quota = 0;
      require(price % 3 == 0, "nonintegral price units");
      for (char c : word) {
        int letter = code(c);
        quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1);
        if (nodes[node].edge[letter] < 0) {
          nodes[node].edge[letter] = static_cast<int>(nodes.size());
          nodes.emplace_back();
        }
        node = nodes[node].edge[letter];
      }
      nodes[node].ending.push_back(
          {int(word.size()), offset - quota, price, offset >= 3});
      ++tiles;
    }
    require(input.eof() && tiles > 0, "invalid chart list");
    match_suffixes();
    history[0] = empty_row();
    history[0][-min_delta][0] = 0;
    paths.reserve(34484);
    add_path("", 0, 0, 1);
    for (int prefix = 0; prefix <= 6; ++prefix) {
      for (int j = 0; j < prefix; ++j)
        extend(j, 3);
      fill_menu(0, prefix, prefix);
    }
  }
  int offset_mask(const std::string &word) {
    for (int i = 0; i < static_cast<int>(word.size()); ++i)
      extend(i, code(word[i]));
    unsigned mask = 0;
    for (int delta = 0; delta <= 3; ++delta)
      if (history[word.size()][delta - min_delta][1] <= 0)
        mask |= 1U << delta;
    return mask;
  }
  bool circle(std::string word, int cap) {
    for (int dual = 0; dual < 2; ++dual) {
      const int length = static_cast<int>(word.size());
      for (int origin = 0; origin < length; ++origin) {
        for (int i = 0; i < length; ++i)
          extend(i, code(word[(origin + i) % length]));
        if (history[length][3 - min_delta][1] <= cap)
          return true;
      }
      for (char &c : word) {
        if (c == 'B')
          c = 'C';
        else if (c == 'C')
          c = 'B';
      }
    }
    return false;
  }
};

// For one terminal fiber, index every right-hand path with a compatible price.
class PriceIndex {
  static int index(int pre, int suf, int delta, int flag, int cost) {
    return ((((pre * 7 + suf) * deltas + delta) * 2 + flag) * thresholds +
            (cost - min_price) / 3);
  }
  int blocks;
  std::vector<std::uint64_t> masks;

public:
  PriceIndex(const Recognizer &r, const std::vector<int> &right)
      : blocks((static_cast<int>(right.size()) + 63) / 64),
        masks(7 * 7 * deltas * 2 * thresholds * blocks) {
    for (int pre = 0; pre <= 6; ++pre)
      for (int suf = 0; suf <= 6 - pre; ++suf) {
        for (int i = 0; i < static_cast<int>(right.size()); ++i) {
          const auto &row = r.paths[right[i]].menu[pre][suf];
          for (int di = 0; di < deltas; ++di)
            for (int need = 0; need < 2; ++need) {
              const int best =
                  need ? row[di][1] : std::min(row[di][0], row[di][1]);
              for (int cap = best; cap <= max_price; cap += 3)
                masks[index(pre, suf, di, need, cap) * blocks + i / 64] |=
                    std::uint64_t{1} << (i % 64);
            }
        }
      }
  }
  void merge(Bits &result, int pre, int suf, int di, int need, int cap) const {
    if (cap < min_price)
      return;
    const int start =
        index(pre, suf, di, need, std::min(max_price, cap)) * blocks;
    for (int i = 0; i < blocks; ++i)
      result[i] |= masks[start + i];
  }
};

void verify(Recognizer &r) {
  std::uint64_t total = 0, fallback = 0;
  for (int rg = 0; rg < 18; ++rg) {
    const auto &right = r.group[rg];
    const PriceIndex index(r, right);
    for (int lg = 0; lg < 18; ++lg) {
      const int swaps = lg / 3 + rg / 3;
      if ((lg % 3 + rg % 3) % 3 || swaps % 3)
        continue;
      const int cap = 3 * (swaps % 2);
      for (int dist = 1; dist <= 3; ++dist)
        for (int id : r.group[lg]) {
          const auto &left = r.paths[id];
          Bits found((right.size() + 63) / 64);
          for (int l = 0; l <= 6 - dist; ++l)
            for (int rmarks = 0; rmarks <= dist; ++rmarks) {
              const auto &menu = left.menu[l][rmarks];
              for (int delta = min_delta; delta <= max_delta; ++delta) {
                const int mate = 3 - delta - min_delta;
                if (mate < 0 || mate >= deltas)
                  continue;
                for (int wide = 0; wide < 2; ++wide) {
                  const int p = menu[delta - min_delta][wide];
                  if (p != inf)
                    index.merge(found, dist - rmarks, 6 - dist - l, mate,
                                1 - wide, cap - p);
                }
              }
            }
          total += right.size();
          for (std::size_t block = 0; block < found.size(); ++block) {
            auto missing = ~found[block];
            const int valid = static_cast<int>(
                std::min<std::size_t>(64, right.size() - 64 * block));
            if (valid < 64)
              missing &= (std::uint64_t{1} << valid) - 1;
            while (missing) {
              const int bit = __builtin_ctzll(missing);
              const auto &other = r.paths[right[64 * block + bit]];
              const auto word = left.word + std::string(dist, 'M') +
                                other.word + std::string(6 - dist, 'M');
              if (!r.circle(word, cap))
                throw std::runtime_error("uncovered circle " + word);
              ++fallback;
              missing &= missing - 1;
            }
          }
        }
    }
  }
  require(r.paths.size() == 34484 && total == 379563822,
          "wrong size of quantified domain");
  std::cout << r.paths.size() << " simple paths, " << total
            << " compatible ordered triples, " << fallback
            << " certified by the circular pass, zero failures.\n";
}
// Between two consecutive pairs, split the entire intervening string of marks.
struct Split {
  int shift, pairs;
  std::array<std::array<int, 3>, 3>
      piece{}; // internal, preceding, following marks
};
std::vector<Split> partitions(const std::vector<int> &gaps) {
  const int count = static_cast<int>(gaps.size()), pairs = count / 2;
  std::vector<Split> result;
  for (int shift = 0; shift < 2; ++shift) {
    int ways = 1;
    for (int j = 0; j < pairs; ++j)
      ways *= 1 + gaps[(shift + 2 * j + 1) % count];
    for (int i = 0; i < ways; ++i) {
      std::array<int, 3> right{};
      int remaining = i;
      for (int j = 0; j < pairs; ++j) {
        const int radix = 1 + gaps[(shift + 2 * j + 1) % count];
        right[j] = remaining % radix;
        remaining /= radix;
      }
      Split split{shift, pairs};
      for (int j = 0; j < pairs; ++j) {
        const int first = (shift + 2 * j) % count;
        const int previous = (first + count - 1) % count;
        split.piece[j] = {gaps[first],
                          gaps[previous] - right[(j + pairs - 1) % pairs],
                          right[j]};
      }
      result.push_back(split);
    }
  }
  return result;
}

using Cycle = std::array<int, 6>;
constexpr int weak_count = 77;
using PairMasks = std::array<std::array<unsigned char, weak_count>, weak_count>;

class OddGaps {
  Recognizer &tiles;
  std::vector<std::string> words;
  std::map<std::array<int, 3>, PairMasks> masks;
  int sums[16][16]{};

  void prepare(const std::vector<Split> &splits) {
    for (const auto &split : splits)
      for (int j = 0; j < split.pairs; ++j) {
        const auto key = split.piece[j];
        if (masks.count(key))
          continue;
        auto &table = masks[key];
        const auto [d, l, r] = key;
        for (int a = 0; a < weak_count; ++a)
          for (int b = 0; b < weak_count; ++b)
            table[a][b] = tiles.offset_mask(std::string(l, 'M') + words[a] +
                                            std::string(d, 'M') + words[b] +
                                            std::string(r, 'M'));
      }
  }
  bool certified(const Cycle &c, const std::vector<Split> &splits) const {
    for (const auto &split : splits) {
      int offsets = 1;
      for (int j = 0; j < split.pairs && offsets; ++j) {
        const int count = 2 * split.pairs,
                  start = (split.shift + 2 * j) % count;
        const int choices =
            masks.at(split.piece[j])[c[start]][c[(start + 1) % count]];
        offsets = sums[offsets][choices];
      }
      if (offsets & 8)
        return true;
    }
    return false;
  }
  void four(const std::vector<int> &distances) {
    const auto splits = partitions(distances);
    prepare(splits);
    // Group pairs that give identical answers to every cut in the first
    // pairing.
    using Profile = std::vector<int>;
    using Group = std::map<Profile, std::vector<std::pair<int, int>>>;
    std::array<Group, 2> group;
    for (int j = 0; j < 2; ++j)
      for (int a = 0; a < weak_count; ++a)
        for (int b = 0; b < weak_count; ++b) {
          Profile profile;
          for (const auto &split : splits)
            if (split.shift == 0)
              profile.push_back(masks.at(split.piece[j])[a][b]);
          group[j][profile].emplace_back(a, b);
        }
    std::uint64_t total = 0, second = 0;
    for (const auto &[left, first] : group[0])
      for (const auto &[right, last] : group[1]) {
        total += first.size() * last.size();
        bool pass = false;
        for (std::size_t j = 0; j < left.size(); ++j)
          if (sums[left[j]][right[j]] & 8) {
            pass = true;
            break;
          }
        if (pass)
          continue;
        for (auto [a, b] : first)
          for (auto [c, d] : last) {
            require(certified({a, b, c, d, 0, 0}, splits),
                    "uncovered four-odd circle");
            ++second;
          }
      }
    require(total == 35153041, "incomplete four-odd census");
    std::cout << "Four odd gaps, distances ";
    for (int d : distances)
      std::cout << d;
    std::cout << ", " << total << " words, " << second
              << " required the other pairing.\n";
  }
  void fill(Cycle &c, int pos, const std::vector<Split> &splits,
            std::set<Cycle> &hard, std::uint64_t &candidates) const {
    if (pos == 6) {
      ++candidates;
      if (certified(c, splits))
        return;
      Cycle canonical = c, rotated = c;
      for (int j = 1; j < 6; ++j) {
        std::rotate(rotated.begin(), rotated.begin() + 1, rotated.end());
        canonical = std::min(canonical, rotated);
      }
      hard.insert(canonical);
      return;
    }
    if (c[pos] >= 0) {
      fill(c, pos + 1, splits, hard, candidates);
      return;
    }
    for (int id = 0; id < weak_count; ++id) {
      c[pos] = id;
      fill(c, pos + 1, splits, hard, candidates);
    }
    c[pos] = -1;
  }
  void six() {
    const auto splits = partitions(std::vector<int>(6, 1));
    prepare(splits);
    const auto &fixed = masks.at({1, 1, 0});
    std::vector<std::pair<int, int>> bad;
    for (int i = 0; i < weak_count; ++i)
      for (int j = 0; j < weak_count; ++j)
        if (!(fixed[i][j] & 2))
          bad.emplace_back(i, j);
    std::set<Cycle> hard;
    std::uint64_t candidates = 0;
    for (auto [a, b] : bad)
      for (auto [c, d] : bad)
        for (int odd : {1, 3, 5}) {
          const int next = (odd + 1) % 6;
          Cycle circle{a, b, -1, -1, -1, -1};
          if ((circle[odd] >= 0 && circle[odd] != c) ||
              (circle[next] >= 0 && circle[next] != d))
            continue;
          circle[odd] = c;
          circle[next] = d;
          fill(circle, 0, splits, hard, candidates);
        }
    for (const auto &circle : hard) {
      std::string w;
      for (int id : circle)
        w += "M" + words[id];
      require(tiles.circle(w, 0), "uncovered six-odd circle");
    }
    require(bad.size() == 6 && hard.size() == 37, "unexpected six-odd census");
    std::cout << "Six odd gaps, " << bad.size() << " deficient edges, "
              << candidates << " candidate assignments with multiplicity, "
              << hard.size() << " remaining rotations, zero failures.\n";
  }

public:
  OddGaps(Recognizer &r, const char *path) : tiles(r) {
    std::ifstream input(path);
    std::string w;
    while (input >> w)
      words.push_back(w);
    require(input.eof() && words.size() == weak_count,
            "invalid list of odd paths");
    for (int a = 0; a < 16; ++a)
      for (int b = 0; b < 16; ++b)
        for (int j = 0; j < 4; ++j)
          if (a & (1 << j))
            sums[a][b] |= (b << j) & 15;
    four({1, 1, 1, 3});
    four({1, 1, 2, 2});
    four({1, 2, 1, 2});
    six();
  }
};
} // namespace

int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  Recognizer recognizer(argv[1]);
  verify(recognizer);
  OddGaps odd(recognizer, argv[2]);
}
