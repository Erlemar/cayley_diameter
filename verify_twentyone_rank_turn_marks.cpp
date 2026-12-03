// Project the four boundary arrows of every rank-side four-turn neighbor.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int n = 21, N = 1 << n, full = N - 1;
int pc(int m) { return __builtin_popcount(unsigned(m)); }
int bit(int k) { return 1 << k; }
int norm(int x) { return (x + n) % n; }
#include "twentyone_partial_window_marks.hpp"

using Pins = std::array<int, 4>;
int rotate_mask(int m, int s, int size) {
  return s ? (m >> s) | ((m & ((1 << s) - 1)) << (size - s)) : m;
}
int turn(int x, int start, int delta, int size) {
  const int j = (x - start + size) % size;
  return j < 4 ? (start + (j + delta + 4) % 4) % size : x;
}

struct Test {
  int origin, base, toggled;
  Pins named;
  auto key() const {
    return std::array<int, 7>{origin,   base,     toggled, named[0],
                              named[1], named[2], named[3]};
  }
  bool contains(const Test &other) const {
    if (origin != other.origin || base != other.base ||
        toggled != other.toggled)
      return false;
    for (int i = 0; i < 4; ++i)
      if (other.named[i] != -1 && named[i] != other.named[i])
        return false;
    return true;
  }
};

struct Descent {
  int size, h, all, red;
  Pins marks;
  std::vector<Test> tests;
  explicit Descent(int length)
      : size(length), h(size / 2), all((1 << size) - 1), red((1 << h) - 1),
        marks{0, h - 1, h, size - 1} {
    int known = 0;
    for (int r : marks)
      known |= bit(r);
    std::vector<Test> raw;
    for (int o = 0; o < size; ++o)
      for (int start = 0; start < size; ++start)
        for (int d : {-1, 1}) {
          int domain = 0;
          for (int j = 0; j < h; ++j)
            domain |= bit(turn((o + j) % size, start, d, size));
          Test best{o, -1, 0, {}};
          int least = size + 1;
          for (int b = 0; b < 4; ++b) {
            int diff = domain ^ ((b & 1 ? red : 0) | (b & 2 ? all ^ red : 0));
            if ((diff & ~known) || pc(diff) >= least)
              continue;
            least = pc(diff);
            best.base = b;
            best.toggled = 0;
            for (int j = 0; j < 4; ++j)
              if (diff & bit(marks[j]))
                best.toggled |= bit(j);
          }
          if (best.base < 0)
            continue;
          for (int i = 0; i < 4; ++i) {
            int r = turn((o + marks[i]) % size, start, d, size);
            auto p = std::find(marks.begin(), marks.end(), r);
            best.named[i] = p == marks.end() ? -1 : int(p - marks.begin());
          }
          if (std::none_of(raw.begin(), raw.end(), [&](const Test &t) {
                return t.key() == best.key();
              }))
            raw.push_back(best);
        }
    for (const auto &t : raw)
      if (std::none_of(raw.begin(), raw.end(), [&](const Test &u) {
            return u.key() != t.key() && u.contains(t);
          }))
        tests.push_back(t);
    if (size == 21 && (raw.size() != 33 || tests.size() != 19))
      throw std::logic_error("Rank turn geometry");
  }

  template <class Permit>
  bool passes(int m, const Pins &p, const Test &t, Permit &permit) const {
    int target = (t.base & 1 ? m : 0) | (t.base & 2 ? all ^ m : 0);
    for (int j = t.toggled; j; j &= j - 1)
      target ^= bit(p[__builtin_ctz(unsigned(j))]);
    Pins q;
    for (int j = 0; j < 4; ++j)
      q[j] = t.named[j] < 0 ? -1 : (p[t.named[j]] + size - t.origin) % size;
    return permit(rotate_mask(target, t.origin, size), q);
  }

  template <class Permit>
  void filter(int m, std::vector<std::uint16_t> &rows, Permit permit) const {
    std::array<int, 10> red_values{};
    std::array<int, 11> blue_values{};
    int rc = 0, bc = 0;
    for (int i = 0; i < size; ++i) {
      if (m & bit(i))
        red_values[rc++] = i;
      else
        blue_values[bc++] = i;
    }
    // Share tests that do not name all four pins among the completions of that
    // partial tuple.
    for (const auto &t : tests) {
      int used = t.toggled;
      for (int i : t.named)
        if (i >= 0)
          used |= bit(i);
      std::array<signed char, 12100> memo;
      if (used != 15)
        memo.fill(-1);
      for (int a = 0; a < h; ++a)
        for (int b = 0; b < h; ++b)
          for (int z = 0; z <= h; ++z) {
            auto &row = rows[(a * h + b) * (h + 1) + z];
            for (int cs = row; cs; cs &= cs - 1) {
              int c = __builtin_ctz(unsigned(cs));
              Pins p{red_values[a], red_values[b], blue_values[c],
                     blue_values[z]};
              bool ok;
              if (used == 15)
                ok = passes(m, p, t, permit);
              else {
                int cell =
                    (((used & 1 ? a : 0) * h + (used & 2 ? b : 0)) * (h + 1) +
                     (used & 4 ? c : 0)) *
                        (h + 1) +
                    (used & 8 ? z : 0);
                if (memo[cell] < 0)
                  memo[cell] = passes(m, p, t, permit);
                ok = memo[cell] != 0;
              }
              if (!ok)
                row &= ~bit(c);
            }
          }
    }
  }
};

void controls() {
  constexpr int size = 7, h = size / 2;
  Descent search(size);
  auto key = [](int mask, const Pins &p) {
    unsigned code = unsigned(mask);
    for (int x : p)
      code = 8 * code + unsigned(x + 1);
    return code;
  };
  std::set<unsigned> lower;
  for (int m = 0; m < (1 << size); ++m)
    if (pc(m) == h)
      for (int a = 0; a < size; ++a)
        for (int b = 0; b < size; ++b)
          if (a != b && (m & bit(a)) && (m & bit(b)))
            for (int c = 0; c < size; ++c)
              for (int z = 0; z < size; ++z)
                if (c != z && !(m & bit(c)) && !(m & bit(z))) {
                  Pins p{a, b, c, z};
                  if (m == 7 || (m == 28 && z == 0) ||
                      (m % 5 == 2 && a % 3 == 0) ||
                      (m % 7 == 1 && c % 3 == 1) || key(m, p) * 619u % 29u == 0)
                    continue;
                  for (int named = 0; named < 16; ++named) {
                    Pins q = p;
                    for (int j = 0; j < 4; ++j)
                      if (!(named & bit(j)))
                        q[j] = -1;
                    lower.insert(key(m, q));
                  }
                }
  auto permit = [&](int m, const Pins &p) {
    return lower.count(key(m, p)) != 0;
  };
  unsigned checked = 0, remaining = 0, mask_only = 0;
  std::vector<int> board(size);
  std::iota(board.begin(), board.end(), 0);
  do {
    int m = 0;
    for (int i = 0; i < h; ++i)
      m |= bit(board[i]);
    Pins p;
    for (int j = 0; j < 4; ++j)
      p[j] = board[search.marks[j]];
    // Explicitly exchange every two unnamed ranks of the same color, making all
    // bijective completions. A determined set has the same image in every one.
    std::vector<std::vector<int>> completions{board};
    for (int i = 0; i < size; ++i)
      for (int j = i + 1; j < size; ++j) {
        if ((i < h) != (j < h) ||
            std::find(search.marks.begin(), search.marks.end(), i) !=
                search.marks.end() ||
            std::find(search.marks.begin(), search.marks.end(), j) !=
                search.marks.end())
          continue;
        auto q = board;
        std::swap(q[i], q[j]);
        completions.push_back(q);
      }
    bool literal = true, live = true;
    for (int o = 0; o < size && live; ++o)
      for (int s = 0; s < size && live; ++s)
        for (int d : {-1, 1}) {
          int mask = -1;
          bool fixed = true;
          for (const auto &q : completions) {
            int image = 0;
            for (int i = 0; i < h; ++i)
              image |=
                  bit((q[turn((o + i) % size, s, d, size)] + size - o) % size);
            if (mask >= 0 && mask != image)
              fixed = false;
            mask = image;
          }
          if (!fixed)
            continue;
          if (!permit(mask, Pins{-1, -1, -1, -1}))
            live = false;
          Pins q;
          for (int j = 0; j < 4; ++j) {
            int r = turn((o + search.marks[j]) % size, s, d, size);
            q[j] = std::find(search.marks.begin(), search.marks.end(), r) ==
                           search.marks.end()
                       ? -1
                       : (board[r] + size - o) % size;
          }
          if (!permit(mask, q))
            literal = false;
        }
    std::vector<std::uint16_t> rows(h * h * (h + 1), 0);
    int a = pc(m & (bit(p[0]) - 1)), b = pc(m & (bit(p[1]) - 1));
    int c = pc((~m) & (bit(p[2]) - 1)), z = pc((~m) & (bit(p[3]) - 1));
    auto &row = rows[(a * h + b) * (h + 1) + z];
    row = bit(c);
    search.filter(m, rows, permit);
    if (bool(row) != literal)
      throw std::logic_error("Physical rank-neighbor control");
    ++checked;
    remaining += literal;
    mask_only += live;
  } while (std::next_permutation(board.begin(), board.end()));
  if (!remaining || remaining >= mask_only || mask_only >= checked)
    throw std::logic_error("Vacuous literal control");
  std::cout << "Seven-site complete labeled boards " << checked
            << " masks only " << mask_only << " marked " << remaining
            << std::endl;
}

void scan(const char *low, const char *high, const char *dest, int limit) {
  Descent geometry(n);
  PartialMarks lower;
  lower.load(low);
  std::ifstream in(high, std::ios::binary);
  std::ofstream out(dest, std::ios::binary);
  std::uint32_t header[2], m;
  if (!in.read(reinterpret_cast<char *>(header), 8) ||
      header[0] != 0x57344d4b || header[1] != n || !out)
    throw std::runtime_error("Input or output marked relation");
  out.write(reinterpret_cast<const char *>(header), 8);
  auto permit = [&](int w, const Pins &p) {
    return lower.permits(w, p[0], p[1], p[2], p[3]);
  };
  std::vector<bool> seen(N);
  std::vector<std::uint16_t> rows(1100);
  std::uint64_t before = 0, after = 0, old_masks = 0, new_masks = 0;
  int read = 0;
  while ((!limit || read < limit) && in.read(reinterpret_cast<char *>(&m), 4)) {
    if (m >= N || pc(m) != 10 || seen[m] ||
        !in.read(reinterpret_cast<char *>(rows.data()), 2200))
      throw std::runtime_error("Invalid marked row");
    seen[m] = true;
    ++read;
    auto count = [&]() {
      int k = 0;
      for (int row : rows)
        k += pc(row);
      return k;
    };
    int old = count();
    geometry.filter(m, rows, permit);
    int now = count();
    old_masks += old != 0;
    new_masks += now != 0;
    before += old;
    after += now;
    out.write(reinterpret_cast<const char *>(&m), 4);
    out.write(reinterpret_cast<const char *>(rows.data()), 2200);
  }
  if ((!limit && (!in.eof() || in.gcount())) || !out || !read)
    throw std::runtime_error("Incomplete marked relation");
  std::cout << "Rank-side boundary tests " << geometry.tests.size() << " rows "
            << read << " live masks " << old_masks << ' ' << new_masks
            << " tuples " << before << ' ' << after << std::endl;
}
} // namespace
int main(int argc, char **argv) {
  if (argc == 2 && std::string(argv[1]) == "--controls") {
    controls();
    return 0;
  }
  if ((argc == 5 || argc == 6) && std::string(argv[1]) == "--filter") {
    int limit = argc == 6 ? std::stoi(argv[5]) : 0;
    if (limit < 0)
      return 2;
    scan(argv[2], argv[3], argv[4], limit);
    return 0;
  }
  return 2;
}
