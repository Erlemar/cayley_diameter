// Adjacent residual edges against the complementary three gaps (Codex, 2026-12-02 20:58 UTC).
// Circle: M a M b M c M U M V M W, where (a, b) and (b, c) are rows of paired_marked_gap_residual.tsv and U, V, W
// are arbitrary vertex-simple gaps (34,484 words).  Fiber of a word: (#A mod 6, (#B + 2 #C) mod 3).
// Total fiber must be (0, 0) (allowance 0) or (3, 0) (allowance 3).
// Left half: exact restricted tiling row of M a M b M c (ChartTable::menu of six_swap_transfer.cpp, paired charts).
// Right half: PRODUCT bound = min-plus convolution of the three single-gap rows of M U, M V, M W (no tile crosses a
// mark on the right).  This is an upper price for the right half, so "passes" is a valid certificate and "fails"
// only means that this product bound does not suffice.
// Monotonicity: if a left row is compatible with a right row r it is compatible with every right row <= r
// entrywise, so only the entrywise-maximal right rows per fiber are tested.
// Test (as compatible() in six_swap_transfer.cpp, target 3): some split i + j = 3 with
//   left[i][wide] + min(right[j][narrow], right[j][wide]) <= allowance  or  left[i][narrow] + right[j][wide] <= allowance.
// usage: adjacent_complement charts.txt residual.tsv out_fail.tsv
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
namespace {
constexpr int min_delta = -6, max_delta = 9, deltas = max_delta - min_delta + 1;
constexpr int min_price = -15, max_price = 21, inf = 63;
using Row = std::array<int8_t, deltas * 2>;
struct Tile { int delta, price; bool wide; };
struct Prefix { std::array<int, 4> next{-1, -1, -1, -1}; std::vector<Tile> tiles; };
std::vector<Prefix> trie(1);
int symbol(char c) { auto x = std::string("ABCM").find(c); if (x > 3) throw 1; return (int)x; }
Row menu(const std::string &word) {
  const int n = (int)word.size(); if (n > 56) throw 2;
  static int8_t dp[58][deltas][2];
  for (int i = 0; i <= n; ++i) for (int k = 0; k < deltas; ++k) dp[i][k][0] = dp[i][k][1] = inf;
  dp[0][-min_delta][0] = 0;
  for (int i = 0; i < n; ++i) {
    int node = 0;
    for (int j = i; j < n; ++j) {
      node = trie[node].next[symbol(word[j])]; if (node < 0) break;
      for (auto &t : trie[node].tiles)
        for (int k = std::max(0, -t.delta); k < std::min(deltas, deltas - t.delta); ++k)
          for (int w = 0; w < 2; ++w) {
            int old = dp[i][k][w]; if (old == inf) continue;
            int cost = std::max(min_price, old + t.price);
            if (cost <= max_price && cost < dp[j + 1][k + t.delta][w || t.wide]) dp[j + 1][k + t.delta][w || t.wide] = (int8_t)cost;
          }
    }
  }
  Row r; for (int k = 0; k < deltas; ++k) { r[2 * k] = dp[n][k][0]; r[2 * k + 1] = dp[n][k][1]; }
  return r;
}
Row conv(const Row &x, const Row &y) {
  Row r; r.fill(inf);
  for (int i = 0; i < deltas; ++i) for (int wi = 0; wi < 2; ++wi) {
    int a = x[2 * i + wi]; if (a == inf) continue;
    for (int j = 0; j < deltas; ++j) {
      int k = (i + min_delta) + (j + min_delta) - min_delta; if (k < 0 || k >= deltas) continue;
      for (int wj = 0; wj < 2; ++wj) {
        int b = y[2 * j + wj]; if (b == inf) continue;
        int c = std::max(min_price, a + b); if (c > max_price) continue;
        int8_t &t = r[2 * k + (wi | wj)]; if (c < t) t = (int8_t)c;
      }
    }
  }
  return r;
}
bool leq(const Row &x, const Row &y) { for (int i = 0; i < deltas * 2; ++i) if (x[i] > y[i]) return false; return true; }
struct Item { Row row; std::string wit; };
void add_max(std::vector<Item> &v, const Row &r, const std::string &wit) {
  for (auto &it : v) if (leq(r, it.row)) return;            // r is no worse than an element already kept
  v.erase(std::remove_if(v.begin(), v.end(), [&](const Item &it) { return leq(it.row, r); }), v.end());
  v.push_back({r, wit});
}
int fib(const std::string &w) { int a = 0, d = 0; for (char c : w) { if (c == 'A') ++a; else if (c == 'B') d += 1; else if (c == 'C') d += 2; } return (a % 6) * 3 + d % 3; }
int fadd(int x, int y) { return ((x / 3 + y / 3) % 6) * 3 + (x % 3 + y % 3) % 3; }
bool compatible(const Row &l, const Row &r, int cap) {
  for (int i = 0; i < deltas; ++i) {
    int j = 3 - (i + min_delta) - min_delta; if (j < 0 || j >= deltas) continue;
    if (l[2 * i + 1] != inf && std::min(r[2 * j], r[2 * j + 1]) != inf && l[2 * i + 1] + std::min(r[2 * j], r[2 * j + 1]) <= cap) return true;
    if (l[2 * i] != inf && r[2 * j + 1] != inf && l[2 * i] + r[2 * j + 1] <= cap) return true;
  }
  return false;
}
void simple_gaps(const std::string &path, int a, int d, unsigned seen, std::vector<std::string> &out) {
  out.push_back(path);
  for (char ch : std::string("ABC")) {
    int na = (a + (ch == 'A')) % 6, nd = (d + (ch == 'B') + 2 * (ch == 'C')) % 3; unsigned bit = 1U << (3 * na + nd);
    if (seen & bit) continue;
    simple_gaps(path + ch, na, nd, seen | bit, out);
  }
}
}
int main(int argc, char **argv) {
  if (argc != 4) { std::cerr << "usage\n"; return 2; }
  { std::ifstream in(argv[1]); std::string ln; int line = 0;
    while (std::getline(in, ln)) { ++line; std::istringstream ss(ln); std::string word; int offset, price; ss >> word >> offset >> price;
      int node = 0, quota = 0;
      for (char c : word) { quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1); int ch = symbol(c);
        if (trie[node].next[ch] < 0) { trie[node].next[ch] = (int)trie.size(); trie.emplace_back(); } node = trie[node].next[ch]; }
      trie[node].tiles.push_back({offset - quota, price, offset >= 3}); }
    if (line != 19229) { std::cerr << "unexpected chart count\n"; return 1; } }
  std::vector<std::string> gaps; simple_gaps("", 0, 0, 1, gaps);
  if (gaps.size() != 34484) { std::cerr << "unexpected gap count " << gaps.size() << "\n"; return 1; }
  std::array<std::vector<Item>, 18> one, two, three; std::set<Row> distinct;
  for (auto &g : gaps) { Row r = menu("M" + g); distinct.insert(r); add_max(one[fib(g)], r, g.empty() ? "_" : g); }
  size_t n1 = 0; for (auto &v : one) n1 += v.size();
  std::cerr << "single gaps " << gaps.size() << ", distinct rows " << distinct.size() << ", maximal rows over the 18 fibers " << n1 << "\n";
  for (int f = 0; f < 18; ++f) for (int g = 0; g < 18; ++g) for (auto &x : one[f]) for (auto &y : one[g]) add_max(two[fadd(f, g)], conv(x.row, y.row), x.wit + " " + y.wit);
  size_t n2 = 0; for (auto &v : two) n2 += v.size(); std::cerr << "maximal rows of two-gap products " << n2 << "\n";
  for (int f = 0; f < 18; ++f) for (int g = 0; g < 18; ++g) for (auto &x : two[f]) for (auto &y : one[g]) add_max(three[fadd(f, g)], conv(x.row, y.row), x.wit + " " + y.wit);
  size_t n3 = 0; for (auto &v : three) n3 += v.size(); std::cerr << "maximal rows of three-gap products " << n3 << "\n";
  std::map<std::string, std::vector<std::string>> out_of, into;
  { std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0; while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows\n"; return 1; } }
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  std::ofstream fo(argv[3]); long long paths = 0, ok = 0, bad = 0, badpairs = 0, tested = 0;
  for (auto &mid : into) { auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) {
      ++paths; std::string w = "M" + plain(a) + "M" + plain(mid.first) + "M" + plain(c); Row l = menu(w); int fl = fib(w); bool allok = true;
      for (int fr = 0; fr < 18; ++fr) { int t = fadd(fl, fr); int cap; if (t == 0) cap = 0; else if (t == 9) cap = 3; else continue;
        for (auto &r : three[fr]) { ++tested; if (!compatible(l, r.row, cap)) { allok = false; ++badpairs;
            fo << a << '\t' << mid.first << '\t' << c << '\t' << cap << '\t' << r.wit << '\n'; } } }
      if (allok) ++ok; else ++bad; } }
  std::cerr << "two-edge paths " << paths << ": compatible with every maximal complementary product row " << ok << ", not " << bad
            << "; failing (path, maximal complement) pairs " << badpairs << " of " << tested << " tested\n";
  return 0;
}
