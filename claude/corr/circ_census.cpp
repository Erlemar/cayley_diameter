// Circular-test census: two-edge paths (a, b, c) of the residual graph against ALL complements (U, V, W) in the
// 30-word alphabet A^r X, r = 0..5, X in {empty, B, BB, C, CC} (27,000 ordered triples; residual pairs inside the
// complement are allowed).  Total fiber (0,0): allowance 0; (3,0): allowance 3; other fibers skipped.
// Test (ChartTable::circular of six_swap_transfer.cpp): the circle word M a M b M c M U M V M W is tiled linearly
// from rotation 0 first, then from every other rotation; pass iff the price at discrepancy 3 with a wide tile is
// <= allowance.  Prices are upper prices of the restricted chart search on the paired chart bank.
// usage: circ_census charts.txt residual.tsv threads mode out_fail.tsv
//   modes 2, 3: as 0, 1 with the 90-word alphabet A^i X A^j, i + j <= 5 (and A^r)
//   mode 0: only paths whose either-flag prices at d = 1 and d = 2 are both none or both >= 6;  mode 1: all paths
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
#include <thread>
#include <atomic>
#include <mutex>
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
  thread_local static int8_t dp[58][deltas][2];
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
  if (argc != 6) { std::cerr << "usage\n"; return 2; }
  { std::ifstream in(argv[1]); std::string ln; int line = 0;
    while (std::getline(in, ln)) { ++line; std::istringstream ss(ln); std::string word; int offset, price; ss >> word >> offset >> price;
      int node = 0, quota = 0;
      for (char c : word) { quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1); int ch = symbol(c);
        if (trie[node].next[ch] < 0) { trie[node].next[ch] = (int)trie.size(); trie.emplace_back(); } node = trie[node].next[ch]; }
      trie[node].tiles.push_back({offset - quota, price, offset >= 3}); }
    if (line != 19229) { std::cerr << "unexpected chart count\n"; return 1; } }
  std::vector<std::string> g30;
  if (std::atoi(argv[4]) >= 2) { for (int r = 0; r < 6; ++r) g30.push_back(std::string(r, 'A'));
    for (std::string x : {"B", "BB", "C", "CC"}) for (int i = 0; i < 6; ++i) for (int j = 0; i + j < 6; ++j) g30.push_back(std::string(i, 'A') + x + std::string(j, 'A')); }
  else for (int r = 0; r < 6; ++r) for (std::string x : {"", "B", "BB", "C", "CC"}) g30.push_back(std::string(r, 'A') + x);
  std::cerr << "complement alphabet size " << g30.size() << std::endl;
  std::map<std::string, std::vector<std::string>> out_of, into;
  { std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0; while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows\n"; return 1; } }
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  int mode = std::atoi(argv[4]); if (mode == 2) mode = 0; if (mode == 3) mode = 1; std::vector<std::array<std::string, 3>> paths;
  for (auto &mid : into) { auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) paths.push_back({plain(a), plain(mid.first), plain(c)}); }
  std::atomic<long long> next(0), nsel(0), tested(0), pass0(0), passrot(0), fail(0), toolong(0); std::mutex mu; std::ofstream fo(argv[5]);
  int T = std::atoi(argv[3]);
  auto work = [&]() {
    for (;;) { long long i = next.fetch_add(1); if (i >= (long long)paths.size()) break;
      auto &p = paths[i]; std::string left = "M" + p[0] + "M" + p[1] + "M" + p[2];
      if (mode == 0) { Row l = menu(left); int q1 = std::min(l[2 * (1 - min_delta)], l[2 * (1 - min_delta) + 1]), q2 = std::min(l[2 * (2 - min_delta)], l[2 * (2 - min_delta) + 1]);
        if (!((q1 == inf && q2 == inf) || (q1 != inf && q2 != inf && q1 >= 6 && q2 >= 6))) continue; }
      ++nsel; int fl = fib(left); long long t = 0, p0 = 0, pr = 0, fa = 0, tl = 0;
      for (auto &U : g30) for (auto &V : g30) for (auto &W : g30) { int f = fadd(fl, fib(U + V + W)), cap; if (f == 0) cap = 0; else if (f == 9) cap = 3; else continue;
        std::string w = left + "M" + U + "M" + V + "M" + W; if (w.size() > 56) { ++tl; continue; }
        ++t; Row r = menu(w); if (r[2 * (3 - min_delta) + 1] <= cap) { ++p0; continue; }
        bool ok = false; for (size_t k = 1; k < w.size() && !ok; ++k) { Row q = menu(w.substr(k) + w.substr(0, k)); ok = q[2 * (3 - min_delta) + 1] <= cap; }
        if (ok) ++pr; else { ++fa; std::lock_guard<std::mutex> g(mu);
          fo << (p[0].empty() ? "_" : p[0]) << ' ' << (p[1].empty() ? "_" : p[1]) << ' ' << (p[2].empty() ? "_" : p[2]) << ' ' << (U.empty() ? "_" : U) << ' ' << (V.empty() ? "_" : V) << ' ' << (W.empty() ? "_" : W) << '\t' << cap << '\n'; } }
      tested += t; pass0 += p0; passrot += pr; fail += fa; toolong += tl; } };
  std::vector<std::thread> th; for (int t = 0; t < T; ++t) th.emplace_back(work);
  for (auto &x : th) x.join();
  std::cout << "paths in graph " << paths.size() << ", selected " << nsel << "; descriptions with total fiber in H " << tested << " (skipped as longer than 56 letters: " << toolong << ")\n";
  std::cout << "pass at rotation 0 " << pass0 << "; pass only at another rotation " << passrot << "; FAIL the circular test " << fail << "\n";
  return 0;
}
