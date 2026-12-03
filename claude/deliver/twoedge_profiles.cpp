// Price profiles at combined discrepancy 1 and 2 on the directed two-edge paths of Codex's residual graph
// (paired_marked_gap_residual.tsv, equations (1107)-(1116)).  For gaps a, b, c with (a, b) and (b, c) residual
// rows, the word is M a M b M c and the search is the same restricted linear tiling as ChartTable::menu in
// six_swap_transfer.cpp, on the paired chart dictionary, with back pointers so that every finite price comes
// with a literal tiling.  A price here is an UPPER bound from this restricted search; 63 means the search found
// no tiling, which is NOT a lower bound.
// usage: twoedge_profiles charts.txt residual.tsv shard shards > out.tsv
// out: a b c | for d = 1, 2: narrow price, wide price (63 = none) | witness d=1 | witness d=2
// witness: wide tiling if finite, else narrow; "start:chart_line" items (start = letter index in M a M b M c,
// chart_line = one-based line of charts.txt), "-" if none.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
namespace {
constexpr int min_delta = -6, max_delta = 9, deltas = max_delta - min_delta + 1;
constexpr int min_price = -15, max_price = 21, inf = 63;
struct Tile { int delta, price; bool wide; int line; };
struct Prefix { std::array<int, 4> next{-1, -1, -1, -1}; std::vector<Tile> tiles; };
struct Back { int8_t i, k, w; int line; };
std::vector<Prefix> trie(1);
int symbol(char c) { auto x = std::string("ABCM").find(c); if (x > 3) throw 1; return (int)x; }
}
int main(int argc, char **argv) {
  if (argc != 5) { std::cerr << "usage\n"; return 2; }
  {
    std::ifstream in(argv[1]); std::string ln; int line = 0;
    while (std::getline(in, ln)) {
      ++line; std::istringstream ss(ln); std::string word; int offset, price;
      if (!(ss >> word >> offset >> price)) { std::cerr << "bad chart line\n"; return 1; }
      int node = 0, quota = 0;
      for (char c : word) {
        quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1);
        int ch = symbol(c);
        if (trie[node].next[ch] < 0) { trie[node].next[ch] = (int)trie.size(); trie.emplace_back(); }
        node = trie[node].next[ch];
      }
      trie[node].tiles.push_back({offset - quota, price, offset >= 3, line});
    }
    if (line != 19229) { std::cerr << "unexpected chart count " << line << "\n"; return 1; }
  }
  std::map<std::string, std::vector<std::string>> out_of, into;
  {
    std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0;
    while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows " << rows << "\n"; return 1; }
  }
  const int shard = std::atoi(argv[3]), shards = std::atoi(argv[4]);
  long long idx = 0, done = 0; std::array<long long, 8> stat{};
  static int8_t dp[58][deltas][2]; static Back bk[58][deltas][2];
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  for (auto &mid : into) {
    auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) {
      if (idx++ % shards != shard) continue;
      const std::string word = "M" + plain(a) + "M" + plain(mid.first) + "M" + plain(c);
      const int n = (int)word.size(); if (n > 56) { std::cerr << "too long\n"; return 1; }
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
                int nw = w || t.wide;
                if (cost <= max_price && cost < dp[j + 1][k + t.delta][nw]) {
                  dp[j + 1][k + t.delta][nw] = (int8_t)cost;
                  bk[j + 1][k + t.delta][nw] = {(int8_t)i, (int8_t)k, (int8_t)w, t.line};
                }
              }
        }
      }
      std::cout << a << '\t' << mid.first << '\t' << c;
      std::string wit[2];
      for (int d = 1; d <= 2; ++d) {
        int k = d - min_delta; int p0 = dp[n][k][0], p1 = dp[n][k][1];
        std::cout << '\t' << p0 << '\t' << p1;
        ++stat[(d - 1) * 4 + (p1 == inf ? (p0 == inf ? 3 : 2) : (p1 <= 0 ? 0 : 1))];
        int w = p1 != inf ? 1 : (p0 != inf ? 0 : -1);
        if (w < 0) { wit[d - 1] = "-"; continue; }
        std::vector<std::string> items; int i = n, kk = k, ww = w;
        while (i > 0) { Back b = bk[i][kk][ww]; items.push_back(std::to_string((int)b.i) + ":" + std::to_string(b.line)); i = b.i; kk = b.k; ww = b.w; }
        std::string s; for (auto r = items.rbegin(); r != items.rend(); ++r) { if (!s.empty()) s += ','; s += *r; }
        wit[d - 1] = s;
      }
      std::cout << '\t' << wit[0] << '\t' << wit[1] << '\n'; ++done;
    }
  }
  std::cerr << "paths in graph " << idx << ", this shard " << done << "; d=1: wide<=0 " << stat[0] << ", wide>0 " << stat[1]
            << ", narrow only " << stat[2] << ", none " << stat[3] << "; d=2: wide<=0 " << stat[4] << ", wide>0 " << stat[5]
            << ", narrow only " << stat[6] << ", none " << stat[7] << "\n";
  return 0;
}
