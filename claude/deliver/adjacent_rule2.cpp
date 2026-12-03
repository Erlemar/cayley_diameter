// Adjacent residual edges against the complementary three gaps, with triple-run counts.
// Same rule as adjacent_rule.cpp (see there).  A run of a gap word is a maximal block of letters B, C; a gap is
// sparse if it has fewer than three runs.  Frontier of Codex's equations (1118)-(1120): a surviving six-gap
// description has total run count <= 22 and at least two sparse gaps.
// Output: counts of ordered descriptions (path, U, V, W) with total fiber in H and both complementary pairs
// non-residual, split by (inside the frontier or not) x (pass or fail), and the failing classes inside it.
// usage: adjacent_rule2 charts.txt residual.tsv threads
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

int addp(int x, int y) { if (x == inf || y == inf) return inf; return std::max(min_price, x + y); }
int runs_of(const std::string &w) { int r = 0; char prev = 'A'; for (char c : w) { if (c != 'A' && prev == 'A') ++r; prev = c; } return r; }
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
  const int G = (int)gaps.size(); if (G != 34484) { std::cerr << "unexpected gap count\n"; return 1; }
  auto pidx = [](int p) { return p == inf ? 13 : (p - min_price) / 3; };
  auto pval = [](int i) { return i == 13 ? inf : min_price + 3 * i; };
  std::vector<int> gf(G), g0(G), g1(G), gr(G);
  for (int i = 0; i < G; ++i) { Row r = menu("M" + gaps[i]); gf[i] = fib(gaps[i]); gr[i] = runs_of(gaps[i]); if (gr[i] > 6) { std::cerr << "runs > 6\n"; return 1; }
    g0[i] = std::min(r[2 * (0 - min_delta)], r[2 * (0 - min_delta) + 1]); g1[i] = std::min(r[2 * (1 - min_delta)], r[2 * (1 - min_delta) + 1]); }
  // right histogram index: fiber(18) x P1(14) x P2(14) x runs of U+V+W (0..18) x sparse gaps among U,V,W (0..3)
  const int RS = 18 * 14 * 14 * 19 * 4; int T = std::atoi(argv[3]);
  std::vector<std::vector<unsigned long long>> part(T, std::vector<unsigned long long>(RS, 0));
  std::atomic<int> next(0);
  auto work = [&](int t) {
    const int KEY = 18 * 6 * 14 * 14 * 7; std::vector<unsigned long long> hU(KEY, 0), hW(KEY, 0); std::vector<int> usedU, usedW;
    for (;;) { int v = next.fetch_add(1); if (v >= G) break;
      usedU.clear(); usedW.clear();
      for (int x = 0; x < G; ++x) {
        Row r = menu("M" + gaps[x] + "M" + gaps[v]); int p = r[2 * (1 - min_delta) + 1];
        if (p <= 0) { int key = (((gf[x] * 6 + (p - min_price) / 3) * 14 + pidx(g0[x])) * 14 + pidx(g1[x])) * 7 + gr[x]; if (!hU[key]) usedU.push_back(key); ++hU[key]; }
        Row s = menu("M" + gaps[v] + "M" + gaps[x]); int q = s[2 * (1 - min_delta) + 1];
        if (q <= 0) { int key = (((gf[x] * 6 + (q - min_price) / 3) * 14 + pidx(g0[x])) * 14 + pidx(g1[x])) * 7 + gr[x]; if (!hW[key]) usedW.push_back(key); ++hW[key]; }
      }
      for (int ku : usedU) { int ru = ku % 7, a = ku / 7; int p1u = a % 14, p0u = a / 14 % 14, vu = min_price + 3 * (a / 196 % 6), fu = a / 1176;
        for (int kw : usedW) { int rw = kw % 7, b = kw / 7; int p1w = b % 14, p0w = b / 14 % 14, vw = min_price + 3 * (b / 196 % 6), fw = b / 1176;
          int P1 = std::min(addp(vu, pval(p0w)), addp(pval(p0u), vw)), P2 = std::min(addp(vu, pval(p1w)), addp(pval(p1u), vw));
          if (P1 != inf && P1 > max_price) P1 = inf;
          if (P2 != inf && P2 > max_price) P2 = inf;
          int fr = fadd(fadd(fu, gf[v]), fw), rr = ru + gr[v] + rw, sp = (ru < 3) + (gr[v] < 3) + (rw < 3);
          part[t][(((fr * 14 + pidx(P1)) * 14 + pidx(P2)) * 19 + rr) * 4 + sp] += hU[ku] * hW[kw]; } }
      for (int k : usedU) hU[k] = 0;
      for (int k : usedW) hW[k] = 0;
    } };
  std::vector<std::thread> th; for (int t = 0; t < T; ++t) th.emplace_back(work, t);
  for (auto &x : th) x.join();
  std::vector<unsigned long long> R(RS, 0); for (auto &p : part) for (int i = 0; i < RS; ++i) R[i] += p[i];
  std::map<std::string, std::vector<std::string>> out_of, into;
  { std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0; while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows\n"; return 1; } }
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  std::map<std::array<int, 5>, std::pair<unsigned long long, std::string>> L; long long paths = 0;
  for (auto &mid : into) { auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) { ++paths; std::string pa = plain(a), pb = plain(mid.first), pc = plain(c); std::string w = "M" + pa + "M" + pb + "M" + pc; Row l = menu(w);
      int q1 = std::min(l[2 * (1 - min_delta)], l[2 * (1 - min_delta) + 1]), q2 = std::min(l[2 * (2 - min_delta)], l[2 * (2 - min_delta) + 1]);
      int ra = runs_of(pa), rb = runs_of(pb), rc = runs_of(pc);
      auto &e = L[{fib(w), q1, q2, ra + rb + rc, (ra < 3) + (rb < 3) + (rc < 3)}]; if (!e.first) e.second = a + " " + mid.first + " " + c; ++e.first; } }
  unsigned long long cnt[2][2] = {{0, 0}, {0, 0}}; unsigned long long runhist[37][2]; for (auto &x : runhist) x[0] = x[1] = 0;
  std::map<std::array<int, 6>, unsigned long long> failcls; std::map<std::array<int, 3>, std::pair<unsigned long long, std::string>> failleft;
  for (auto &kv : L) { int fl = kv.first[0], q1 = kv.first[1], q2 = kv.first[2], rl = kv.first[3], sl = kv.first[4]; unsigned long long c = kv.second.first;
    for (int fr = 0; fr < 18; ++fr) { int t = fadd(fl, fr), cap; if (t == 0) cap = 0; else if (t == 9) cap = 3; else continue;
      for (int i = 0; i < 14; ++i) for (int j = 0; j < 14; ++j) for (int rr = 0; rr < 19; ++rr) for (int sp = 0; sp < 4; ++sp) {
        unsigned long long m = R[(((fr * 14 + i) * 14 + j) * 19 + rr) * 4 + sp]; if (!m) continue;
        int P1 = pval(i), P2 = pval(j); bool ok = (q2 != inf && P1 != inf && q2 + P1 <= cap) || (q1 != inf && P2 != inf && q1 + P2 <= cap);
        bool frontier = (rl + rr <= 22) && (sl + sp >= 2);
        cnt[frontier][ok] += c * m; runhist[rl + rr][ok] += c * m;
        if (frontier && !ok) { failcls[{q1, q2, cap, P1, P2, 0}] += c * m; auto &e = failleft[{q1, q2, rl}]; if (!e.first) e.second = kv.second.second; e.first += c * m; } } } }
  std::cout << "two-edge paths " << paths << "; left classes (fiber, q1, q2, runs, sparse) " << L.size() << "\n";
  std::cout << "ordered descriptions, total fiber in H, both complementary pairs non-residual:\n";
  std::cout << "outside the frontier: pass " << cnt[0][1] << " fail " << cnt[0][0] << "\n";
  std::cout << "inside the frontier (total runs <= 22 and at least two sparse gaps): pass " << cnt[1][1] << " fail " << cnt[1][0] << "\n";
  std::cout << "by total run count: runs, pass, fail\n";
  for (int r = 0; r < 37; ++r) if (runhist[r][0] || runhist[r][1]) std::cout << r << '\t' << runhist[r][1] << '\t' << runhist[r][0] << '\n';
  std::cout << "failing classes inside the frontier: q1, q2, cap, P1, P2, descriptions (63 = none)\n";
  for (auto &kv : failcls) std::cout << kv.first[0] << '\t' << kv.first[1] << '\t' << kv.first[2] << '\t' << kv.first[3] << '\t' << kv.first[4] << '\t' << kv.second << '\n';
  std::cout << "failing left classes inside the frontier: q1, q2, left runs, descriptions, example path\n";
  for (auto &kv : failleft) std::cout << kv.first[0] << '\t' << kv.first[1] << '\t' << kv.first[2] << '\t' << kv.second.first << '\t' << kv.second.second << '\n';
  return 0;
}
