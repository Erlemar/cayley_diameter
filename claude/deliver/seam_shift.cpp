// Seam shift for the two-edge paths without a closed price (entry 59).
// Circle M a M b M c M U M V M W; (a, b), (b, c) residual rows with q1 = q2 = none for M a M b M c;
// U, V, W vertex-simple gaps with (U, V), (V, W) non-residual; total fiber (0,0) (cap 0) or (3,0) (cap 3).
// Seam A: halves  M b M c M U  |  M V M W M a.   Left: exact menu price at d = 1, 2, either flag.
//         Right (wide): P_d = min(V1(V,W) + p_{d-1}(a), p_{d-1}(V) + V1(W,a)).
// Seam B: halves  M c M U M V  |  M W M a M b.   Left (wide): P_d = min(V1(c,U) + p_{d-1}(V), p_{d-1}(c) + V1(U,V)).
//         Right (wide): P_d = min(V1(W,a) + p_{d-1}(b), p_{d-1}(W) + V1(a,b)).
// V1(x, y) = menu(M x M y) at discrepancy 1 with a wide tile (may be positive or none for residual pairs);
// p_d(x) = menu(M x) at discrepancy d, either flag.  A seam passes iff L2 + R1 <= cap or L1 + R2 <= cap.
// All prices are upper prices of the restricted chart search.  Fail = neither seam passes (the original seam
// fails by definition); it is not an obstruction.
// usage: seam_shift charts.txt residual.tsv threads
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

int addp(int x, int y) { if (x == inf || y == inf) return inf; int c = std::max(min_price, x + y); return c > max_price ? inf : c; }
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
  auto at = [](const Row &r, int d) { return std::min(r[2 * (d - min_delta)], r[2 * (d - min_delta) + 1]); };
  auto wide1 = [](const Row &r) { return (int)r[2 * (1 - min_delta) + 1]; };
  std::vector<int> gf(G), g0(G), g1(G);
  for (int i = 0; i < G; ++i) { Row r = menu("M" + gaps[i]); gf[i] = fib(gaps[i]); g0[i] = at(r, 0); g1[i] = at(r, 1); }
  std::map<std::string, std::vector<std::string>> out_of, into;
  { std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0; while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows\n"; return 1; } }
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  struct Path { std::string a, b, c; int fl; int p0a, p1a, p0b, p1b, p0c, p1c, vab; std::vector<int8_t> q1, q2, vcU, vWa; };
  std::vector<Path> P;
  for (auto &mid : into) { auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) { std::string pa = plain(a), pb = plain(mid.first), pc = plain(c); Row l = menu("M" + pa + "M" + pb + "M" + pc);
      if (at(l, 1) != inf || at(l, 2) != inf) continue;
      Path p; p.a = pa; p.b = pb; p.c = pc; p.fl = fib(pa + pb + pc);
      Row ra = menu("M" + pa), rb = menu("M" + pb), rc = menu("M" + pc); p.p0a = at(ra, 0); p.p1a = at(ra, 1); p.p0b = at(rb, 0); p.p1b = at(rb, 1); p.p0c = at(rc, 0); p.p1c = at(rc, 1);
      p.vab = wide1(menu("M" + pa + "M" + pb));
      p.q1.resize(G); p.q2.resize(G); p.vcU.resize(G); p.vWa.resize(G);
      for (int x = 0; x < G; ++x) { Row r = menu("M" + pb + "M" + pc + "M" + gaps[x]); p.q1[x] = at(r, 1); p.q2[x] = at(r, 2);
        p.vcU[x] = wide1(menu("M" + pc + "M" + gaps[x])); p.vWa[x] = wide1(menu("M" + gaps[x] + "M" + pa)); }
      P.push_back(p); } }
  const int NP = (int)P.size(); std::cerr << "paths without a closed price: " << NP << "\n";
  int T = std::atoi(argv[3]);
  // per path: [total, fail both, pass A, pass B]
  std::vector<std::array<unsigned long long, 4>> res(NP, {0, 0, 0, 0}); std::mutex mu; std::atomic<int> next(0);
  auto work = [&]() {
    std::vector<std::array<unsigned long long, 4>> loc(NP, {0, 0, 0, 0});
    std::vector<int8_t> vU(G), vW(G); std::map<std::array<int8_t, 5>, unsigned long long> hU, hW;
    for (;;) { int v = next.fetch_add(1); if (v >= G) break;
      for (int x = 0; x < G; ++x) { vU[x] = wide1(menu("M" + gaps[x] + "M" + gaps[v])); vW[x] = wide1(menu("M" + gaps[v] + "M" + gaps[x])); }
      for (int pi = 0; pi < NP; ++pi) { const Path &p = P[pi]; hU.clear(); hW.clear();
        for (int x = 0; x < G; ++x) {
          if (vU[x] <= 0) { int b1 = std::min(addp(p.vcU[x], g0[v]), addp(p.p0c, vU[x])), b2 = std::min(addp(p.vcU[x], g1[v]), addp(p.p1c, vU[x]));
            ++hU[{(int8_t)gf[x], p.q1[x], p.q2[x], (int8_t)b1, (int8_t)b2}]; }
          if (vW[x] <= 0) { int a1 = std::min(addp(vW[x], p.p0a), addp(g0[v], p.vWa[x])), a2 = std::min(addp(vW[x], p.p1a), addp(g1[v], p.vWa[x]));
            int b1 = std::min(addp(p.vWa[x], p.p0b), addp(g0[x], p.vab)), b2 = std::min(addp(p.vWa[x], p.p1b), addp(g1[x], p.vab));
            ++hW[{(int8_t)gf[x], (int8_t)a1, (int8_t)a2, (int8_t)b1, (int8_t)b2}]; } }
        int fbase = fadd(p.fl, gf[v]);
        for (auto &u : hU) for (auto &w : hW) { int t = fadd(fadd(fbase, u.first[0]), w.first[0]), cap; if (t == 0) cap = 0; else if (t == 9) cap = 3; else continue;
          unsigned long long m = u.second * w.second;
          int lA1 = u.first[1], lA2 = u.first[2], rA1 = w.first[1], rA2 = w.first[2], lB1 = u.first[3], lB2 = u.first[4], rB1 = w.first[3], rB2 = w.first[4];
          bool okA = (lA2 != inf && rA1 != inf && lA2 + rA1 <= cap) || (lA1 != inf && rA2 != inf && lA1 + rA2 <= cap);
          bool okB = (lB2 != inf && rB1 != inf && lB2 + rB1 <= cap) || (lB1 != inf && rB2 != inf && lB1 + rB2 <= cap);
          loc[pi][0] += m; if (!okA && !okB) loc[pi][1] += m; if (okA) loc[pi][2] += m; if (okB) loc[pi][3] += m; } } }
    std::lock_guard<std::mutex> g(mu); for (int i = 0; i < NP; ++i) for (int k = 0; k < 4; ++k) res[i][k] += loc[i][k]; };
  std::vector<std::thread> th; for (int t = 0; t < T; ++t) th.emplace_back(work);
  for (auto &x : th) x.join();
  unsigned long long tot[4] = {0, 0, 0, 0};
  std::cout << "path a, b, c; descriptions; fail both shifted seams; pass seam A; pass seam B\n";
  for (int i = 0; i < NP; ++i) { for (int k = 0; k < 4; ++k) tot[k] += res[i][k];
    std::cout << (P[i].a.empty() ? "_" : P[i].a) << ' ' << (P[i].b.empty() ? "_" : P[i].b) << ' ' << (P[i].c.empty() ? "_" : P[i].c) << '\t' << res[i][0] << '\t' << res[i][1] << '\t' << res[i][2] << '\t' << res[i][3] << '\n'; }
  std::cout << "paths " << NP << "; descriptions " << tot[0] << "; fail both shifted seams " << tot[1] << "; pass seam A " << tot[2] << "; pass seam B " << tot[3] << "\n";
  return 0;
}
