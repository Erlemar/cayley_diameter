// Adjacent residual edges against the complementary three gaps, complementary 3-gap rule (Codex 2026-12-02 20:58 UTC,
// AGY-24 Suite 3).  Circle M a M b M c M U M V M W: (a, b), (b, c) residual rows; U, V, W vertex-simple gaps with
// both pairs (U, V), (V, W) NON-residual, i.e. V1 := menu(M x M y) at discrepancy 1 with a wide tile is <= 0.
// Right half prices (upper bounds, wide): P1 = min(V1(U,V) + p0(W), p0(U) + V1(V,W)),
//                                         P2 = min(V1(U,V) + p1(W), p1(U) + V1(V,W)),
// p_d(x) = min over flags of menu(M x) at discrepancy d.  Left half: q_d = min over flags of menu(M a M b M c) at d.
// Pass iff q2 + P1 <= cap or q1 + P2 <= cap, cap = 0 for total fiber (0,0) and 3 for (3,0); other fibers skipped.
// Counts ordered descriptions (path, U, V, W).  All prices are upper bounds of the restricted chart search; a
// failure means only that this rule does not certify the description.
// usage: adjacent_rule charts.txt residual.tsv threads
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
  std::vector<int> gf(G), g0(G), g1(G);
  for (int i = 0; i < G; ++i) { Row r = menu("M" + gaps[i]); gf[i] = fib(gaps[i]);
    g0[i] = std::min(r[2 * (0 - min_delta)], r[2 * (0 - min_delta) + 1]); g1[i] = std::min(r[2 * (1 - min_delta)], r[2 * (1 - min_delta) + 1]);
    if ((g0[i] != inf && (g0[i] - min_price) % 3) || (g1[i] != inf && (g1[i] - min_price) % 3)) { std::cerr << "price not a multiple of 3\n"; return 1; } }
  int T = std::atoi(argv[3]);
  std::vector<std::vector<unsigned long long>> part(T, std::vector<unsigned long long>(18 * 14 * 14, 0));
  std::atomic<int> next(0); std::atomic<long long> nonres(0), respairs(0), odd(0);
  auto work = [&](int t) {
    const int KEY = 18 * 6 * 14 * 14; std::vector<unsigned long long> hU(KEY, 0), hW(KEY, 0); std::vector<int> usedU, usedW;
    for (;;) { int v = next.fetch_add(1); if (v >= G) break;
      usedU.clear(); usedW.clear(); long long nr = 0, rs = 0, od = 0;
      for (int x = 0; x < G; ++x) {
        Row r = menu("M" + gaps[x] + "M" + gaps[v]); int p = r[2 * (1 - min_delta) + 1];
        if (p <= 0) { if ((p - min_price) % 3) ++od; int key = ((gf[x] * 6 + (p - min_price) / 3) * 14 + pidx(g0[x])) * 14 + pidx(g1[x]); if (!hU[key]) usedU.push_back(key); ++hU[key]; ++nr; } else ++rs;
        Row s = menu("M" + gaps[v] + "M" + gaps[x]); int q = s[2 * (1 - min_delta) + 1];
        if (q <= 0) { int key = ((gf[x] * 6 + (q - min_price) / 3) * 14 + pidx(g0[x])) * 14 + pidx(g1[x]); if (!hW[key]) usedW.push_back(key); ++hW[key]; }
      }
      nonres += nr; respairs += rs; odd += od;
      for (int ku : usedU) { int p1u = ku % 14, p0u = ku / 14 % 14, vu = min_price + 3 * (ku / 196 % 6), fu = ku / 1176;
        for (int kw : usedW) { int p1w = kw % 14, p0w = kw / 14 % 14, vw = min_price + 3 * (kw / 196 % 6), fw = kw / 1176;
          int P1 = std::min(addp(vu, pval(p0w)), addp(pval(p0u), vw)), P2 = std::min(addp(vu, pval(p1w)), addp(pval(p1u), vw));
          if (P1 != inf && P1 > max_price) P1 = inf;
          if (P2 != inf && P2 > max_price) P2 = inf;
          int fr = fadd(fadd(fu, gf[v]), fw);
          part[t][(fr * 14 + pidx(P1)) * 14 + pidx(P2)] += hU[ku] * hW[kw]; } }
      for (int k : usedU) hU[k] = 0;
      for (int k : usedW) hW[k] = 0;
    } };
  std::vector<std::thread> th; for (int t = 0; t < T; ++t) th.emplace_back(work, t);
  for (auto &x : th) x.join();
  std::vector<unsigned long long> R(18 * 14 * 14, 0); for (auto &p : part) for (size_t i = 0; i < R.size(); ++i) R[i] += p[i];
  unsigned long long rt = 0; for (auto x : R) rt += x;
  std::cout << "ordered pairs of gaps: non-residual (V1 <= 0) " << nonres << ", residual " << respairs << " (Codex's table has 27971); prices off the 3-grid " << odd
            << "; complementary triples with both pairs non-residual " << rt << "\n";
  std::map<std::string, std::vector<std::string>> out_of, into;
  { std::ifstream in(argv[2]); std::string a, b; int p; long rows = 0; while (in >> a >> b >> p) { out_of[a].push_back(b); into[b].push_back(a); ++rows; }
    if (rows != 27971) { std::cerr << "unexpected residual rows\n"; return 1; } }
  auto plain = [](const std::string &g) { return g == "_" ? std::string() : g; };
  std::map<std::array<int, 3>, std::pair<unsigned long long, std::string>> L; long long paths = 0;
  for (auto &mid : into) { auto it = out_of.find(mid.first); if (it == out_of.end()) continue;
    for (auto &a : mid.second) for (auto &c : it->second) { ++paths; std::string w = "M" + plain(a) + "M" + plain(mid.first) + "M" + plain(c); Row l = menu(w);
      int q1 = std::min(l[2 * (1 - min_delta)], l[2 * (1 - min_delta) + 1]), q2 = std::min(l[2 * (2 - min_delta)], l[2 * (2 - min_delta) + 1]);
      auto &e = L[{fib(w), q1, q2}]; if (!e.first) e.second = a + " " + mid.first + " " + c; ++e.first; } }
  std::cout << "left classes: fiber #A mod 6, fiber d mod 3, q1, q2, paths, example, complements passing, failing (63 = none)\n";
  unsigned long long pass = 0, fail = 0;
  std::map<std::array<int, 6>, unsigned long long> failcls;
  for (auto &kv : L) { int fl = kv.first[0], q1 = kv.first[1], q2 = kv.first[2]; unsigned long long cnt = kv.second.first, cp = 0, cf = 0;
    for (int fr = 0; fr < 18; ++fr) { int t = fadd(fl, fr), cap; if (t == 0) cap = 0; else if (t == 9) cap = 3; else continue;
      for (int i = 0; i < 14; ++i) for (int j = 0; j < 14; ++j) { unsigned long long m = R[(fr * 14 + i) * 14 + j]; if (!m) continue;
        int P1 = pval(i), P2 = pval(j); bool ok = (q2 != inf && P1 != inf && q2 + P1 <= cap) || (q1 != inf && P2 != inf && q1 + P2 <= cap);
        if (ok) cp += m; else { cf += m; failcls[{fl, q1, q2, cap, P1, P2}] += cnt * m; } } }
    pass += cnt * cp; fail += cnt * cf;
    std::cout << fl / 3 << '\t' << fl % 3 << '\t' << q1 << '\t' << q2 << '\t' << cnt << '\t' << kv.second.second << '\t' << cp << '\t' << cf << '\n'; }
  std::cout << "two-edge paths " << paths << "; left classes " << L.size() << "\n";
  std::cout << "ordered descriptions (path, U, V, W), total fiber in H, both complementary pairs non-residual: " << pass + fail << "; pass " << pass << "; fail " << fail << "\n";
  std::cout << "failing classes: left #A mod 6, left d mod 3, q1, q2, cap, P1, P2, descriptions\n";
  for (auto &kv : failcls) std::cout << kv.first[0] / 3 << '\t' << kv.first[0] % 3 << '\t' << kv.first[1] << '\t' << kv.first[2] << '\t' << kv.first[3] << '\t' << kv.first[4] << '\t' << kv.first[5] << '\t' << kv.second << '\n';
  return 0;
}
