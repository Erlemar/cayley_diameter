// Extend a verified local chart partition through arbitrary runs of six neutral
// components.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int INF = 99999;
int rc(int a, int b) {
  int x = a * b;
  return x / 3 + x % 3 + 2 * (min(a, b) == 1 && x % 3) + 2 * (x == 1);
}
struct Trie {
  map<int, int> next;
  int q = 0, k = 0, c = INF;
};
struct Tile {
  int l, q, k, E, node;
};
struct Path {
  int val = INF, prev = 0, node = 0;
};
vector<Trie> trie(1);
int horizon = 0;
set<int> used;
struct Task {
  int d, mod, D, kD, W;
  vector<int> L, R, X, counts;
  unsigned long long reps = 0, visits = 0, open = 0, shorts = 0;
  vector<int> a, g;
  int m, K, n, limit;
  vector<vector<Tile>> tiles;
  void form() {
    a.clear();
    g.clear();
    K = 0;
    auto append = [&](int value, int gap) {
      a.push_back(value);
      g.push_back(gap);
      K += value == D ? kD : value;
    };
    append(D, -1);
    for (int x : R)
      append(x, -1);
    for (int i = 0; i < counts.size(); ++i) {
      for (int j = 0; j < counts[i]; ++j)
        append(1, i);
      append(i < X.size() ? X[i] : L.at(0), i);
    }
    for (int j = 1; j < L.size(); ++j)
      append(L[j], -1);
    m = int(a.size()) + 1;
    if (K - m != d || m % 6 != mod)
      throw runtime_error("Generated ring has the wrong populations");
    n = K + m;
    limit = d * d / 4 + 4;
  }
  void fill() {
    int h = a.size();
    tiles.assign(h, {});
    for (int i = 0; i < h; ++i) {
      int node = 0;
      for (int j = 0; j < h && j < horizon; ++j) {
        int val = a[(i + j) % h];
        auto it = trie[node].next.find(val);
        if (it == trie[node].next.end())
          break;
        node = it->second;
        const auto &p = trie[node];
        if (p.c == INF)
          continue;
        int E = 3 * p.c - p.q * p.k;
        tiles[i].push_back({j + 1, p.q, p.k, E, node});
      }
    }
  }
  // A leaf may have any positive quota in this fallback. Retain its actual
  // exchange price.
  int binaryTree(int variable) {
    struct Entry {
      int cost = INF, cut = -1, node = 0;
    };
    int count = a.size(), bestmask = -1;
    vector<vector<Entry>> table(count, vector<Entry>(count + 1));
    vector<int> pos(2 * count + 1), neg(2 * count + 1);
    for (int i = 0; i < 2 * count; ++i) {
      bool special = i % count == 0;
      pos[i + 1] = pos[i] + (special ? 2 : 1);
      neg[i + 1] = neg[i] + (special ? kD : a[i % count]);
    }
    for (int start = 0; start < count; ++start)
      for (const auto &t : tiles[start])
        table[start][t.l] = {trie[t.node].c, 0, t.node};
    for (int size = 2; size <= count; ++size)
      for (int start = 0; start < count; ++start) {
        auto &entry = table[start][size];
        int end = start + size;
        for (int x = start + 1; x < end; ++x) {
          int price =
              table[start][x - start].cost + table[x % count][end - x].cost;
          price += rc(neg[x] - neg[start], pos[end] - pos[x]) +
                   rc(neg[end] - neg[x], pos[x] - pos[start]);
          if (price < entry.cost)
            entry = {price, x - start, 0};
        }
      }
    for (int start = 0; start < count; ++start) {
      if (table[start][count].cost > (n * n / 4 + 4) / 3)
        continue;
      int mask = variable;
      std::function<void(int, int)> trace = [&](int i, int len) {
        auto e = table[i][len];
        if (e.cut) {
          trace(i, e.cut);
          trace((i + e.cut) % count, len - e.cut);
          return;
        }
        if (g[i] >= 0)
          mask &= ~(1 << g[i]);
        used.insert(e.node);
      };
      trace(start, count);
      if (bestmask < 0 ||
          __builtin_popcount(mask) < __builtin_popcount(bestmask))
        bestmask = mask;
      if (!bestmask)
        break;
    }
    return bestmask;
  }
  int certify(int variable) {
    fill();
    int h = a.size(), bestmask = -1;
    vector<array<Path, 2>> dp(h + 1);
    bool irregular = m % 3 != 0;
    for (int start = 0; start < min(h, horizon); ++start) {
      fill_n(dp.begin(), h + 1, array<Path, 2>{});
      dp[0][0].val = 0;
      for (int i = 0; i < h; ++i) {
        if (dp[i][0].val == INF && dp[i][1].val == INF)
          continue;
        for (Tile t : tiles[(start + i) % h]) {
          if (i + t.l > h)
            break;
          bool irregularTile = t.q % 3 != 0;
          int v = t.E;
          if (irregularTile) {
            if (t.q % 3 != m % 3)
              continue;
            if (t.q != m) {
              int rest = K - t.k;
              v += 3 * rc(t.q, rest) - t.q * rest;
            }
          }
          for (int old = 0; old + irregularTile <= 1; ++old) {
            if (dp[i][old].val == INF)
              continue;
            int score = dp[i][old].val + v;
            auto &dest = dp[i + t.l][old + irregularTile];
            if (score < dest.val)
              dest = {score, t.l, t.node};
          }
        }
      }
      if (dp[h][irregular].val > limit)
        continue;
      int mask = variable;
      vector<int> nodes;
      for (int i = h, flag = irregular; i;) {
        auto z = dp[i][flag];
        nodes.push_back(z.node);
        int gap = g[(start + i) % h];
        if (gap >= 0)
          mask &= ~(1 << gap);
        flag -= trie[z.node].q % 3 != 0;
        i -= z.prev;
      }
      if (bestmask < 0 ||
          __builtin_popcount(mask) < __builtin_popcount(bestmask)) {
        bestmask = mask;
        used.insert(nodes.begin(), nodes.end());
        if (!mask)
          return 0;
      }
    }
    return bestmask < 0 ? binaryTree(variable) : bestmask;
  }
  // Extend by the first currently unprotected gap that grows, freezing earlier
  // ones.
  void extensions(int variable) {
    ++visits;
    form();
    int sensitive = certify(variable);
    if (sensitive < 0) {
      if (n <= 20) {
        ++shorts;
        sensitive = variable;
      } else {
        ++open;
        if (open <= 5) {
          cout << "Open " << d << ' ' << mod << ' ' << W << ' ' << m
               << " atoms";
          for (auto z : a)
            cout << ' ' << z;
          cout << " gaps";
          for (auto z : counts)
            cout << ' ' << z;
          cout << endl;
        }
        return;
      }
    }
    for (int j = 0; j < counts.size(); ++j)
      if (sensitive & (1 << j)) {
        if (counts[j] >= horizon)
          throw runtime_error("An internal gap exceeds every tile");
        counts[j] += 6;
        extensions(variable);
        counts[j] -= 6;
        variable &= ~(1 << j);
      }
  }
  void gaps(int j, int sum) {
    if (j + 1 == counts.size()) {
      counts[j] =
          (mod - ((2 + L.size() + R.size() + X.size() + sum) % 6) + 6) % 6;
      ++reps;
      extensions((1 << counts.size()) - 1);
      return;
    }
    for (int k = 0; k < 6; ++k) {
      counts[j] = k;
      gaps(j + 1, sum + k);
    }
  }
  void compositions(int left) {
    if (!left) {
      counts.resize(X.size() + 1);
      gaps(0, 0);
      return;
    }
    for (int x = 1; x <= left; ++x) {
      X.push_back(1 + x);
      compositions(left - x);
      X.pop_back();
    }
  }
};
int main(int argc, char **argv) {
  if (argc != 4)
    return 2;
  ifstream file(argv[1]), jobs(argv[2]);
  ofstream log(argv[3]);
  vector<string> name(1);
  string hex;
  int q, k, c;
  if (!file || !jobs || !log)
    throw runtime_error("Cannot open input or output");
  while (file >> hex) {
    if (!(file >> q >> k >> c) || hex.empty() || hex.size() % 2 || q < 1 ||
        k < 1 || c < 0)
      throw runtime_error("Invalid chart record");
    int p = 0;
    int positives = 0, negatives = 0;
    for (int i = 0; i < hex.size(); i += 2) {
      int x = stoi(hex.substr(i, 2), nullptr, 16);
      if (x >= 1 && x <= 10) {
        ++positives;
        negatives += x;
      } else {
        int width = 1;
        while (width <= 10 && x > 32 + width * (width + 1) / 2)
          ++width;
        if (x <= 32 || width > 10)
          throw runtime_error("Unknown chart component");
        positives += 2;
        negatives += width;
      }
      auto it = trie[p].next.find(x);
      if (it == trie[p].next.end()) {
        int ch = trie.size();
        trie[p].next[x] = ch;
        trie.emplace_back();
        name.push_back("");
        p = ch;
      } else
        p = it->second;
    }
    if (positives != q || negatives != k || trie[p].c != INF)
      throw runtime_error("Inconsistent or duplicate chart record");
    trie[p].q = q;
    trie[p].k = k;
    trie[p].c = c;
    name[p] = hex;
    horizon = max(horizon, int(hex.size() / 2));
  }
  unsigned long long unresolved = 0;
  int id, d, m, D, kD, W, nl, nr;
  set<int> seen;
  while (jobs >> id) {
    if (!(jobs >> d >> m >> D >> kD >> W >> nl >> nr) ||
        !seen.insert(id).second || d < 0 || d > 6 || m < 0 || m >= 6 ||
        kD < 1 || kD > d + 2 || D <= 32 + kD * (kD - 1) / 2 ||
        D > 32 + kD * (kD + 1) / 2 || nl < 1 || nr < 1 || nl > 6 || nr > 6 ||
        W < 0 || W > d + 1)
      throw runtime_error("Invalid context signature");
    Task t;
    t.d = d;
    t.mod = m;
    t.D = D;
    t.kD = kD;
    t.W = W;
    t.L.resize(nl);
    t.R.resize(nr);
    for (int &x : t.L)
      jobs >> x;
    for (int &x : t.R)
      jobs >> x;
    int total = W + kD - 1;
    for (const auto &side : {t.L, t.R})
      for (int x : side) {
        if (x < 1 || x > d + 2)
          throw runtime_error("Invalid ordinary component width");
        total += x - 1;
      }
    if (!jobs || total != d + 1)
      throw runtime_error("Invalid context");
    t.compositions(W);
    unresolved += t.open;
    cout << "Cell " << id << ' ' << d << ' ' << m << ' ' << W << ' ' << t.reps
         << ' ' << t.visits << ' ' << t.shorts << ' ' << t.open << endl;
  }
  if (!file.eof() || !jobs.eof())
    throw runtime_error("Incomplete numeric input");
  for (int z : used)
    log << name[z] << '\n';
  return unresolved ? 1 : 0;
}
