// Test cyclic orders of non-neutral components and certify insertions of six
// neutral pairs.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int inf = 100000;
int rectangle(int a, int b) {
  int z = a * b;
  return z / 3 + z % 3 + 2 * (min(a, b) == 1 && z % 3) + 2 * (z == 1);
}
int bits(int m) { return __builtin_popcount(unsigned(m)); }
struct Chart {
  int positives = 0, negatives = 0, cost = inf;
  map<int, int> next;
};
struct Entry {
  int cost = inf, covered = 0, split = 0, leaf = -1;
};
struct Result {
  int best, unprotected;
};
struct Family {
  const vector<Chart> &bank;
  const vector<int> &widths;
  const vector<int> &positives;
  int neutral, id, depth, max_open;
  set<int> &selected;
  vector<int> special, gaps, word, before;
  uint64_t bases = 0, visited = 0, small = 0, open = 0, grown = 0;
  void build() {
    word.clear();
    before.clear();
    for (int j = 0; j < int(special.size()); ++j) {
      word.push_back(special[j]);
      before.push_back((j + special.size() - 1) % special.size());
      for (int r = 0; r < gaps[j]; ++r) {
        word.push_back(neutral);
        before.push_back(j);
      }
    }
  }
  Result price(int variable) {
    const int h = word.size();
    vector<int> ps(2 * h + 1), ns(2 * h + 1);
    for (int i = 0; i < 2 * h; ++i) {
      int a = word[i % h];
      ps[i + 1] = ps[i] + positives[a];
      ns[i + 1] = ns[i] + widths[a] - positives[a];
    }
    int n = ns[h] + ps[h], bound = (n * n / 4 + 4) / 3;
    vector<vector<Entry>> dp(h, vector<Entry>(h + 1));
    for (int start = 0; start < h; ++start) {
      int p = 0;
      for (int i = 1; i <= h; ++i) {
        auto it = bank[p].next.find(word[(start + i - 1) % h]);
        if (it == bank[p].next.end())
          break;
        p = it->second;
        if (bank[p].cost == inf)
          continue;
        if (bank[p].positives != ps[start + i] - ps[start] ||
            bank[p].negatives != ns[start + i] - ns[start])
          throw runtime_error("leaf populations");
        dp[start][i] = {bank[p].cost, (1 << before[start]) & variable, 0, p};
      }
    }
    for (int len = 2; len <= h; ++len)
      for (int start = 0; start < h; ++start) {
        auto &dst = dp[start][len];
        int end = start + len;
        for (int cut = start + 1; cut < end; ++cut) {
          const auto u = dp[start][cut - start], v = dp[cut % h][end - cut];
          int ch = u.cost + v.cost +
                   rectangle(ns[cut] - ns[start], ps[end] - ps[cut]) +
                   rectangle(ns[end] - ns[cut], ps[cut] - ps[start]);
          int mask = u.covered | v.covered;
          if (ch < dst.cost ||
              (ch == dst.cost && bits(mask) > bits(dst.covered)))
            dst = {ch, mask, cut - start, -1};
        }
      }
    int best = inf, left = -1, chosen = -1;
    for (int start = 0; start < h; ++start) {
      auto z = dp[start][h];
      best = min(best, z.cost);
      if (z.cost <= bound &&
          (left < 0 || bits(variable & ~z.covered) < bits(left))) {
        left = variable & ~z.covered;
        chosen = start;
      }
    }
    if (chosen >= 0) {
      vector<pair<int, int>> stack{{chosen, h}};
      while (!stack.empty()) {
        auto [i, len] = stack.back();
        stack.pop_back();
        auto e = dp[i][len];
        if (!e.split) {
          if (e.leaf < 0)
            throw runtime_error("Unpriced selected chart");
          selected.insert(e.leaf);
        } else {
          stack.emplace_back(i, e.split);
          stack.emplace_back((i + e.split) % h, len - e.split);
        }
      }
    }
    return {best, left};
  }
  void extend(int variable) {
    ++visited;
    build();
    auto p = price(variable);
    int n = 0;
    for (int i : word)
      n += widths[i];
    int limit = (n * n / 4 + 4) / 3;
    if (p.unprotected < 0) {
      if (n <= 20) {
        ++small;
        p.unprotected = variable;
      } else {
        ++open;
        if (!max_open || open <= max_open) {
          cout << "Open " << id << ' ' << n << ' ' << p.best << ' ' << limit
               << " gaps";
          for (int g : gaps)
            cout << ' ' << g;
          cout << endl;
        }
        return;
      }
    }
    for (int j = 0; j < int(gaps.size()); ++j)
      if (p.unprotected & (1 << j)) {
        if (n > 20 && gaps[j] >= depth)
          throw runtime_error("Long neutral gap lacks a boundary");
        gaps[j] += 6;
        ++grown;
        extend(variable);
        gaps[j] -= 6;
        variable &= ~(1 << j);
      }
  }
  void roots(int i) {
    if (i == int(gaps.size())) {
      ++bases;
      extend((1 << i) - 1);
      return;
    }
    for (gaps[i] = 0; gaps[i] < 6; ++gaps[i])
      roots(i + 1);
  }
};
int main(int argc, char **argv) {
  if (argc < 4 || argc > 6)
    return 2;
  ifstream tiles(argv[1]), jobs(argv[2]);
  if (!tiles || !jobs)
    return 2;
  int neutral = stoi(argv[3]), maxopen = argc >= 5 ? stoi(argv[4]) : 0,
      depth = 0;
  vector<Chart> bank(1);
  map<int, pair<int, int>> atoms;
  map<int, vector<int>> names;
  set<int> selected;
  string line;
  while (getline(tiles, line)) {
    istringstream in(line);
    int q, k, c, id;
    in >> q >> k >> c;
    vector<int> seq;
    while (in >> id)
      seq.push_back(id);
    if (seq.empty())
      throw runtime_error("no chart atoms");
    if (seq.size() == 1)
      atoms[seq[0]] = {q, k};
    int p = 0;
    for (int a : seq) {
      auto it = bank[p].next.find(a);
      if (it == bank[p].next.end()) {
        int child = bank.size();
        bank[p].next[a] = child;
        bank.emplace_back();
        p = child;
      } else
        p = it->second;
    }
    if (bank[p].cost != inf)
      throw runtime_error("duplicate chart");
    bank[p].cost = c;
    bank[p].positives = q;
    bank[p].negatives = k;
    names[p] = seq;
    depth = max(depth, int(seq.size()));
  }
  vector<int> w(atoms.rbegin()->first + 1), pos(w.size());
  for (auto [i, v] : atoms) {
    w[i] = v.first + v.second;
    pos[i] = v.first;
  }
  vector<int> neu(6, neutral);
  int p = 0;
  for (int a : neu)
    p = bank[p].next.at(a);
  if (bank[p].cost != 12)
    throw runtime_error("Neutral insertion price");
  selected.insert(p);
  uint64_t open = 0;
  while (getline(jobs, line)) {
    const auto split = line.find('|');
    istringstream in(line.substr(0, split));
    int id, a;
    if (!(in >> id))
      return 2;
    Family f{bank, w, pos, neutral, id, depth, maxopen, selected};
    while (in >> a)
      f.special.push_back(a);
    if (!in.eof() || f.special.empty())
      return 2;
    f.gaps.resize(f.special.size());
    unsigned fixed = 0;
    if (split != string::npos) {
      istringstream prefix(line.substr(split + 1));
      while (prefix >> a) {
        if (fixed == f.gaps.size() || a < 0 || a >= 6)
          return 2;
        f.gaps[fixed++] = a;
      }
      if (!prefix.eof() || fixed == 0)
        return 2;
    }
    f.roots(fixed);
    open += f.open;
    cout << "Family " << id << ' ' << f.bases << ' ' << f.visited << ' '
         << f.small << ' ' << f.open << ' ' << f.grown << endl;
  }
  if (argc == 6) {
    ofstream out(argv[5]);
    if (!out)
      return 2;
    for (int node : selected) {
      auto it = names.find(node);
      if (it == names.end())
        throw runtime_error("Unknown chosen leaf");
      for (int a : it->second)
        out << a << ' ';
      out << '\n';
    }
  }
  return open ? 1 : 0;
}
