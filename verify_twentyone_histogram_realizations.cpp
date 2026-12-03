// List every cyclically distinct board for each prescribed displacement
// histogram.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace std;

constexpr int n = 21, full = (1 << n) - 1;
using Row = array<int, n>;
int mod(int x) { return (x + n) % n; }
int pop(int mask) { return __builtin_popcount(mask); }
int bit(int mask) { return __builtin_ctz(mask); }
struct Realizations {
  Row left{}, value{};
  int marker = 0, id = 0;
  ostream *out;
  array<uint64_t, 2> rooted{}, orbits{}, sparse{};
  uint64_t visits = 0;
  void finish() {
    int sign = 0, used = 0;
    for (int i = 0; i < n; ++i) {
      int rank = mod(i + value[i]);
      sign ^= pop(used >> (rank + 1)) % 2;
      used |= 1 << rank;
    }
    ++rooted[sign];
    // Conjugation by a translation cyclically rotates the displacement word.
    for (int j = 1; j < n; ++j)
      if (value[j] == marker) {
        for (int i = 0; i < n; ++i) {
          int other = value[(i + j) % n];
          if (other == value[i])
            continue;
          if (other < value[i])
            return;
          break;
        }
      }
    ++orbits[sign];
    bool triple = false;
    for (int i = 0; i < n; ++i)
      triple |=
          value[i] == value[(i + 1) % n] && value[i] == value[(i + 2) % n];
    sparse[sign] += !triple;
    if (out) {
      *out << id + 1;
      for (int i = 0; i < n; ++i)
        *out << ' ' << mod(i + value[i]);
      *out << '\n';
    }
  }
  void search(int sites, int targets) {
    ++visits;
    if (!sites) {
      finish();
      return;
    }
    Row bysite{}, bytarget{}, bydigit{};
    for (int u = sites; u; u &= u - 1) {
      int i = bit(u);
      for (int v = targets; v; v &= v - 1) {
        int j = bit(v), a = mod(j - i);
        if (left[a]) {
          bysite[i] |= 1 << j;
          bytarget[j] |= 1 << i;
          bydigit[a] |= 1 << i;
        }
      }
    }
    int forced = -1;
    for (int a = 0; a < n; ++a)
      if (left[a]) {
        int avail = pop(bydigit[a]);
        if (avail < left[a])
          return;
        if (avail == left[a])
          forced = a;
      }
    int start = -1, end = -1, options = 0, best = n + 1;
    if (forced >= 0) {
      start = bit(bydigit[forced]);
      options = 1 << mod(start + forced);
    } else {
      for (int u = sites; u; u &= u - 1) {
        int i = bit(u), z = pop(bysite[i]);
        if (z < best) {
          start = i;
          best = z;
          options = bysite[i];
        }
      }
      for (int v = targets; v; v &= v - 1) {
        int j = bit(v), z = pop(bytarget[j]);
        if (z < best) {
          start = -1;
          end = j;
          best = z;
          options = bytarget[j];
        }
      }
    }
    for (int v = options; v; v &= v - 1) {
      int i = start < 0 ? bit(v) : start, j = start < 0 ? end : bit(v);
      int a = mod(j - i);
      --left[a];
      value[i] = a;
      search(sites ^ (1 << i), targets ^ (1 << j));
      ++left[a];
    }
  }
  void run() {
    int copies = left[marker];
    --left[marker];
    value[0] = marker;
    search(full ^ 1, full ^ (1 << marker));
    cout << id << ' ' << visits;
    for (int z : {0, 1}) {
      if (n * rooted[z] % copies)
        throw runtime_error("Nonintegral rooted count");
      cout << ' ' << rooted[z] << ' ' << n * rooted[z] / copies << ' '
           << orbits[z] << ' ' << sparse[z];
    }
    cout << endl;
  }
};
int main(int argc, char **argv) {
  if (argc != 2 && argc != 3)
    return 2;
  ifstream data(argv[1]);
  ofstream boards;
  if (argc == 3)
    boards.open(argv[2]);
  if (!data || (argc == 3 && !boards))
    throw runtime_error("Cannot open files");
  int t, id = 0;
  while (data >> t) {
    Realizations solver{{}, {}, 0, id++, argc == 3 ? &boards : nullptr};
    int sum = 0, weight = 0;
    for (int a = 0; a < n; ++a) {
      if (!(data >> solver.left[a]) || solver.left[a] < 0 || solver.left[a] > n)
        throw runtime_error("Invalid histogram");
      sum += solver.left[a];
      weight += a * solver.left[a];
    }
    int depth, nodes;
    if (!(data >> solver.marker >> depth >> nodes) || solver.marker < 0 ||
        solver.marker >= n || solver.left[solver.marker] == 0 || sum != n ||
        weight % n)
      throw runtime_error("Invalid marker or population");
    solver.run();
  }
  if (argc == 3)
    boards.close();
  if (!data.eof() || (argc == 3 && !boards))
    return 1;
}
