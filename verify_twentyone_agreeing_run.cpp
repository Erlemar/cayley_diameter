// Every prescribed arrow is in physical site coordinates on the 21-site circle.
// Build with the authenticated nine-window search, its price tables and the
// signed graph.
#include <memory>
#define WRAPPED4_NINE_LIBRARY
#include "signed-hall-nine.cpp"

namespace {
using Placement = std::array<int, n>;
#include "twentyone_partial_window_marks.hpp"

struct AgreeingRun {
  std::unique_ptr<PartialMarks> partial_marks;
  int cap;
  Physical price;
  std::vector<int> index = std::vector<int>(N, -1);
  std::vector<Node> graph;
  Placement pos{}, labels{};
  std::array<int, n> agreements{};
  std::vector<short> travel_min, travel_max;
  int shard = -1;
  std::array<std::uint64_t, 15> visits{};
  std::uint64_t terminals = 0, open = 0, masks = 0, trials = 0;

  AgreeingRun(int budget, const char *file) : cap(budget), price(budget, ".") {
    std::ifstream input(file);
    int m, reflection, step;
    while (input >> m >> reflection >> step) {
      if (m <= 0 || m >= N || pc(m) != 10 || index[m] >= 0)
        throw std::runtime_error("Invalid signed mask");
      Node row;
      row.next = step;
      for (int &ends : row.ends)
        if (!(input >> ends))
          throw std::runtime_error("Missing endpoint data");
      index[m] = int(graph.size());
      graph.push_back(row);
    }
    if (!input.eof() || graph.empty())
      throw std::runtime_error("Invalid graph file");
  }

  // True means that this mask and the currently assigned arrows may still
  // escape.
  bool possible(int m, int origin, const Placement &placement) const {
    if (index[m] < 0)
      return false;
    const Node &row = graph[index[m]];
    auto relative = [&](int rank) {
      int site = placement[norm(origin + rank)];
      return site < 0 ? -1 : norm(site - origin);
    };
    int first = relative(0), last = relative(9), before = relative(-1),
        after = relative(10);
    if (partial_marks && !partial_marks->permits(m,first,last,after,before))
      return false;
    if (first >= 0 && last >= 0 &&
        (!(m & bit(first)) ||
         !(row.ends[pc(m & (bit(first) - 1))] & bit(last))))
      return false;
    if (before >= 0 && !(row.next & bit(before)))
      return false;
    if (after >= 0 &&
        ((m & bit(after)) || index[left(full ^ m ^ bit(after), 10)] < 0))
      return false;
    if (!price.neighbors.possible(m, placement, origin))
      return false;
    if (first >= 0 && last >= 0 && before >= 0 && after >= 0 &&
        !price.four(m, first, last, after, before))
      return false;
    if (last >= 0 && !price.nine.possible(m ^ bit(last), placement, origin))
      return false;
    if (first >= 0 && !price.nine.possible(right(m ^ bit(first), 1), placement,
                                           norm(origin + 1)))
      return false;
    return price.prefix(m, placement, origin);
  }

  int initialize(int length, int offset) {
    pos.fill(-1);
    labels.fill(-1);
    int sites = 0;
    for (int i = 0; i < length; i++) {
      int site = norm(i + offset);
      pos[i] = site;
      labels[site] = i;
      sites |= bit(site);
    }
    return sites;
  }

  bool short_guard(int m, int free, int depth) {
    ++trials;
    if (!possible(m, 0, pos))
      return true;
    constexpr std::array<int, 3> ranks{9, 20, 10};
    if (depth == int(ranks.size()))
      return false;
    int rank = ranks[depth];
    for (int sites = free & (rank < 10 ? m : full ^ m); sites;) {
      int site = next(sites);
      pos[rank] = site;
      bool closed = short_guard(m, free ^ bit(site), depth + 1);
      pos[rank] = -1;
      if (!closed)
        return false;
    }
    return true;
  }

  bool five(int offset) {
    int fixed = initialize(5, offset);
    masks = trials = 0;
    for (int m = 0; m < N; m++)
      if (pc(m) == 10 && (m & fixed) == fixed) {
        ++masks;
        if (!short_guard(m, full ^ fixed, 0))
          return false;
      }
    std::cout << "Five " << cap << ' ' << offset << " masks " << masks
              << " trials " << trials << std::endl;
    return masks == 4368;
  }

  // Bit o survives exactly when all sites o through o+9 are assigned.
  static int complete_windows(int assigned) {
    int two = assigned & right(assigned, 1);
    int four = two & right(two, 2);
    int eight = four & right(four, 4);
    return eight & right(two, 8);
  }

  bool passes(const Placement &placement, int assigned) const {
    for (int origins = complete_windows(assigned); origins;) {
      int o = next(origins), mask = 0;
      for (int j = 0; j < 10; j++)
        mask |= bit(norm(placement[norm(o + j)] - o));
      if (!possible(mask, o, placement))
        return false;
    }
    return true;
  }

  static int next_rank(int depth) {
    return depth % 2 ? 7 + depth / 2 : norm(-1 - depth / 2);
  }

  static int distance(int i, int j) {
    int d = std::abs(i - j);
    return std::min(d, n - d);
  }

  void travel_bounds(int free) {
    if (travel_min[free] >= 0)
      return;
    if (!free) {
      travel_min[0] = travel_max[0] = 0;
      return;
    }
    int rank = next_rank(14 - pc(free)), lo = n * n, hi = 0;
    for (int sites = free; sites;) {
      int site = next(sites), child = free ^ bit(site);
      travel_bounds(child);
      lo = std::min(lo, distance(rank, site) + travel_min[child]);
      hi = std::max(hi, distance(rank, site) + travel_max[child]);
    }
    travel_min[free] = lo;
    travel_max[free] = hi;
  }

  bool common_interval(int rank, int direction) const {
    int mask = 0;
    for (int j = 0; j < 13; ++j) {
      int site = pos[norm(rank + j * direction)];
      if (site < 0)
        break;
      mask |= bit(site);
      if (j >= 7 && pc(mask & ~left(mask, 1)) == 1)
        return true;
    }
    return false;
  }

  void descend(int depth, int assigned, int used, int joins, int travel) {
    ++visits[depth];
    int free = full ^ used;
    if (shard >= 0 && (joins >= 10 || travel + travel_min[free] >= 184 ||
                       travel + travel_max[free] <= 123))
      return;
    if (!passes(pos, assigned) || !passes(labels, used))
      return;
    if (depth == 14) {
      int sign = 0, seen = 0;
      for (int v : labels) {
        sign ^= pc(seen >> (v + 1)) & 1;
        seen |= bit(v);
      }
      if (sign == cap % 2) {
        ++terminals;
        if (!covered_sharp_board(labels.data(), cap)) {
          ++open;
          std::cout << "Open";
          for (int x : labels)
            std::cout << ' ' << x;
          std::cout << std::endl;
        }
      }
      return;
    }
    int rank = next_rank(depth), branch = 0;
    for (int sites = free; sites;) {
      int site = next(sites);
      if (shard >= 0 && !depth && branch++ % 7 != shard)
        continue;
      pos[rank] = site;
      labels[site] = rank;
      if (shard < 0) {
        descend(depth + 1, assigned | bit(rank), used | bit(site), 0, 0);
      } else {
        int delta = norm(site - rank);
        int added = (pos[norm(rank - 1)] == norm(site - 1)) +
                    (pos[norm(rank + 1)] == norm(site + 1));
        ++agreements[delta];
        if (agreements[delta] < 12 && !common_interval(rank, depth % 2 ? -1 : 1))
          descend(depth + 1, assigned | bit(rank), used | bit(site),
                  joins + added, travel + distance(rank, site));
        --agreements[delta];
      }
      labels[site] = pos[rank] = -1;
    }
  }

  bool seven(int offset) {
    visits.fill(0);
    terminals = open = 0;
    int sites = initialize(7, offset);
    if (shard >= 0) {
      agreements.fill(0);
      agreements[offset] = 7;
      travel_min.assign(N, -1);
      travel_max.assign(N, -1);
      travel_bounds(full ^ sites);
    }
    descend(0, (1 << 7) - 1, sites, 6, 7 * distance(0, offset));
    std::cout << "Seven " << cap << ' ' << offset << " visits";
    for (auto v : visits)
      std::cout << ' ' << v;
    std::cout << " terminals " << terminals << " open " << open << std::endl;
    return open == 0;
  }
};
} // namespace

#ifndef WRAPPED4_AGREEING_LIBRARY
int main(int argc, char **argv) {
  if (argc != 6 && argc != 7)
    return 2;
  int cap = std::stoi(argv[1]), length = std::stoi(argv[3]),
      start = std::stoi(argv[4]), stop = std::stoi(argv[5]);
  if ((cap != 37 && cap != 38) || (length != 5 && length != 7) || start < 0 ||
      start >= stop || stop > 11)
    return 2;
  AgreeingRun search(cap, argv[2]);
  if (argc == 7) {
    search.shard = std::stoi(argv[6]);
    if (cap != 37 || length != 7 || start != 10 || stop != 11 ||
        search.shard < 0 || search.shard >= 7)
      return 2;
  }
  for (int d = start; d < stop; d++)
    if (!(length == 5 ? search.five(d) : search.seven(d)))
      return 1;
}
#endif
