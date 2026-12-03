// Condition neighboring ten-rank masks on the sites of h prescribed consecutive ranks.
#define WRAPPED4_AGREEING_LIBRARY
#include "verify_twentyone_agreeing_run.cpp"

namespace {
struct AnchoredWindows : AgreeingRun {
  using AgreeingRun::AgreeingRun;
  std::vector<int> order;
  int width = 0;
  bool use_short_runs = false;
  int required_joins = 0;
  bool use_inverse_prefix = false;
  bool use_travel = false;
  std::uint64_t nodes = 0;
  std::array<std::vector<std::uint16_t>, n> inverse_prefix;
  std::array<std::array<int, n>, n+1> codes{};
  std::array<int, n> intersection{};
  struct TravelRange {short low=0,high=0;};
  std::array<std::vector<TravelRange>,2> remaining_travel;

  void build_travel() {
    for (int side=0;side<2;++side) {
      std::vector<int> ranks;
      for (int r:order) if ((r>=10)==side) ranks.push_back(r);
      auto &bounds=remaining_travel[side];
      bounds.assign(N,{});
      for (int mask=1;mask<N;++mask) {
        int size=pc(mask);
        if (size>int(ranks.size())) continue;
        int rank=ranks[ranks.size()-size],low=1000,high=0;
        for (int bits=mask;bits;) {
          int x=next(bits);
          const auto &child=bounds[mask^bit(x)];
          int d=distance(rank,x);
          low=std::min(low,d+child.low);
          high=std::max(high,d+child.high);
        }
        bounds[mask]={short(low),short(high)};
      }
    }
  }

  void build_inverse_prefix() {
    // A site interval has ten labels. Its intersection with the first ten
    // ranks equals the intersection of its sites with the forward root.
    int base = 1 << order.size(), fixed_ranks = bit(width)-1;
    std::vector<int> encode(N);
    std::array<int, n> digit{};
    for (unsigned i = 0; i < order.size(); ++i)
      digit[order[i]] = bit(order.size()-1-i);
    for (int m=1;m<N;++m)
      encode[m] = encode[m&(m-1)] | digit[__builtin_ctz(unsigned(m))];
    for (int o = 0; o < n; ++o) {
      int fixed_inside = 0;
      for (int r=0;r<width;++r)
        if (norm(pos[r]-o)<10) fixed_inside |= bit(r);
      auto &row = inverse_prefix[o];
      row.assign(2*base, 0);
      for (int m=0;m<N;++m) {
        if (index[m]<0 || !graph[index[m]].next) continue;
        int ranks = left(m,o);
        if ((ranks & fixed_ranks) == fixed_inside && possible(m,o,labels))
          row[base+encode[ranks]] |= bit(pc(ranks & 1023));
      }
      for (int i=base-1;i>0;--i)
        row[i] = row[2*i] | row[2*i+1];
    }
    codes[0].fill(1);
  }

  bool inverse_step(int depth, int site) {
    for (int o=0;o<n;++o) {
      int code = 2*codes[depth][o] + (norm(site-o)<10);
      if (!(inverse_prefix[o][code] & intersection[o])) return false;
      codes[depth+1][o] = code;
    }
    return true;
  }

  bool windows(int root) const {
    if (!possible(root, 0, pos))
      return false;
    for (int direction : {-1, 1}) {
      int mask = root;
      for (int step = 1; step <= 10; ++step) {
        int origin = norm(direction * step);
        int old = pos[norm(origin + (direction == 1 ? -1 : 10))];
        int added = pos[norm(origin + (direction == 1 ? 9 : 0))];
        if (old < 0 || added < 0)
          break;
        if (!(mask & bit(old)) || (mask & bit(added)))
          return false;
        mask ^= bit(old) | bit(added);
        if (!possible(right(mask, origin), origin, pos))
          return false;
      }
    }
    return true;
  }

  // The two exclusion ranges here use only (669).
  bool known_run(int rank) const {
    if (use_short_runs) {
      // The separate, earlier (671) searches prove this entire table.
      static constexpr int proved[2][11] = {{3, 3, 3, 3, 3, 4, 4, 5, 6, 7, 7},
                                            {3, 3, 3, 3, 3, 3, 4, 4, 5, 6, 7}};
      int need = proved[cap - 37][distance(rank, pos[rank])];
      if (use_travel && distance(rank,pos[rank])<=5) need=3; // (684).
      if (use_travel && cap==38) need=std::min(need,6);
      if (required_joins == 10)
        need = std::min(need, 6); // (664) on the required completions.
      int length = 1;
      for (int direction : {-1, 1}) {
        for (int j = 1; j < need; ++j) {
          if (pos[norm(rank + direction * j)] != norm(pos[rank] + direction * j))
            break;
          if (++length >= need)
            return true;
        }
      }
      return false;
    }
    int length = 1;
    for (int direction : {-1, 1}) {
      for (int j = 1; j < 7; ++j) {
        if (pos[norm(rank + direction * j)] != norm(pos[rank] + direction * j))
          break;
        if (++length == 7)
          return true;
      }
    }
    return length >= 5 && distance(rank, pos[rank]) <= 5;
  }

  // Intact rank joins inject into intact site joins in every completion.
  bool enough_joins(int root, int used, int depth) const {
    std::array<int, n> domain{}, rows{}, names{}, owner{};
    int available = full ^ used, total = 0, sites = 0;
    for (int i = 0; i < n; ++i)
      domain[i] = pos[i] >= 0 ? bit(pos[i]) : (available & (i < 10 ? root : full ^ root));
    for (int i = 0; i < n; ++i) {
      rows[i] = domain[i] & right(domain[norm(i + 1)], 1);
      if (rows[i]) {
        names[total++] = i;
        sites |= rows[i];
      }
    }
    if (total < required_joins || pc(sites) < required_joins)
      return false;
    if (depth < 3)
      return true;
    std::sort(names.begin(), names.begin() + total,
              [&](int a, int b) { return pc(rows[a]) < pc(rows[b]); });
    owner.fill(-1);
    auto add = [&](auto &&self, int rank, int &seen) -> bool {
      for (int bits = rows[rank] & ~seen; bits;) {
        int site = next(bits);
        if (seen & bit(site))
          continue;
        seen |= bit(site);
        if (owner[site] < 0 || self(self, owner[site], seen)) {
          owner[site] = rank;
          return true;
        }
      }
      return false;
    };
    int count = 0;
    for (int i = 0; i < total; ++i) {
      int visited = 0;
      count += add(add, names[i], visited);
      if (count >= required_joins)
        return true;
      if (count + total - 1 - i < required_joins)
        return false;
    }
    return false;
  }
  void search(int root, int depth, int used, int joins, int travel) {
    ++nodes;
    if (use_travel) {
      const auto &red=remaining_travel[0][root&~used], &blue=remaining_travel[1][full&~(root|used)];
      if (travel+red.low+blue.low>(cap==37?183:179) ||
          travel+red.high+blue.high<(cap==37?124:135)) return;
    }
    if (joins >= (required_joins ? required_joins+1 : (width >= 6 ? 10 : 11)) ||
        (required_joins && !enough_joins(root, used, depth)) || !windows(root) ||
        !passes(labels, used))
      return;
    if (depth == int(order.size())) {
      int sign = 0, seen = 0;
      for (int v : labels) {
        sign ^= pc(seen >> (v + 1)) & 1;
        seen |= bit(v);
      }
      if (sign == cap % 2 && (!required_joins || joins == required_joins)) {
        ++terminals;
        if (!covered_sharp_board(labels.data(), cap)) {
          std::cerr<<"Unpriced board";
          for (int v:labels) std::cerr<<' '<<v;
          std::cerr<<std::endl;
          throw std::runtime_error("Unpriced signed terminal");
        }
      }
      return;
    }
    int rank = order[depth];
    int permitted = rank < 10 ? root : full ^ root;
    for (int sites = (full ^ used) & permitted; sites;) {
      int site = next(sites);
      pos[rank] = site;
      labels[site] = rank;
      int added = (pos[norm(rank - 1)] == norm(site - 1)) + (pos[norm(rank + 1)] == norm(site + 1));
      if (!known_run(rank) && (!use_inverse_prefix || inverse_step(depth,site)))
        search(root, depth + 1, used | bit(site), joins + added, travel + distance(rank,site));
      pos[rank] = labels[site] = -1;
    }
  }

  void certify(int length, int offset) {
    int fixed = initialize(length, offset);
    width = length;
    nodes = terminals = masks = 0;
    order.clear();
    for (int rank : {9, 20, 10, 8, 19, 11, 7, 18, 12, 6, 17, 13, 5, 16, 14, 4, 15, 3, 2, 1, 0})
      if (rank >= width)
        order.push_back(rank);
    if (use_inverse_prefix) build_inverse_prefix();
    if (use_travel) build_travel();
    for (int mask = 0; mask < N; ++mask)
      if (pc(mask) == 10 && (mask & fixed) == fixed) {
        ++masks;
        if (use_inverse_prefix) {
          bool available = true;
          for (int o=0;o<n;++o) {
            intersection[o]=bit(pc(mask & left(1023,o)));
            available &= (inverse_prefix[o][1] & intersection[o]) != 0;
          }
          if (!available) continue;
        }
        search(mask, 0, fixed, width - 1, width*distance(0,offset));
      }
    std::cout << "Anchor " << cap << ' ' << width << ' ' << offset << " masks " << masks
              << " nodes " << nodes << " terminals " << terminals << std::endl;
  }
};
} // namespace

int main(int argc, char **argv) {
  if (argc < 5)
    return 2;
  int budget = std::stoi(argv[1]), width = std::stoi(argv[3]);
  if ((budget != 37 && budget != 38) || width < 2 || width > 6)
    return 2;
  AnchoredWindows search(budget, argv[2]);
  int first = 4;
  if (std::string(argv[4]) == "--known-runs" || std::string(argv[4]) == "--eleven-joins" ||
      std::string(argv[4]) == "--twelve-joins" ||
      std::string(argv[4]) == "--twelve-tight" ||
      std::string(argv[4]) == "--inverse-windows") {
    search.use_short_runs = true;
    if (std::string(argv[4]) == "--eleven-joins") search.required_joins = 10;
    search.use_travel = std::string(argv[4]) == "--twelve-tight";
    if (std::string(argv[4]) == "--twelve-joins" || search.use_travel) search.required_joins = 9;
    search.use_inverse_prefix = std::string(argv[4]) == "--inverse-windows" || search.use_travel;
    ++first;
  }
  if (first == argc)
    return 2;
  for (int i = first; i < argc; ++i) {
    int offset = std::stoi(argv[i]);
    if (offset < 0 || offset > 10)
      return 2;
    search.certify(width, offset);
  }
}
