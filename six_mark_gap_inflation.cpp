// Checked triple insertions into the two colored endpoint rows at 22 sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
constexpr int base = 22, enlarged = 28, half = base / 2, F = 6, G = 7;
using Row = std::array<int, base>;
using BigRow = std::array<int, enlarged>;
using Marks = std::array<int, 6>;

void require(bool test) {
  if (!test)
    throw std::runtime_error("invalid inflation certificate");
}
int mod(int a, int n) { return (a % n + n) % n; }
int complement(int c) { return c == F ? G : c == G ? F : c; }

template <std::size_t n> void turn(std::array<int, n> &row, int move) {
  const int first = std::abs(move) - 1;
  require(first >= 0 && first < int(n));
  const auto old = row;
  for (int j = 0; j < 4; ++j)
    row[(first + j) % n] = old[(first + ((j + (move > 0 ? 1 : 3)) % 4)) % n];
}

template <std::size_t n> std::array<int, n> colors(const Marks &marks) {
  std::array<int, n> row;
  row.fill(-1);
  for (int k = 0; k < 6; ++k) {
    require(marks[k] >= 0 && marks[k] < int(n) &&
            (!k || marks[k] > marks[k - 1]));
    row[marks[k]] = k;
  }
  int live = 0;
  for (int &c : row)
    if (c == -1)
      c = live++ < (int(n) - 6) / 2 ? F : G;
  return row;
}

struct Record {
  Marks marks;
  std::vector<int> source, target;
};
struct Ends {
  Row position{}, terminal{}, degree{}, signed_mark{};
  std::array<Row, base> meetings{};
  int displacement = 0;
  Row color_linear{};
  std::vector<std::pair<int, int>> middle;
  int color_base = 0;
};

Ends trace(const Record &rec, bool target) {
  Ends out;
  Row owners;
  const auto src = colors<base>(rec.marks);
  for (int i = 0; i < base; ++i)
    owners[(i + (target ? half : 0)) % base] = i;
  for (int g : (target ? rec.target : rec.source)) {
    const int start = std::abs(g) - 1, sgn = g > 0 ? 1 : -1;
    const int pivot = owners[(start + (g > 0 ? 0 : 3)) % base];
    std::array<int, 3> differs{};
    for (int j = 0; j < 3; ++j) {
      const int passive = owners[(start + j + (g > 0 ? 1 : 0)) % base];
      differs[j] = src[passive] != src[pivot];
      out.color_linear[passive] += differs[j];
      ++out.degree[pivot];
      ++out.degree[passive];
      ++out.meetings[pivot][passive];
      ++out.meetings[passive][pivot];
      if (pivot == rec.marks[0])
        out.signed_mark[passive] += sgn;
      if (passive == rec.marks[0])
        out.signed_mark[pivot] -= sgn;
    }
    const int active = differs[0] || differs[1] || differs[2];
    out.color_linear[pivot] += 3 * active;
    out.color_base += active;
    if (differs[0] && !differs[1] && differs[2])
      out.middle.emplace_back(pivot, owners[(start + (g > 0 ? 2 : 1)) % base]);
    turn(owners, g);
  }
  for (int j = 0; j < base; ++j) {
    out.position[owners[j]] = j;
    out.terminal[j] = target ? complement(src[owners[j]]) : src[owners[j]];
    out.displacement += out.signed_mark[j];
  }
  return out;
}

struct Cut {
  int index, owner, terminal, before;
};
Cut port(const Ends &end, int cut, int before) {
  const int owner = mod(cut - (before ? 0 : 1), base);
  return {cut, owner, (end.position[owner] + 1 - before) % base, before};
}

struct Choice {
  int side, linear, mutual, signed_sum;
};
std::vector<Choice> choices(const Ends &end, int cf, int cg, bool target) {
  std::vector<Choice> valid;
  const int fc = target ? G : F, gc = complement(fc);
  const bool same_initial = cf % base == cg % base, first_f = cf == cg;
  for (int bits = 0; bits < 4; ++bits) {
    const auto f = port(end, cf, bits & 1), g = port(end, cg, bits >> 1);
    if (same_initial && f.before != g.before && first_f != (!f.before))
      continue;
    auto touches = [&](const Cut &p, int c) {
      return end.terminal[p.terminal] == c ||
             end.terminal[mod(p.terminal - 1, base)] == c;
    };
    if (!touches(f, fc) || !touches(g, gc))
      continue;
    if (f.terminal == g.terminal) {
      const bool f_left = f.before != g.before ? !f.before : first_f;
      if (end.terminal[mod(f.terminal - 1, base)] != (f_left ? fc : gc) ||
          end.terminal[f.terminal] != (f_left ? gc : fc))
        continue;
    }
    valid.push_back({bits, end.degree[f.owner] + end.degree[g.owner],
                     end.meetings[f.owner][g.owner],
                     end.signed_mark[f.owner] + end.signed_mark[g.owner]});
  }
  return valid;
}

Marks insert_marks(const Marks &old, int cf, int cg) {
  Marks marks = old;
  for (int &z : marks)
    z += 3 * ((cf <= z) + (cg <= z));
  return marks;
}
unsigned mask_of(const Marks &m) {
  unsigned v = 0;
  for (int i : m)
    v |= 1U << i;
  return v;
}

struct Witness {
  int cost = 1000, record = -1, cf = 0, cg = 0, source = 0, target = 0;
  int linear = 0, mutual = 0;
  bool repeats = false;
};
using Table = std::map<unsigned, Witness>;

// Fix one owner in each live run. Enumerate supports only when a quick linear
// bound fails. On a given support the color-changing cost is affine whenever
// no chosen opposite-color owners meet.
bool affordable_supports(const std::vector<int> &anchors, const Row &src,
                         const Ends &u, const Ends &v) {
  const int count = static_cast<int>(anchors.size());
  for (unsigned subset = 1; subset < (1U << count); ++subset) {
    unsigned used = 0;
    int number[2] = {}, peak[2] = {}, sum = 0;
    for (int j = 0; j < count; ++j)
      if (subset & (1U << j)) {
        used |= 1U << anchors[j];
        ++number[src[anchors[j]] - F];
      }
    if (!number[0] || !number[1])
      continue;
    int fixed = u.color_base + v.color_base;
    Row rate{};
    for (int i : anchors)
      rate[i] = u.color_linear[i] + v.color_linear[i];
    for (const Ends *end : {&u, &v})
      for (auto [pivot, middle] : end->middle)
        if (used & (1U << middle)) {
          ++fixed;
          rate[pivot] += 3;
        }
    for (int i : anchors)
      if (used & (1U << i)) {
        int side = src[i] - F;
        peak[side] = std::max(peak[side], rate[i]);
        sum += rate[i];
      }
    const int k = std::max(number[0], number[1]);
    const int worst =
        fixed + sum + (k - number[0]) * peak[0] + (k - number[1]) * peak[1];
    if (peak[0] + peak[1] > 7 || worst > 21 + 7 * k)
      return false;
  }
  return true;
}

struct Growth {
  bool literal = false, colored = false;
  std::vector<int> owners;
};
void try_anchors(const std::vector<std::vector<int>> &runs,
                 std::vector<int> &anchors, const Row &src, const Ends &u,
                 const Ends &v, Growth &result) {
  if (result.literal)
    return;
  if (anchors.size() < runs.size()) {
    for (int i : runs[anchors.size()]) {
      bool forbidden = false;
      for (int j : anchors)
        if (src[i] != src[j] && u.meetings[i][j] + v.meetings[i][j])
          forbidden = true;
      if (forbidden)
        continue;
      anchors.push_back(i);
      try_anchors(runs, anchors, src, u, v, result);
      anchors.pop_back();
    }
    return;
  }
  int peak[2] = {};
  bool any_meeting = false;
  for (int i : anchors) {
    const int side = src[i] - F;
    peak[side] = std::max(peak[side], u.degree[i] + v.degree[i]);
    for (int j : anchors)
      if (u.meetings[i][j] + v.meetings[i][j])
        any_meeting = true;
  }
  if (!any_meeting && peak[0] + peak[1] <= 7)
    result = {true, true, anchors};
  else if (!result.colored && affordable_supports(anchors, src, u, v))
    result = {false, true, anchors};
}

Growth whole_runs(const Row &src, const Ends &u, const Ends &v) {
  const int displacement = u.displacement - v.displacement - half;
  require(displacement % base == 0);
  for (int i = 0; i < base; ++i)
    if (src[i] == F)
      for (int j = 0; j < base; ++j)
        if (src[j] == G)
          require(u.signed_mark[i] + u.signed_mark[j] - v.signed_mark[i] -
                      v.signed_mark[j] ==
                  1 + 2 * displacement / base);
  std::vector<std::vector<int>> runs;
  for (int i = 0; i < base; ++i)
    if (src[i] >= F) {
      if (i == 0 || src[i] != src[i - 1])
        runs.emplace_back();
      runs.back().push_back(i);
    }
  std::vector<int> anchors;
  Growth result;
  try_anchors(runs, anchors, src, u, v, result);
  return result;
}

Growth collect(const Record &rec, int id, Table &table) {
  const auto src = colors<base>(rec.marks);
  const auto u = trace(rec, false), v = trace(rec, true);
  require(u.terminal == v.terminal);
  const int diff = u.displacement - v.displacement - half;
  require(diff % base == 0);
  const int winding = diff / base;
  int first_g = 0, after_f = base;
  while (src[first_g] != G)
    ++first_g;
  while (src[after_f - 1] != F)
    --after_f;
  const int old_cost = int(rec.source.size() + rec.target.size());
  for (int f = 0; f <= first_g; ++f)
    for (int g = std::max(f, after_f); g <= base; ++g) {
      const auto a = choices(u, f, g, false), b = choices(v, f, g, true);
      if (a.empty() || b.empty())
        continue;
      const unsigned mask = mask_of(insert_marks(rec.marks, f, g));
      for (auto left : a)
        for (auto right : b) {
          const int coefficient = left.signed_sum - right.signed_sum - 1;
          if (mod(diff + 3 * coefficient, enlarged) != 0)
            continue;
          const int linear = left.linear + right.linear,
                    mutual = left.mutual + right.mutual;
          const int cost = old_cost + linear + 3 * mutual;
          const bool repeats =
              coefficient == 2 * winding && mutual == 0 && linear <= 7;
          auto &current = table[mask];
          if (cost < current.cost ||
              (cost == current.cost && repeats && !current.repeats))
            current = {cost,       id,     f,      g,      left.side,
                       right.side, linear, mutual, repeats};
        }
    }
  return whole_runs(src, u, v);
}

BigRow physical(const Record &rec, const Witness &w, bool target,
                const BigRow &input, int &effective) {
  BigRow row = input;
  Row widths, prefix{}, start{}, owners{};
  widths.fill(1);
  const int bits = target ? w.target : w.source;
  for (auto spec : {std::pair<int, int>{w.cf, bits & 1}, {w.cg, bits >> 1}}) {
    const int owner = mod(spec.first - (spec.second ? 0 : 1), base);
    widths[owner] += 3;
    prefix[owner] += 3 * spec.second;
  }
  for (int i = 0; i < base; ++i) {
    start[i] = mod(i + 3 * ((w.cf <= i) + (w.cg <= i)) +
                       (target ? enlarged / 2 : 0) - prefix[i],
                   enlarged);
    owners[(i + (target ? half : 0)) % base] = i;
  }
  int count = 0;
  // A repeated colored row permits deletion of the entire intervening loop.
  std::vector<BigRow> visited{row};
  auto emit = [&](int move) {
    turn(row, move);
    ++count;
    const auto previous = std::find(visited.begin(), visited.end(), row);
    if (previous == visited.end())
      visited.push_back(row);
    else
      visited.erase(previous + 1, visited.end());
  };
  for (int mv : (target ? rec.target : rec.source)) {
    const int s = std::abs(mv) - 1;
    int tok[4];
    for (int j = 0; j < 4; ++j)
      tok[j] = owners[(s + j) % base];
    const int origin = start[tok[0]];
    int span = 0;
    for (int t : tok) {
      require(start[t] == (origin + span) % enlarged);
      span += widths[t];
    }
    const int pivot = widths[tok[mv > 0 ? 0 : 3]], passive = span - pivot;
    require(passive % 3 == 0);
    if (mv < 0) {
      for (int i = passive - 3; i >= 0; i -= 3)
        for (int j = 0; j < pivot; ++j) {
          emit(-1 - (origin + i + j) % enlarged);
        }
    } else {
      for (int i = 0; i < passive; i += 3)
        for (int j = pivot - 1; j >= 0; --j) {
          emit(1 + (origin + i + j) % enlarged);
        }
    }
    for (int j = 0; j < 4; ++j) {
      int travel = (j == (mv > 0 ? 0 : 3)) ? passive : -pivot;
      start[tok[j]] =
          mod(start[tok[j]] + (mv > 0 ? travel : -travel), enlarged);
    }
    turn(owners, mv);
  }
  const auto end = trace(rec, target);
  const auto f = port(end, w.cf, bits & 1), g = port(end, w.cg, bits >> 1);
  const int original = int((target ? rec.target : rec.source).size());
  require(count == original + end.degree[f.owner] + end.degree[g.owner] +
                       3 * end.meetings[f.owner][g.owner]);
  effective = static_cast<int>(visited.size()) - 1;
  return row;
}

int replay(const Record &rec, const Witness &w) {
  const auto start = colors<enlarged>(insert_marks(rec.marks, w.cf, w.cg));
  BigRow target{};
  for (int i = 0; i < enlarged; ++i)
    target[(i + enlarged / 2) % enlarged] = complement(start[i]);
  int us, vs;
  const auto last = physical(rec, w, false, start, us);
  require(last == physical(rec, w, true, target, vs));
  for (int c : {F, G}) {
    int entries = 0;
    for (int i = 0; i < enlarged; ++i)
      entries += last[i] == c && last[(i + enlarged - 1) % enlarged] != c;
    require(entries == 1);
  }
  return us + vs;
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 4)
    return 2;
  std::ifstream in(argv[1]);
  std::ofstream out(argv[2]);
  std::ofstream growth_output(argv[3]);
  require(bool(in) && bool(out) && bool(growth_output));
  std::vector<Record> records;
  Table table;
  int index, literal = 0, colored = 0;
  while (in >> index) {
    require(index == int(records.size()));
    Record r;
    for (int &m : r.marks)
      require(bool(in >> m));
    for (auto *seq : {&r.source, &r.target}) {
      int n;
      require(bool(in >> n) && n >= 0 && n <= 21);
      seq->resize(n);
      for (int &mv : *seq)
        require(bool(in >> mv) && std::abs(mv) >= 1 && std::abs(mv) <= base);
    }
    const auto growth = collect(r, index, table);
    if (growth.colored) {
      growth_output << index << ' ' << growth.literal;
      for (int z : r.marks)
        growth_output << ' ' << z;
      for (int owner : growth.owners)
        growth_output << ' ' << owner;
      growth_output << '\n';
    }
    literal += growth.literal;
    colored += growth.colored;
    records.push_back(r);
  }
  for (const auto &[mask, w] : table) {
    const auto &r = records.at(w.record);
    require(mask_of(insert_marks(r.marks, w.cf, w.cg)) == mask);
    const int cost = replay(r, w);
    out << mask << ' ' << w.cost << ' ' << w.record << ' ' << w.cf << ' '
        << w.cg << ' ' << w.source << ' ' << w.target << ' ' << w.linear << ' '
        << w.mutual << ' ' << w.repeats << ' ' << cost << '\n';
  }
  std::cout << "All-run families, literal " << literal << ", colored "
            << colored << ".\n";
  std::cout << records.size() << " base records, " << table.size()
            << " distinct expanded placements replayed.\n";
}
