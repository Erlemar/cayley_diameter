// Verify the finite outer offsets for small relative defects, or for six changed sites.
// The "five" mode takes the first and last support sizes, then a literal bank or "-" for stdin.
#include "wrapped4_batch_cost.hpp"
#include <array>
#include <fstream>
#include <map>
#include <sstream>

namespace {
constexpr int max_marks = 10, max_size = 40;
using Marks = std::array<int, max_marks>;
using Sites = std::array<int, max_size>;

int cap(int n) { return (n*n/4 + 4)/3; }
int parity_lower(int distance) { return distance/3 + distance%3; }
int intrinsic_defect(const Marks& order, int size) {
    int q = 0;
    for (int j = 0; j < size; ++j) {
        q += std::abs(order[j] - j);
        for (int i = 0; i < j; ++i) q -= order[i] > order[j];
    }
    return q;
}
int ordered_allowance(int width) {
    constexpr int values[] = {0,14,14,14,14,14,14,16,26,28,28,28,28,30,32,38,40,
                              42,42,42,44,46,50,52,54,56,56,58,60,62,64,66,68,70,70};
    return width < 35 ? values[width] : ordered_allowance(width-9) + 16;
}
int band_budget(int width) {
    const int batches = (width + 6)/7;
    return 14*batches + 2*std::max(0, width - 6*batches);
}
int central_size(int n, int b) {
    const int adjustment[] = {0, 1, -1};
    return 2*b + adjustment[(n - 2*b)%3];
}
using Key = std::tuple<int, int, std::string>;

std::map<Key, bool> read_words(const char* file) {
    std::ifstream input;
    const bool pipe = std::string(file) == "-";
    if (!pipe) input.open(file);
    std::istream& stream = pipe ? std::cin : static_cast<std::istream&>(input);
    if (!stream) throw std::runtime_error("Could not open literal certificates");
    std::map<Key, bool> words;
    std::string line;
    while (std::getline(stream, line)) {
        std::istringstream in(line);
        int n, b;
        std::string permutation;
        if (!(in >> n >> b >> permutation) || n < 20 || n > 36 ||
                int(permutation.size()) != n || b < 0 || b > n/2)
            throw std::runtime_error("Invalid literal certificate");
        Order physical(n);
        for (int i = 0; i < n; ++i) {
            const char ch = permutation[i];
            const int v = ch >= 'a' ? ch - 'a' + 10 : ch - '0';
            if (v < 0 || v >= n) throw std::runtime_error("Invalid image");
            physical[i] = (v + b)%n;
        }
        int length = 0, move;
        while (in >> move) {
            if (!move || std::abs(move) > n) throw std::runtime_error("Invalid move");
            const int pos = std::abs(move) - 1;
            std::array<int, 4> window;
            for (int i = 0; i < 4; ++i) window[i] = physical[(pos+i)%n];
            for (int i = 0; i < 4; ++i) physical[(pos+i)%n] = window[(i+(move>0?1:3))%4];
            ++length;
        }
        if (!in.eof() || length > cap(n)) throw std::runtime_error("Invalid word length or letter");
        for (int i = 0; i < n; ++i)
            if (physical[i] != i) throw std::runtime_error("Wrong literal endpoint");
        if (!words.emplace(Key{n,b,permutation}, false).second)
            throw std::runtime_error("Duplicate literal certificate");
    }
    return words;
}

struct Check {
    const wrapped4_batch::LocalCosts local;
    std::map<Key,bool> words;
    const bool six_sites;
    const bool fifth;
    const int first_marks, last_marks;
    int n = 0, m = 0, defect = 0;
    Marks ordinal{}, gaps{}, residue{}, site{};
    std::vector<int> symmetries, reducing_gaps;
    std::array<long long, 5> counts{};
    Check(const char* file, bool six, bool five, int first, int last)
        : words(six ? std::map<Key,bool>{} : read_words(file)), six_sites(six),
          fifth(five), first_marks(first), last_marks(last) {}

    int limit(int b) const {
        const int parity = b*(n-b) - defect;
        return cap(n) - ((cap(n) - parity) & 1);
    }
    bool allowance_fits(int b, int tail) const {
        const int allowance = fifth ? ordered_allowance(b) + ordered_allowance(n-b)
                                    : band_budget(b) + band_budget(n-b);
        const int total = b*(n-b) - defect + 2*tail + allowance;
        return total < 3*(limit(b) + 2);
    }
    int best_tail(int b) const {
        if (b >= m) return 0;
        int best = n*m;
        for (int seam = 0; seam < m; ++seam) {
            Marks positive{};
            for (int j = 0; j < m; ++j) {
                const int from = (site[j] - site[seam] + n)%n;
                const int to = (site[ordinal[j]] - site[seam] + n)%n;
                positive[j] = std::max(0, to - from);
            }
            std::sort(positive.begin(), positive.begin()+m, std::greater<int>());
            best = std::min(best, std::accumulate(positive.begin()+b, positive.begin()+m, 0));
        }
        return best;
    }

    bool shorten(Marks& t, int moved, int b, int spent, const int chord[][max_marks]) const {
        const int budget = limit(b) - spent, area = b*(n-b);
        if (budget < 0) return false;
        if (!moved) return parity_lower(area) + 2*(b == 1 && (n-1)%3 != 0) <= budget;
        if (moved == 2 && b >= 3) return parity_lower(area-1) <= budget;
        if (moved == 3 && b >= 5) return parity_lower(area-2) <= budget;
        if ((moved == 4 && b >= 6) || (moved == 5 && b >= 7)) {
            const int upper = (area+4)/3;
            if (upper - ((upper-budget)&1) <= budget) return true;
        }
        for (int i = 0; i < m; ++i) {
            const int j = t[i];
            if (j == i) continue;
            const bool paired = t[j] == i;
            if (paired && i > j) continue;
            std::swap(t[i], t[j]);
            const bool ok = shorten(t, moved-1-paired, b, spent+chord[i][j], chord);
            std::swap(t[i], t[j]);
            if (ok) return true;
        }
        return false;
    }

    bool batching(const Sites& sigma, int seam, int b, bool last_ties) const {
        Sites relative{}, inverse{}, order{}, displacement{}, left{}, right{};
        std::array<bool, max_size> selected{};
        int positives = 0;
        for (int i = 0; i < n; ++i) {
            relative[i] = (sigma[(i+seam)%n] - seam + n)%n;
            inverse[relative[i]] = i;
            displacement[i] = relative[i] - i;
            positives += std::max(0, displacement[i]);
            order[i] = i;
        }
        std::sort(order.begin(), order.begin()+n, [&](int i, int j) {
            if (displacement[i] != displacement[j]) return displacement[i] > displacement[j];
            return last_ties ? i > j : i < j;
        });
        int selected_sum = 0;
        for (int j = 0; j < b; ++j) {
            selected[order[j]] = true;
            selected_sum += displacement[order[j]];
        }
        const int adjacent = b*(n-b) - defect + 2*(positives-selected_sum);
        const int first_failure = 3*(limit(b)+2);
        if (adjacent >= first_failure) return false;
        int l = 0, r = 0;
        for (int i = 0; i < n; ++i) {
            if (selected[inverse[i]]) left[l++] = inverse[i];
            if (!selected[i]) right[r++] = relative[i];
        }
        const int front = adjacent + local.gather_excess(left.data(), l);
        return front < first_failure && front+local.gather_excess(right.data(), r) < first_failure;
    }

    int central_threshold() const { return fifth && m == 10 ? 19 : 13; }

    int lower_layer_cap(int b) const {
        const int area = b*(n-b), profile = (area+4)/3;
        return profile - ((profile-area)&1);
    }

    bool canonical_allowance_fits(int b) const {
        Marks displacements{};
        int sum = 0;
        for (int i = 0; i < m; ++i) {
            displacements[i] = (site[ordinal[i]]-site[i]+n)%n;
            sum += displacements[i];
        }
        std::sort(displacements.begin(),displacements.begin()+m,std::greater<int>());
        for (int i = 0; i < sum/n; ++i) displacements[i] -= n;
        std::sort(displacements.begin(),displacements.begin()+m,std::greater<int>());
        int adjacent = b*(n-b)-defect, maximum = 0, fixed = n-m, cursor = 0;
        for (int i = 0; i < n; ++i) {
            int v = 0;
            if (cursor < m && (!fixed || displacements[cursor] > 0))
                v = displacements[cursor++];
            else
                --fixed;
            adjacent += std::abs(v) - (i<b ? 2*v : 0);
            maximum = std::max(maximum, b+v-(i<b ? n : 0));
        }
        return adjacent + ordered_allowance(maximum) + ordered_allowance(n-maximum-1) < 3*(limit(b)+2);
    }

    int certify(int b) {
        if (n - *std::max_element(gaps.begin(), gaps.begin()+m) <= 12) return 0;
        int chord[max_marks][max_marks]{};
        for (int i = 0; i < m; ++i) for (int j = i+1; j < m; ++j) {
            const int width = site[j]-site[i], d = std::min(width,n-width);
            chord[i][j] = chord[j][i] = 5+2*((d-1)/3);
        }
        if (fifth && b >= 5) {
            for (int i : reducing_gaps)
                if (lower_layer_cap(b)+chord[i][(i+1)%m] <= cap(n)) return 1;
        }
        if (fifth && canonical_allowance_fits(b)) return 2;
        Marks t = ordinal;
        if (shorten(t, m, b, 0, chord)) return 1;
        if (allowance_fits(b, best_tail(b))) return 2;
        Sites sigma{};
        std::iota(sigma.begin(), sigma.begin()+n, 0);
        for (int i = 0; i < m; ++i) sigma[site[i]] = site[ordinal[i]];
        std::array<bool,max_size> used{};
        for (int i = 0; i < m; ++i) {
            for (int seam : {site[(i+1)%m], (site[i]+1)%n, (site[i]+1+gaps[i]/2)%n}) {
                if (used[seam]) continue;
                used[seam] = true;
                if (batching(sigma,seam,b,false) || batching(sigma,seam,b,true)) return 3;
            }
        }
        if (n > 36) throw std::runtime_error("Uncovered layout outside the literal bank");
        std::string symbols;
        for (int i = 0; i < n; ++i) symbols += "0123456789abcdefghijklmnopqrstuvwxyz"[sigma[i]];
        auto it = words.find({n,b,symbols});
        if (it == words.end()) throw std::runtime_error("Uncovered layout at size "+std::to_string(n));
        it->second = true;
        return 4;
    }

    int compare_shift(const Marks& data, int h) const {
        for (int i = 0; i < m; ++i) {
            const int difference = data[(h+i)%m] - data[i];
            if (difference) return difference;
        }
        return 0;
    }
    void distribute(int i, int left, int position, const Order& offsets) {
        site[i] = position;
        if (i == m-1) {
            gaps[i] = residue[i]+3*left;
            for (int h : symmetries)
                if (!compare_shift(residue,h) && compare_shift(gaps,h)<0) return;
            for (int b : offsets) ++counts[certify(b)];
            return;
        }
        for (int j = 0; j <= left; ++j) {
            gaps[i] = residue[i]+3*j;
            distribute(i+1, left-j, position+gaps[i]+1, offsets);
        }
    }
    void choose_residues(int i, int total, const Order& possible) {
        if (i < m) {
            for (int j = 0; j < 3; ++j) {
                residue[i] = j;
                choose_residues(i+1,total+j,possible);
            }
            return;
        }
        const int h = m+total;
        if (h > n || (n-h)%3) return;
        for (int shift : symmetries) if (compare_shift(residue,shift)<0) return;
        Order offsets;
        for (int b : possible) {
            const int s = central_size(n,b);
            if (s >= central_threshold() && s >= h) continue;
            if (fifth && b >= 5) {
                const int cost = 5+2*((n-h)/(3*int(reducing_gaps.size())));
                if (lower_layer_cap(b)+cost <= cap(n)) continue;
            }
            offsets.push_back(b);
        }
        if (!offsets.empty()) distribute(0,(n-h)/3,0,offsets);
    }

    void enumerate() {
        counts.fill(0);
        for (m = first_marks; m <= last_marks; ++m) {
            std::iota(ordinal.begin(), ordinal.begin()+m, 0);
            do {
                bool fixed = false;
                for (int i = 0; i < m; ++i) fixed |= ordinal[i] == i;
                if (fixed) continue;
                defect = intrinsic_defect(ordinal,m);
                if (fifth ? defect != 5 : (six_sites ? defect <= 4 : defect > 4)) continue;
                symmetries.clear();
                bool smallest = true;
                for (int h = 0; h < m; ++h) {
                    int d = 0;
                    for (int j = 0; j < m && !d; ++j) d = (ordinal[(j+h)%m]-h+m)%m - ordinal[j];
                    if (d < 0) smallest = false;
                    if (!d) symmetries.push_back(h);
                }
                if (!smallest) continue;
                int positive = 0;
                if (fifth) {
                    reducing_gaps.clear();
                    for (int i = 0; i < m; ++i) {
                        positive += ordinal[i] > i;
                        Marks neighbor = ordinal;
                        std::swap(neighbor[i],neighbor[(i+1)%m]);
                        if (intrinsic_defect(neighbor,m) == 4) reducing_gaps.push_back(i);
                    }
                    if (reducing_gaps.size() < 2) throw std::logic_error("Missing reducing gap");
                }
                Order possible;
                for (int b = 0; b <= std::min(fifth ? 14 : (six_sites ? 5 : 11), n/2); ++b) {
                    const int s = central_size(n,b);
                    if (s >= central_threshold() && s >= 3*m-2) continue;
                    if (fifth && n == 20 && b%2) continue;
                    const int tail = fifth ? n*std::max(0,positive-b)*(m-positive)/m
                                           : (b < m ? n*((m-b)*(m-b)/4)/m : 0);
                    if (!allowance_fits(b,tail)) possible.push_back(b);
                }
                if (!possible.empty()) choose_residues(0,0,possible);
            } while (std::next_permutation(ordinal.begin(), ordinal.begin()+m));
        }
    }
};
}  // namespace

int main(int argc, char** argv) {
    const bool fifth = argc == 5 && std::string(argv[1]) == "five";
    if (argc != 2 && !fifth) {
        std::cerr << "Usage: verify_defect_offsets BANK | six | five FIRST LAST BANK\n";
        return 2;
    }
    const bool six = std::string(argv[1]) == "six";
    const int first = fifth ? std::stoi(argv[2]) : 6;
    const int last = fifth ? std::stoi(argv[3]) : (six ? 6 : 8);
    if (fifth && (first < 7 || last > 10 || first > last)) return 2;
    Check check(fifth ? argv[4] : argv[1],six,fifth,first,last);
    std::array<long long,5> totals{};
    for (check.n = 20; check.n <= (fifth ? 40 : 39); ++check.n) {
        check.enumerate();
        std::cout << check.n;
        for (unsigned j = 0; j < totals.size(); ++j) {
            std::cout << ' ' << check.counts[j];
            totals[j] += check.counts[j];
        }
        std::cout << std::endl;
    }
    for (const auto& row : check.words)
        if (!row.second) throw std::runtime_error("Unused literal certificate");
    std::cout << "Totals";
    for (auto v : totals) std::cout << ' ' << v;
    std::cout << std::endl;
}
