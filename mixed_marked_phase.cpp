// Finite induction for six marks at the prescribed rotation q + 3.
// Leaf prices are reconstructed and verified by verify_mixed_marked_phase.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int window = 7, marks = 6, radius = 1, offsets = 2 * radius + 1;
constexpr int columns = 2 * offsets, infinity = 100, floor_price = -12;
constexpr int first_snapshot = 84, last_snapshot = 90;
using History = std::array<int8_t, window * columns>;
using Group = std::vector<std::vector<History>>;
using Layers = std::array<Group, marks + 1>;
using Prices = std::map<std::string, std::vector<int>>;

int width(char c) { return c == 'M' ? 1 : c == 'A' ? 2 : c == 'D' ? 4 : 3; }
int quota(char c) { return c == 'M' ? 0 : (c == 'B' || c == 'D') ? 2 : 1; }

struct Rule {
    int length, discrepancy, cost, fixed;
    bool wide;
};
using Rules = std::map<std::string, std::vector<Rule>>;

Prices read_prices(const char* path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open leaf prices");
    Prices prices;
    for (std::string line; std::getline(input, line);) {
        std::istringstream row(line);
        std::string word;
        row >> word;
        if (word.empty() || prices.count(word)) throw std::runtime_error("invalid leaf row");
        auto& table = prices[word];
        int cost;
        while (row >> cost) table.push_back(cost);
        int size = 0;
        for (char c : word) size += width(c);
        if (int(table.size()) != size + 1) throw std::runtime_error("missing leaf offset");
    }
    return prices;
}

Rules choose_rules(const Prices& prices, const std::string& symbols, int phase) {
    // Drop a leaf if two smaller words can already attain its price and flag.
    // These cuts only select the dictionary. Every retained rule has its own certificate.
    constexpr int low = -3, high = 9, span = high - low + 1, missing = 10000;
    using Splits = std::array<std::array<int, span>, 2>;
    std::map<std::string, Splits> best;
    Rules dictionary;
    std::vector<std::string> prefixes{""};
    for (int length = 1; length <= window; ++length) {
        std::vector<std::string> next;
        for (const auto& prefix : prefixes) for (char c : symbols) {
            std::string word = prefix + c;
            int fixed = int(std::count(word.begin(), word.end(), 'M'));
            if (fixed > marks) continue;
            next.push_back(word);
            int size = 0, natural = 0;
            for (char letter : word) { size += width(letter); natural += quota(letter); }
            Splits split;
            for (auto& row : split) row.fill(missing);
            for (int cut = 1; cut < length; ++cut) {
                const auto& left = best.at(word.substr(0, cut));
                const auto& right = best.at(word.substr(cut));
                for (int a = low; a <= high; ++a)
                    for (int b = std::max(low, low-a); b <= std::min(high, high-a); ++b) {
                        int k = a+b-low, i = a-low, j = b-low;
                        split[0][k] = std::min(split[0][k], left[0][i] + right[0][j]);
                        split[1][k] = std::min({split[1][k], left[1][i] + right[0][j],
                                               left[0][i] + right[1][j]});
                    }
            }
            Splits together = split;
            const auto& row = prices.at(word);
            for (int e = 0; e <= size; ++e) {
                int delta = e-natural, cost = row[e];
                if (delta < fixed/2-2 || delta > (fixed+1)/2+2 || cost > 18) continue;
                if ((size-e)%3 != 0 && e%3 != phase) continue;
                bool wide = e >= 3;
                int index = delta-low;
                if (cost < split[wide][index])
                    dictionary[word].push_back({length, delta, cost, fixed, wide});
                together[0][index] = std::min(together[0][index], cost);
                if (wide) together[1][index] = std::min(together[1][index], cost);
            }
            best.emplace(word, together);
        }
        next.swap(prefixes);
    }
    return dictionary;
}

struct State {
    std::vector<int> next, needed;
    std::vector<Rule> suffixes;
};

std::vector<State> build_states(const Rules& dictionary, const std::string& symbols) {
    std::set<std::string> prefixes{""};
    for (const auto& item : dictionary)
        for (size_t n = 1; n <= item.first.size(); ++n) prefixes.insert(item.first.substr(0,n));
    std::map<std::string, int> id;
    for (const auto& word : prefixes) id.emplace(word, int(id.size()));
    std::vector<State> states(id.size());
    for (const auto& [word, index] : id) {
        State& state = states[index];
        for (char c : symbols) {
            std::string suffix = word+c;
            while (!id.count(suffix)) suffix.erase(0,1);
            state.next.push_back(id.at(suffix));
        }
        for (std::string suffix = word; !suffix.empty(); suffix.erase(0,1)) {
            auto found = dictionary.find(suffix);
            if (found != dictionary.end())
                state.suffixes.insert(state.suffixes.end(), found->second.begin(), found->second.end());
        }
        // Keep a past row when its following suffix can still grow into a rule.
        for (int lag = 0; lag < window && lag <= int(word.size()); ++lag) {
            std::string suffix = word.substr(word.size()-lag);
            bool useful = lag == 0;
            for (char c : symbols) useful |= id.count(suffix+c) != 0;
            if (useful) for (int j = 0; j < columns; ++j)
                state.needed.push_back((window-1-lag)*columns+j);
        }
    }
    return states;
}

bool dominates(const History& upper, const History& lower, const std::vector<int>& needed) {
    for (int i : needed) if (upper[i] < lower[i]) return false;
    return true;
}

History extend(const History& previous, const State& state, int fixed) {
    History next;
    std::copy(previous.begin()+columns, previous.end(), next.begin());
    std::fill(next.end()-columns, next.end(), infinity);
    for (const auto& rule : state.suffixes) {
        if (rule.fixed > fixed) continue;
        int change = rule.discrepancy - (fixed/2 - (fixed-rule.fixed)/2);
        for (int t = -radius; t <= radius; ++t) {
            int before = t-change;
            if (before < -radius || before > radius) continue;
            int source = (window-rule.length)*columns + radius+before;
            int dest = (window-1)*columns + radius+t;
            for (int flag = 0; flag <= 1; ++flag) {
                int old = previous[source + ((flag && !rule.wide) ? offsets : 0)];
                if (old == infinity) continue;
                int candidate = std::max(floor_price, old+rule.cost);
                auto& cell = next[dest+flag*offsets];
                if (candidate < cell) cell = static_cast<int8_t>(candidate);
            }
        }
    }
    return next;
}

class Induction {
    std::string symbols;
    std::vector<State> states;
    int groups;

    Layers blank() const {
        Layers result;
        for (auto& group : result) group.resize(groups);
        return result;
    }

    void step(const Group& from, Group& to, int letter, int end_marks) const {
        for (int key = 0; key < groups; ++key) {
            if (from[key].empty()) continue;
            int dest = states[key/3].next[letter];
            const State& state = states[dest];
            int residue = (key%3 + quota(symbols[letter]))%3;
            auto& survivors = to[3*dest+residue];
            for (const auto& old : from[key]) {
                History candidate = extend(old, state, end_marks);
                if (std::any_of(survivors.begin(), survivors.end(), [&](const History& x) {
                        return dominates(x, candidate, state.needed); })) continue;
                survivors.erase(std::remove_if(survivors.begin(), survivors.end(), [&](const History& x) {
                        return dominates(candidate, x, state.needed); }), survivors.end());
                survivors.push_back(candidate);
            }
        }
    }

    void add_marks(Layers& layers) const {
        for (int z = 0; z < marks; ++z) step(layers[z], layers[z+1], int(symbols.size())-1, z+1);
    }

public:
    Induction(const Rules& rules, const std::string& letters)
        : symbols(letters), states(build_states(rules, letters)), groups(3*int(states.size())) {}

    void run(char first, int phase) const {
        Layers layers = blank(), snapshot;
        History initial;
        initial.fill(infinity);
        initial[(window-1)*columns+radius] = 0;
        Group start(groups);
        start[0].push_back(initial);
        step(start, layers[0], int(symbols.find(first)), 0);
        add_marks(layers);
        std::cout << "states " << states.size() << '\n';
        for (int m = 1; m <= last_snapshot; ++m) {
            if (m > 1) {
                Layers next = blank();
                for (int z = 0; z <= marks; ++z)
                    for (int c = 0; c+1 < int(symbols.size()); ++c) step(layers[z], next[z], c, z);
                layers.swap(next);
                add_marks(layers);
            }
            std::cout << m;
            for (int t = -radius; t <= radius; ++t) {
                int residue = (phase-t+3)%3, worst = -999;
                for (int key = residue; key < groups; key += 3)
                    for (const auto& h : layers[marks][key])
                        worst = std::max(worst, int(h[(window-1)*columns+offsets+radius+t]));
                std::cout << ' ' << worst;
            }
            std::cout << '\n';
            if (m == first_snapshot) snapshot = layers;
        }
        for (int z = 0; z <= marks; ++z) for (int key = 0; key < groups; ++key) {
            const auto& earlier = snapshot[z][key];
            for (const auto& h : layers[z][key])
                if (std::none_of(earlier.begin(), earlier.end(), [&](const History& x) {
                        return dominates(x, h, states[key/3].needed); }))
                    throw std::runtime_error("snapshot dominance failed");
        }
        std::cout << "dominance 84 90\n";
    }
};

bool has_partition(const std::string& word, int target, int cap, const Prices& prices) {
    using Flags = std::array<int,2>;
    constexpr int absent = 10000;
    std::vector<std::vector<Flags>> best(word.size()+1,
        std::vector<Flags>(target+1, {absent,absent}));
    best[0][0][0] = 0;
    for (int end = 1; end <= int(word.size()); ++end) {
        for (int start = std::max(0,end-window); start < end; ++start) {
            const auto& row = prices.at(word.substr(start,end-start));
            int size = int(row.size())-1;
            for (int e = 0; e <= std::min(target,size); ++e) {
                if (row[e] > 12 || ((size-e)%3 && (target-e)%3)) continue;
                for (int used = 0; used+e <= target; ++used) for (int wide = 0; wide <= 1; ++wide) {
                    if (best[start][used][wide] == absent) continue;
                    int& dest = best[end][used+e][wide || e >= 3];
                    dest = std::min(dest,best[start][used][wide]+row[e]);
                }
            }
        }
    }
    return best.back()[target][1] <= cap;
}

void check_circles(const Prices& prices) {
    int a, b, count = 0;
    for (std::string word; std::cin >> word >> a >> b;) {
        int n = 0, q = 0;
        for (char c : word) { n += width(c); q += quota(c); }
        if (a+b != n || b != q+4 || std::count(word.begin(),word.end(),'M') != marks)
            throw std::runtime_error("incorrect dimensions on short circle");
        const int cap = 3*((n*n+15)/12)-a*b;
        bool sorted = false;
        for (int target : {b,a}) {
            for (size_t i = 0; i < word.size() && !sorted; ++i) {
                sorted = has_partition(word,target,cap,prices);
                std::rotate(word.begin(),word.begin()+1,word.end());
            }
            if (sorted) break;
            for (char& c : word) {
                if (c == 'B') c = 'C';
                else if (c == 'C') c = 'B';
            }
        }
        if (!sorted) throw std::runtime_error("missing partition on "+word);
        ++count;
    }
    std::cout << "covered " << count << '\n';
}
}  // namespace

int main(int argc, char** argv) {
    if (argc == 3 && std::string(argv[2]) == "--cover") {
        check_circles(read_prices(argv[1]));
        return 0;
    }
    if (argc != 4) return 2;
    std::string alphabet = argv[2];
    int phase = std::stoi(argv[3]);
    if ((alphabet != "ABC" && alphabet != "BCD" && alphabet != "BC" && alphabet != "C") ||
        phase < 0 || phase > 2) return 2;
    auto rules = choose_rules(read_prices(argv[1]), alphabet+"M", phase);
    std::cout << "rules " << rules.size() << '\n';
    Induction(rules, alphabet+"M").run(alphabet == "BCD" ? 'D' : alphabet.front(), phase);
}
