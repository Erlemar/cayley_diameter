// Finite interval, cyclic necklace and induction checks used by
// verify_pair_triple_charts.py. All input rows have already been certified.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace std;
using Prices = map<string, vector<int>>;
using Seeds = map<string, map<int, int>>;
constexpr int Radius = 12, Range = 2*Radius+1, Window = 8, Infinity = 200;
using History = array<short, Range*Window>;
using Contexts = map<string, array<int, Range>>;

int width(const string& s, bool coarse = false) {
    return 3*int(s.size()) - count(s.begin(),s.end(),'A') + count(s.begin(),s.end(),coarse ? 'C' : 'D');
}


int toll(int left, int right) {
    if (!left || !right) return 0;
    if (left == 1 && right == 1) return 14;
    int residue = left*right % 3;
    return 2*residue + 6*(min(left,right) == 1 && residue != 0);
}

struct Rule {
    int letters, sites, offset, price;
};
using Grammar = map<string, vector<Rule>>;

Prices interval_tables(const Seeds& seeds, Grammar& grammar, bool squares = false) {
    Prices table;
    vector<string> level{""};
    for (int length = 1; length <= 9; ++length) {
        vector<string> children;
        for (const auto& prefix : level) for (char c : string(squares ? "ABCD" : "ABC")) {
            string s = prefix+c;
            int n = width(s);
            vector<int> prices(n+1, 10000), aligned(n+1, 10000);
            auto seed = seeds.find(s);
            if (seed != seeds.end())
                for (auto [e, cost] : seed->second) prices.at(e) = cost;
            for (int cut = 1; cut < length; ++cut) {
                const auto& first = table.at(s.substr(0,cut));
                const auto& second = table.at(s.substr(cut));
                int u = int(first.size())-1, v = int(second.size())-1;
                for (int j = 0; j <= u; ++j) for (int k = 0; k <= v; ++k) {
                    int sum = first[j]+second[k];
                    int joined = sum+toll(u-j,k)+toll(v-k,j);
                    prices[j+k] = min(prices[j+k], joined);
                    if (j%3 == 0 && k%3 == 0)
                        aligned[j+k] = min(aligned[j+k], sum);
                }
            }
            assert(*max_element(prices.begin(), prices.end()) < 10000);
            if (!squares && length <= Window) for (int e = 0; e <= n; e += 3) {
                if (abs(n-2*e) <= 24 && prices[e] < aligned[e] && prices[e] <= 15)
                    grammar[s].push_back({length,n,e,prices[e]});
            }
            table.emplace(s, std::move(prices));
            children.push_back(s);
        }
        level.swap(children);
    }
    return table;
}

struct Arc {
    int previous, price;
};

bool dominates(const History& upper, const History& lower, const vector<int>& needed) {
    for (int i : needed) if (upper[i] < lower[i]) return false;
    return true;
}

Contexts close_induction(const Grammar& grammar, bool natural = false, bool only_triples = false,
                         bool square_shapes = false) {
    const int band = natural ? 6 : 12;
    const int modulus = natural ? 3 : 6;
    const int shift_scale = natural ? 1 : 2;
    auto coordinate = [natural,square_shapes](const string& s) {
        return natural ? int(s.size()+count(s.begin(),s.end(),'B')) : width(s,square_shapes);
    };
    set<string> prefixes{""};
    size_t rules = 0;
    for (const auto& [s, choices] : grammar) {
        rules += choices.size();
        for (size_t i = 1; i <= s.size(); ++i) prefixes.insert(s.substr(0,i));
    }
    vector<string> names(prefixes.begin(), prefixes.end());
    map<string,int> state;
    int states = int(names.size());
    for (int i = 0; i < states; ++i) state[names[i]] = i;
    for (const auto& s : names) if (s.size() < 4)
        for (char c : string("ABC")) assert(state.count(s+c));
    vector<array<int,3>> next_state(states);
    vector<array<vector<Arc>,Range>> arcs(states);
    vector<array<vector<int>,6>> needed(states);
    for (int i = 0; i < states; ++i) {
        for (int c = 0; c < 3; ++c) {
            string s = names[i]+char('A'+c);
            while (!state.count(s)) s.erase(0,1);
            next_state[i][c] = state.at(s);
        }
        for (string s = names[i]; !s.empty(); s.erase(0,1)) {
            auto it = grammar.find(s);
            if (it == grammar.end()) continue;
            for (const auto& rule : it->second) {
                for (int t = -band; t <= band; ++t) {
                    int previous = t+coordinate(s)-shift_scale*rule.offset;
                    if (abs(previous) <= band)
                        arcs[i][Radius+t].push_back({(Window-rule.letters)*Range+Radius+previous,
                                                     rule.price});
                }
            }
        }
        for (int residue = 0; residue < modulus; ++residue) {
            for (int k = 0; k < Window && k <= int(names[i].size()); ++k) {
                string s = names[i].substr(names[i].size()-k);
                bool can_extend = (k == 0);
                for (char c : string("ABC")) can_extend |= state.count(s+c) != 0;
                if (!can_extend) continue;
                for (int t = -band; t <= band; ++t)
                    if ((residue-coordinate(s)+t)%modulus == 0)
                        needed[i][residue].push_back((Window-1-k)*Range+Radius+t);
            }
        }
    }

    using Groups = vector<vector<History>>;
    Groups current(states*modulus), snapshot;
    History initial;
    initial.fill(Infinity);
    initial[(Window-1)*Range+Radius] = 0;
    current[state.at("")*modulus].push_back(initial);
    Contexts contexts;
    for (int length = 1; length <= 74; ++length) {
        Groups following(states*modulus);
        for (int ix = 0; ix < int(current.size()); ++ix) {
            if (current[ix].empty()) continue;
            for (int c = only_triples ? 1 : 0; c < 3; ++c) {
                int target = next_state[ix/modulus][c];
                int step = natural ? 1+(c==1) : 3-(c==0)+(square_shapes && c==2);
                int residue = (ix%modulus+step)%modulus;
                const auto& indices = needed[target][residue];
                auto& dest = following[modulus*target+residue];
                for (const auto& h : current[ix]) {
                    History z;
                    copy(h.begin()+Range, h.end(), z.begin());
                    constexpr int base = (Window-1)*Range;
                    fill(z.begin()+base, z.end(), Infinity);
                    for (int t = -band; t <= band; ++t) if ((t+residue)%modulus == 0) {
                        int value = Infinity;
                        for (auto arc : arcs[target][Radius+t]) if (h[arc.previous] != Infinity)
                            value = min(value, int(h[arc.previous])+arc.price);
                        z[base+Radius+t] = value > 70 ? Infinity : max(-12,value);
                    }
                    if (any_of(dest.begin(), dest.end(), [&](const History& old) {
                            return dominates(old,z,indices);
                        })) continue;
                    dest.erase(remove_if(dest.begin(), dest.end(), [&](const History& old) {
                        return dominates(z,old,indices);
                    }), dest.end());
                    dest.push_back(z);
                }
            }
        }
        current.swap(following);
        if (length >= Window) {
            for (int ix = 0; ix < int(current.size()); ++ix) if (!current[ix].empty()) {
                const auto& name = names[ix/modulus];
                assert(name.size() >= 4);
                for (int k = 1; k <= 4; ++k) {
                    auto [it, inserted] = contexts.try_emplace(name.substr(name.size()-k));
                    if (inserted) it->second.fill(-10000);
                    for (const auto& h : current[ix])
                        for (int t = -band; t <= band; ++t) if ((t+ix%modulus)%modulus == 0)
                            it->second[Radius+t] = max(it->second[Radius+t],
                                                       int(h[(Window-1)*Range+Radius+t]));
                }
            }
        }
        if (length == 68) snapshot = current;
    }
    for (int ix = 0; ix < int(current.size()); ++ix) for (const auto& h : current[ix]) {
        bool covered = any_of(snapshot[ix].begin(), snapshot[ix].end(), [&](const History& base) {
            return dominates(base,h,needed[ix/modulus][ix%modulus]);
        });
        assert(covered);
    }
    for (const auto& [s, v] : contexts)
        assert(*min_element(v.begin()+Radius-band,v.begin()+Radius+band+1) > -10000);
    cout << (only_triples ? "Triple quota: " : natural ? "Quota: " : "Center: ") << rules << " rules, " << states << " prefix states. Length 68 dominates length 74." << endl;
    return contexts;
}

class SmallNecklaces {
    struct Tile {
        int width = 0;
        array<int,37> price{};
    };
    vector<Tile> table;
    array<int,11> powers{}, offsets{};
    array<int,18> word{};
    int size = 0;
    bool square_shapes;
    long long total = 0, chart = 0;

    bool joined(const Tile& a, const Tile& b, int q, int limit) const {
        for (int j = max(0,q-b.width); j <= min(a.width,q); ++j) {
            int e = q-j;
            if (a.price[j]+b.price[e]+toll(a.width-j,e)+toll(b.width-e,j) <= limit) return true;
        }
        return false;
    }

    bool covered_at_offset(int n, int swaps, int q, const int (&ids)[16][10]) {
        ++total;
        int area = q*(n-q), limit = 3*((n*n/4+4)/3)-area;
        if (n <= 19 || (n == 20 && (area+swaps)%2 == 0)) return true;
        if (square_shapes) {
            int squares = count(word.begin()+1,word.begin()+size+1,2);
            if (squares == 0 || squares == size) return true;
        } else if (swaps == size || (swaps == 0 && (size%2 == 0 || (q%3 == 0 && abs(2*q-n)<=3))))
            return true;
        for (int i = 0; i < size; ++i) {
            if (size <= 9 && table[ids[i][size]].price[q] <= limit) {
                ++chart;
                return true;
            }
            for (int j = max(1,size-9); j <= min(9,size-1); ++j) {
                if (joined(table[ids[i][j]],table[ids[(i+j)%size][size-j]],q,limit)) {
                    ++chart;
                    return true;
                }
            }
        }
        return false;
    }

    void verify() {
        int swaps = count(word.begin()+1, word.begin()+size+1, 0);
        int n = 3*size-swaps+(square_shapes ? count(word.begin()+1,word.begin()+size+1,2) : 0);
        int ids[16][10]{};
        for (int i = 0; i < size; ++i) {
            int code = 0;
            for (int j = 1; j <= min(9,size); ++j) {
                code = 3*code+word[(i+j-1)%size+1];
                ids[i][j] = offsets[j]+code;
            }
        }
        for (int q = (n+1)/2; q <= n && 2*q-n <= (square_shapes ? 20 : 19); ++q)
            if (!covered_at_offset(n,swaps,q,ids)) throw runtime_error("Uncovered short necklace");
    }

    // Generate lexicographically least rotations, including periodic words.
    void generate(int position, int period) {
        if (position > size) {
            if (size%period == 0) verify();
            return;
        }
        word[position] = word[position-period];
        generate(position+1,period);
        for (int c = word[position-period]+1; c < 3; ++c) {
            word[position] = c;
            generate(position+1,position);
        }
    }

public:
    explicit SmallNecklaces(const Prices& prices, bool square = false) : square_shapes(square) {
        powers[0] = 1;
        for (int j = 1; j <= 10; ++j) {
            powers[j] = 3*powers[j-1];
            offsets[j] = offsets[j-1]+powers[j-1];
        }
        table.resize(offsets[10]);
        for (const auto& [s, costs] : prices) {
            int code = 0;
            for (char c : s) code = 3*code+c-'A';
            auto& tile = table[offsets.at(s.size())+code];
            tile.width = int(costs.size())-1;
            copy(costs.begin(), costs.end(), tile.price.begin());
        }
    }

    void run() {
        for (size = 1; size <= 16; ++size) generate(1,1);
        cout << "Checked " << total << " short necklace/offset pairs, including " << chart
             << " certified directly by interval joins." << endl;
    }
};

Prices geometry_prices(const Prices& actual, Grammar& grammar) {
    Prices coarse;
    for (const auto& [s, values] : actual) {
        string types = s;
        for (char& c : types) c = c == 'D' ? 'C' : c == 'C' ? 'B' : c;
        auto [at, fresh] = coarse.try_emplace(types,values);
        if (!fresh) for (size_t e = 0; e < values.size(); ++e) at->second[e] = max(at->second[e],values[e]);
    }
    for (const auto& [s, values] : coarse) if (s.size() <= Window) {
        int n = int(values.size())-1;
        vector<int> split(n+1,10000);
        for (size_t i = 1; i < s.size(); ++i) {
            const auto& a = coarse.at(s.substr(0,i));
            const auto& b = coarse.at(s.substr(i));
            for (int j = 0; j < int(a.size()); j += 3) for (int k = 0; k < int(b.size()); k += 3)
                split[j+k] = min(split[j+k],a[j]+b[k]);
        }
        for (int e = 0; e <= n; e += 3) if (abs(n-2*e) <= 24 && values[e] <= 15 && values[e] < split[e])
            grammar[s].push_back({int(s.size()),n,e,values[e]});
    }
    return coarse;
}

int main(int argc, char** argv) {
    assert(argc == 2 || (argc == 3 && (string(argv[2]) == "squares" || string(argv[2]) == "companion")));
    bool squares = argc == 3 && string(argv[2]) == "squares";
    bool companion = argc == 3 && string(argv[2]) == "companion";
    string directory = argv[1], word;
    int e, v;
    Seeds seeds;
    while (cin >> word >> e >> v) seeds[word][e] = v;
    Grammar grammar;
    auto prices = interval_tables(seeds,grammar,squares);
    assert(prices.size() == (squares ? 349524 : 29523));
    if (companion) {
        const auto contexts = close_induction(grammar, false);
        cout << "Companion";
        for (int t=-12;t<=12;++t)
            cout << ' ' << max({contexts.at("A")[Radius+t],contexts.at("B")[Radius+t],contexts.at("C")[Radius+t]});
        cout << endl;
        return 0;
    }
    if (squares) SmallNecklaces(geometry_prices(prices,grammar),true).run();
    else SmallNecklaces(prices).run();
    auto contexts = close_induction(grammar,false,false,squares);
    if (!squares) {
        const auto natural = close_induction(grammar,true);
        for (char c : string("ABC")) for (int t = -2; t <= 2; ++t)
            assert(natural.at(string(1,c))[Radius+t] <= 6);
        const auto triples = close_induction(grammar,true,true);
        for (char c : string("BC")) for (int t = -4; t <= 4; ++t)
            assert(triples.at(string(1,c))[Radius+t] <= 0);
        for (const auto& [s, costs] : prices) if (s.find('A') == string::npos &&
                                                 s.size() >= 4 && s.size() <= 7) {
            int quota = int(s.size()+count(s.begin(),s.end(),'B'));
            for (int e = 0; e < int(costs.size()); e += 3)
                if (abs(e-quota) <= 2) assert(costs[e] <= 0);
        }
    }
    ofstream local(directory+"/intervals.txt"), external(directory+"/context.txt");
    for (const auto& [w, p] : prices) {
        local << w;
        for (int k : p) local << ' ' << k;
        local << '\n';
    }
    for (const auto& [w, p] : contexts) {
        external << w;
        for (int k : p) external << ' ' << k;
        external << '\n';
    }
}
