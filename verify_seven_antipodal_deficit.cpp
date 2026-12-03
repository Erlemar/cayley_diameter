// The finite part of the seven-deficit theorem. C++17, standard library only.
// Run with seven_antipodal_words.txt as the argument.
#include <algorithm>
#include <array>
#include <bitset>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Order = vector<int>;
using Phases = bitset<70>;
constexpr int absent = 10000;

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

Order run_order(const Order& flags) {
    int n = int(flags.size());
    Order relative(n);
    for (int i = 0; i < n; ++i) {
        if (flags[i]) {
            relative[i] = (i+1)%n;
        } else {
            int length = 0;
            while (flags[(i-length-1+n)%n]) ++length;
            relative[i] = (i-length+n)%n;
        }
    }
    return relative;
}

void turn(Order& board, int start, bool left) {
    int n = int(board.size());
    array<int,4> old{};
    for (int j = 0; j < 4; ++j) old[j] = board[(start+j)%n];
    for (int j = 0; j < 4; ++j) board[(start+j)%n] = old[(j+(left ? 1 : 3))%4];
}

struct Words {
    array<Order,13> price;
    set<Order> terminals;
    explicit Words(const string& path) {
        for (int w : {6,9,12}) price[w].assign(1<<w, absent);
        ifstream file(path);
        require(bool(file), "Missing word bank");
        string line;
        while (getline(file,line)) {
            istringstream row(line);
            char kind;
            int n;
            require(bool(row>>kind>>n), "Missing word header");
            int e = n/2, front = 0, back = 0, mask = 0;
            require(n == 6 || n == 9 || n == 12 || n == 27 || n == 33, "Unexpected size");
            Order flags(n), key{n};
            if (kind == 'L') {
                require(n <= 12 && bool(row>>mask>>front>>back), "Invalid local word");
                require(mask >= 0 && mask < (1<<(n-1)) && !(mask&(mask<<1)&(mask<<2))
                        && min(front,back) >= 0 && price[n][mask] == absent, "Invalid local mask");
                for (int j = 0; j < n; ++j) flags[j] = (mask>>j)&1;
            } else {
                require(kind == 'P' && n >= 27, "Invalid terminal word");
                for (int j = 0; j < 7; ++j) {
                    int i;
                    require(bool(row>>i) && i >= 0 && i < n && !flags[i], "Invalid positive source");
                    flags[i] = 1;
                    key.push_back(i);
                }
                require(is_sorted(key.begin()+1,key.end()) && terminals.insert(key).second, "Repeated word");
            }
            Order board = run_order(flags);
            for (int& v : board) v = (v+e)%n;
            int count = 0, m;
            while (row>>m) {
                require(m != 0 && abs(m) <= (kind == 'L' ? n-3 : n), "Invalid four-cycle");
                int shift = kind == 'L' && count >= front ? e : 0;
                turn(board,(abs(m)-1+shift)%n,m>0);
                ++count;
            }
            require(row.eof() && is_sorted(board.begin(),board.end()), "Incorrect physical word");
            if (kind == 'L') {
                require(count == front+back, "Wrong two-part length");
                price[n][mask] = 3*count-e*(n-e);
            } else {
                require(count == (n*n/4+4)/3-1, "Wrong signed radius");
            }
        }
        require(terminals.size() == 4, "Missing terminal words");
        for (int w : {6,9,12})
            for (int m = 0; m < (1<<(w-1)); ++m)
                require((price[w][m] != absent) == !(m&(m<<1)&(m<<2)), "Incomplete local prices");
    }
};

long long choose(int n, int k) {
    long long result = 1;
    for (int j = 1; j <= k; ++j) result = result*(n-j+1)/j;
    return result;
}

struct Census {
    const Words& words;
    int n, doubles, pieces;
    Order length, gap;
    vector<vector<Phases>> layouts;
    array<long long,4> counts{};
    set<Order>& used_words;

    Census(const Words& bank, int size, int d, set<Order>& used)
        : words(bank), n(size), doubles(d), pieces(7-d), length(pieces,1), gap(pieces), used_words(used) {}

    void add_layout(const Order& gaps) {
        Phases interior;
        int start = 0;
        for (int g : gaps) {
            for (int i = 0; i < 11; ++i) interior.set(start+i);
            start += 12+g;
        }
        require(start == n, "Wrong circumference");
        vector<Phases> allowed(n);
        for (int i = 0; i < n; ++i) for (int s = 0; s < n; ++s)
            if (interior[(i+n-s)%n]) allowed[i].set(s);
        layouts.push_back(allowed);
    }

    bool centered(const Order& sites) const {
        Order flag(n), mask(n), sums(2*n+1);
        for (int i : sites) flag[i] = 1;
        for (int i = 0; i < 2*n; ++i) sums[i+1] = sums[i]+flag[i%n];
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < 12; ++j) mask[i] |= flag[(i+j)%n]<<j;
        constexpr int w = 9;
        for (int s = 0; s < n; ++s) {
            if (flag[(s+n-1)%n]) continue;
            Order best(n+1,absent);
            best[w] = words.price[w][mask[s]&((1<<w)-1)];
            for (int i = w; i < n; i += 6) {
                if (best[i] == absent) continue;
                int at = (s+i)%n;
                for (int v : {6,12}) if (i+v <= n) {
                    int local = words.price[v][mask[at]&((1<<v)-1)];
                    if (local != absent) best[i+v] = min(best[i+v],best[i]+local);
                }
                for (int v = 12; i+v <= n; v += 12) {
                    if (flag[(s+i+v-1)%n]) break;
                    int parity = (sums[s+i+v]-sums[s+i])%2;
                    best[i+v] = min(best[i+v],best[i]+3*parity);
                }
            }
            if (best[n] <= 4) return true;
        }
        return false;
    }

    void test() {
        vector<pair<int,int>> word;
        for (int i = 0; i < pieces; ++i) word.push_back({length[i],gap[i]});
        auto other = word;
        for (int i = 1; i < pieces; ++i) {
            rotate(other.begin(),other.begin()+1,other.end());
            if (other[0].first == 2 && other < word) return;
        }
        ++counts[0];
        Order sites;
        int pos = 0;
        for (int i = 0; i < pieces; ++i) {
            for (int j = 0; j < length[i]; ++j) sites.push_back(pos+j);
            pos += length[i]+1+gap[i];
        }
        for (const auto& phases : layouts) {
            Phases good = phases[sites[0]];
            for (int j : sites) {
                good &= phases[j];
                if (good.none()) break;
            }
            if (good.any()) { ++counts[1]; return; }
        }
        if (centered(sites)) { ++counts[2]; return; }
        Order key{n};
        key.insert(key.end(),sites.begin(),sites.end());
        require(words.terminals.count(key) && used_words.insert(key).second, "Unsorted orbit");
        ++counts[3];
    }

    void run() {
        for (int q = n/12; q >= 1; --q) {
            Order stationary(q);
            auto build = [&](auto&& self,int i,int spare) -> void {
                if (i == q-1) { stationary[i] = 3+6*spare; add_layout(stationary); return; }
                for (int j = 0; j <= spare; ++j) {
                    stationary[i] = 6*j;
                    self(self,i+1,spare-j);
                }
            };
            build(build,0,(n-12*q-3)/6);
        }
        length[0] = 2;
        fill(length.end()-(doubles-1),length.end(),2);
        auto distribute = [&](auto&& self,int i,int free) -> void {
            if (i == pieces-1) { gap[i] = free; test(); return; }
            for (int j = 0; j <= free; ++j) { gap[i] = j; self(self,i+1,free-j); }
        };
        do { distribute(distribute,0,n-7-pieces); }
        while (next_permutation(length.begin()+1,length.end()));
        require(counts[0]*pieces == choose(pieces,doubles)*choose(n-8,pieces-1)
                && counts[0] == counts[1]+counts[2]+counts[3], "Wrong orbit count");
    }
};

int main(int argc, char** argv) {
    if (argc != 2) { cerr<<"Pass seven_antipodal_words.txt\n"; return 2; }
    Words words(argv[1]);
    set<Order> used;
    array<long long,4> total{};
    for (int n = 27; n <= 69; n += 6) for (int d = 1; d <= 3; ++d) {
        Census scan(words,n,d,used);
        scan.run();
        cout << "Sites " << n << " double runs " << d;
        for (int i = 0; i < 4; ++i) { total[i] += scan.counts[i]; cout << ' ' << scan.counts[i]; }
        cout << endl;
    }
    require(used == words.terminals && total == array<long long,4>{15700944,15666437,34503,4},
            "Incomplete seven-deficit census");
    cout<<"All 15,700,944 orbits certified."<<endl;
}
