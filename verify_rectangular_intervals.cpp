// Finite part of the diameter proof for arbitrary rectangular components
// of width at least four. Compile with a C++17 compiler and run without input.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {
struct Rectangle {
    int a, b, weight;
};
using Word = std::vector<int>;
using Costs = std::vector<int>;

int binary_bound(int zeros, int ones) {
    constexpr std::array<int,3> count_margin{11,13,12};
    constexpr std::array<int,9> length_margin{36,38,37,38,40,39,37,39,38};
    if (!zeros || !ones) return 0;
    return std::min({zeros+count_margin[zeros%3], ones+count_margin[ones%3],
                     (zeros+ones+length_margin[3*(zeros%3)+ones%3])/3});
}

int toll(int a, int b) {
    if (!a || !b) return 0;
    if (a == 1 && b == 1) return 14;
    int residue = a*b%3;
    return 2*residue+6*(std::min(a,b) == 1 && residue != 0);
}

using BinaryPrices = std::map<std::string,int>;

int reduced_bound(const std::string& bits, const BinaryPrices& prices) {
    std::string reduced;
    for (char c : bits) {
        int n = int(reduced.size());
        if (n >= 2 && reduced[n-1] == c && reduced[n-2] == c)
            reduced.resize(n-2);
        else
            reduced.push_back(c);
    }
    auto left = reduced.find('1'), right = reduced.rfind('0');
    if (left == std::string::npos || right == std::string::npos || left >= right) return 0;
    if (!prices.empty()) {
        auto found = prices.find(reduced.substr(left,right-left+1));
        if (found != prices.end()) return found->second;
    }
    auto first = reduced.begin()+left, last = reduced.begin()+right+1;
    int zeros = int(std::count(first,last,'0'));
    return binary_bound(zeros,int(last-first)-zeros);
}

bool least_rotation(const Word& w) {
    int n = int(w.size());
    for (int i = 1; i < n; ++i) for (int j = 0; j < n; ++j) {
        int a = w[(i+j)%n], b = w[j];
        if (a < b) return false;
        if (a > b) break;
    }
    return true;
}

class Verification {
    std::vector<Rectangle> shapes;
    std::map<Word,Costs> prices;
    std::uint64_t multisets = 0, orders = 0, joined = 0;
    std::uint64_t adjusted = 0, remaining = 0;
    BinaryPrices binary_prices;
    std::ofstream unresolved;

    bool with_insertions() const { return unresolved.is_open(); }

    const Costs& interval(const Word& w) {
        auto old = prices.find(w);
        if (old != prices.end()) return old->second;
        int n = 0;
        for (int i : w) n += shapes[i].a+shapes[i].b;
        Costs values(n+1,10000);
        if (w.size() == 1) {
            for (int e = 0; e <= n; ++e) {
                int k = std::abs(e-shapes[w.front()].a);
                values[e] = k*(n-k)+toll(k,n-k)-e*(n-e);
            }
        }
        for (int i = 1; i < int(w.size()); ++i) {
            const auto& a = interval(Word(w.begin(),w.begin()+i));
            const auto& b = interval(Word(w.begin()+i,w.end()));
            int u = int(a.size())-1, v = int(b.size())-1;
            for (int j = 0; j <= u; ++j) for (int k = 0; k <= v; ++k) {
                int charge = a[j]+b[k]+toll(u-j,k)+toll(v-k,j);
                values[j+k] = std::min(values[j+k],charge);
            }
        }
        return prices.emplace(w,std::move(values)).first->second;
    }

    bool two_masks(const Word& w, int room) const {
        std::string front, back;
        for (int id : w) {
            int a = shapes[id].a%3, b = shapes[id].b%3;
            front.append(a,'0'); front.append(b,'1');
            back.append(b,'0'); back.append(a,'1');
        }
        return reduced_bound(front,binary_prices)+reduced_bound(back,binary_prices) <= room;
    }

    bool adjust_pair(const Word& w, int limit) const {
        int m = int(w.size());
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) if (i != j) {
            for (int change = 1; change <= 4; ++change) {
                if (change > shapes[w[i]].b || change > shapes[w[j]].a) continue;
                int charge = 0, u = 0, v = 0;
                std::vector<std::string> first(m), second(m);
                for (int k = 0; k < m; ++k) {
                    int d = change*((k == i)-(k == j));
                    int a = shapes[w[k]].a, b = shapes[w[k]].b, s = std::abs(d);
                    charge += s*(a+b-s)+toll(s,a+b-s)-(a+d)*(b-d);
                    int z = (a+d)%3, o = (b-d)%3;
                    u += z; v += o;
                    first[k] = std::string(z,'0')+std::string(o,'1');
                    second[k] = std::string(o,'0')+std::string(z,'1');
                }
                if (charge > limit) continue;
                if (charge+2*binary_bound(u,v) <= limit) return true;
                for (int r = 0; r < m; ++r) {
                    std::string a, b;
                    for (int k = 0; k < m; ++k) {
                        a += first[(r+k)%m]; b += second[(r+k)%m];
                    }
                    if (charge+reduced_bound(a,binary_prices)+reduced_bound(b,binary_prices) <= limit)
                        return true;
                }
            }
        }
        return false;
    }

    void check_order(Word w, int q, int h, int limit) {
        if (!least_rotation(w)) return;
        ++orders;
        for (std::size_t i = 0; i < w.size(); ++i) {
            if (two_masks(w,h+limit)) return;
            std::rotate(w.begin(),w.begin()+1,w.end());
        }
        ++joined;
        for (std::size_t i = 0; i < w.size(); ++i) {
            if (interval(w).at(q) <= limit) return;
            std::rotate(w.begin(),w.begin()+1,w.end());
        }
        if (with_insertions()) {
            if (adjust_pair(w,limit)) { ++adjusted; return; }
            ++remaining;
            for (int i : w) unresolved << shapes[i].a << ',' << shapes[i].b << ' ';
            unresolved << '\n';
            return;
        }
        std::cerr << "Uncovered sequence";
        for (int i : w) std::cerr << " (" << shapes[i].a << ',' << shapes[i].b << ')';
        std::cerr << '\n';
        std::exit(1);
    }

    void enumerate(Word& w, int begin, int q, int p, int h, int u, int v, int weight) {
        if (!w.empty()) {
            ++multisets;
            int delta = with_insertions() ? 0 : (p-q)*(p-q)/4;
            if ((with_insertions() || p+q >= 20) && weight+3*delta < 66 &&
                2*binary_bound(u,v) > h+delta+4) {
                Word permuted = w;
                do {
                    check_order(permuted,q,h,delta+4);
                } while (std::next_permutation(permuted.begin(),permuted.end()));
            }
        }
        for (int i = begin; i < int(shapes.size()); ++i) {
            auto [a,b,g] = shapes[i];
            if (weight+g >= 66) break;
            w.push_back(i);
            enumerate(w,i,q+a,p+b,h+a*b,u+a%3,v+b%3,weight+g);
            w.pop_back();
        }
    }

public:
    void open_tables(const char* input, const char* output) {
        std::ifstream file(input);
        std::string word; int cost;
        while (file >> word >> cost) binary_prices.emplace(word,cost);
        assert(binary_prices.size() == 5472);
        unresolved.open(output);
        assert(unresolved.is_open());
    }

    void run() {
        for (int a = 1; a <= 24; ++a) for (int b = 1; b <= 24; ++b) {
            int g = 3*a*b-2*(a%3+b%3);
            if (a+b >= 4 && g < 66) {
                assert(g >= 4);
                shapes.push_back({a,b,g});
            }
        }
        std::stable_sort(shapes.begin(),shapes.end(),[](auto x,auto y){return x.weight < y.weight;});
        Word w;
        enumerate(w,0,0,0,0,0,0,0);
        std::cout << "Checked " << multisets << " multisets, " << orders
                  << " cyclic orders after the numerical bounds, and " << joined
                  << " orders by interval joins.\n";
        if (with_insertions())
            std::cout << "Used paired changes on " << adjusted
                      << " further orders. Wrote " << remaining << " orders for the guarded check.\n";
    }
};
}
int main(int argc, char** argv) {
    if (argc != 1 && argc != 3) return 2;
    Verification verification;
    if (argc == 3) verification.open_tables(argv[1],argv[2]);
    verification.run();
}
