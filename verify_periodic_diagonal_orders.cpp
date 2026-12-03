// Finite physical cases for periodic diagonal orders. All exhibited words are replayed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <map>
#include <string>
#include <vector>
using namespace std;
using Row = vector<int>;
int inversions(const Row &a) {
    uint64_t seen = 0;
    int ans = 0;
    for (int x : a) {
        ans += __builtin_popcountll(seen >> (x + 1));
        seen |= uint64_t(1) << x;
    }
    return ans;
}
int estimate(const Row &p) {
    int n = p.size();
    Row freq(n), v(n);
    int winding = 0;
    for (int i = 0; i < n; ++i) {
        int z = (p[i] - i + n) % n;
        ++freq[z];
        winding += z;
    }
    int count = n - winding / n, b = 0;
    while (count > freq[b])
        count -= freq[b++];
    int foot = 0;
    for (int i = 0; i < n; ++i) {
        v[i] = (p[i] + n - b) % n;
        foot += abs(v[i] - i);
    }
    int area = b * (n - b) - foot + inversions(v);
    int upper =
        min((9 * area + 16 * n + 204) / 27, (45 * area + 67 * n + 1046 + 13 * abs(n - 2 * b)) / 135);
    return upper - ((upper - area) & 1);
}
int inversion_code(const Row &a) {
    int idx = 0, mask = 0;
    for (int x : a) {
        idx = idx * (__builtin_popcount(unsigned(mask)) + 1) + __builtin_popcount(unsigned(mask >> x));
        mask |= 1 << x;
    }
    return idx;
}
void step(Row &a, int m) {
    int i = abs(m) - 1;
    rotate(a.begin() + i, a.begin() + i + (m > 0 ? 1 : 3), a.begin() + i + 4);
}
// Exact line distances on the last eight sites after removing successive extrema.
struct EightSiteFinish {
    vector<int> parent;
    EightSiteFinish() : parent(40320) {
        Row id(8);
        iota(id.begin(), id.end(), 0);
        vector<Row> q{id};
        parent[0] = 100;
        for (size_t t = 0; t < q.size(); ++t)
            for (int i = 1; i <= 5; ++i)
                for (int s : {1, -1}) {
                    auto b = q[t];
                    step(b, i * s);
                    int at = inversion_code(b);
                    if (!parent[at]) {
                        parent[at] = -i * s;
                        q.push_back(b);
                    }
                }
        if (q.size() != 40320)
            abort();
    }
    bool line(Row a, int cap, int policy, int style) const {
        int n = a.size(), lo = 0, hi = n;
        Row original = a, word;
        auto move = [&](int m) {
            step(a, m);
            word.push_back(m);
        };
        // Fix one extremal label at a time. A turn moves it three sites in one direction
        // or one in the other. Every surviving line word is applied to the original board.
        while (hi - lo > 8 && int(word.size()) < cap) {
            int x = find(a.begin() + lo, a.begin() + hi, lo) - a.begin() - lo;
            int y = hi - 1 - (find(a.begin() + lo, a.begin() + hi, hi - 1) - a.begin());
            bool left = policy == 0 || (policy == 2 && x <= y) || (policy == 3 && x >= y) ||
                        (policy == 4 && (hi - lo) % 2);
            if (left) {
                int i = lo + x;
                if (style == 1 && x % 3 && i + 3 < hi)
                    for (int j = x % 3; j; --j) {
                        move(i);
                        --i;
                    }
                while (i - lo >= 3) {
                    move(-(i - 2));
                    i -= 3;
                }
                while (i > lo) {
                    move(i);
                    --i;
                }
                ++lo;
            } else {
                int i = hi - 1 - y;
                if (style == 1 && y % 3 && i - 3 >= lo)
                    for (int j = y % 3; j; --j) {
                        move(-(i - 1));
                        ++i;
                    }
                while (hi - 1 - i >= 3) {
                    move(i + 1);
                    i += 3;
                }
                while (i < hi - 1) {
                    move(-(i - 1));
                    ++i;
                }
                --hi;
            }
        }
        if (hi - lo != 8)
            return false;
        Row tail(a.begin() + lo, a.begin() + hi);
        for (auto &x : tail)
            x -= lo;
        while (int id = inversion_code(tail)) {
            int m = parent[id];
            step(tail, m);
            move(m > 0 ? m + lo : m - lo);
            if (int(word.size()) > cap)
                return false;
        }
        if (int(word.size()) > cap)
            return false;
        for (int m : word)
            step(original, m);
        if (!is_sorted(original.begin(), original.end()))
            abort();
        return true;
    }
    bool fits(const Row &p, int cap) const {
        int n = p.size();
        for (int inverse = 0; inverse < 2; ++inverse) {
            Row q = p, b(n);
            if (inverse)
                for (int i = 0; i < n; ++i)
                    q[p[i]] = i;
            for (int style = 0; style < 2; ++style)
                for (int policy : {2, 0, 1, 3, 4})
                    for (int o = 0; o < n; ++o) {
                        for (int j = 0; j < n; ++j)
                            b[j] = (q[(o + j) % n] - o + n) % n;
                        if (line(b, cap, policy, style))
                            return true;
                    }
        }
        return false;
    }
};
// Normalize by conjugating with a rotation by an entire row. When u-1 is a
// unit, this sets the first intercept to zero and preserves the physical length.
int defect(const Row &p) {
    int result = -inversions(p);
    for (int i = 0; i < int(p.size()); ++i)
        result += abs(p[i] - i);
    return result;
}
Row make_board(const Row &sigma, const Row &a, int prime, int u) {
    int k = sigma.size();
    Row p(k * prime);
    for (int r = 0; r < k; ++r)
        for (int j = 0; j < prime; ++j)
            p[r + k * j] = sigma[r] + k * ((u * j + a[r]) % prime);
    return p;
}
int canonical_width(const Row &p) {
    int n = p.size(), winding = 0;
    Row bins(n);
    for (int j = 0; j < n; ++j) {
        int z = (p[j] - j + n) % n;
        ++bins[z];
        winding += z;
    }
    int count = n - winding / n, b = 0;
    while (count > bins[b])
        count -= bins[b++];
    return b;
}
int signed_price(int n, int b, int q) {
    int d = b * (n - b) - q;
    int upper = min((9 * d + 16 * n + 204) / 27, (45 * d + 67 * n + 1046 + 13 * abs(n - 2 * b)) / 135);
    return upper - ((upper - d) & 1);
}
Row canonical(const Row &p) {
    int n = p.size();
    Row v(n), z(n), best = p;
    for (int i = 0; i < n; ++i)
        v[p[i]] = i;
    for (auto side : {&p, static_cast<const Row *>(&v)})
        for (int t = 0; t < n; ++t)
            for (int e : {1, -1}) {
                for (int j = 0; j < n; ++j)
                    z[j] = (e * ((*side)[(t + e * j + n) % n] - t) + n) % n;
                best = min(z, best);
            }
    return best;
}
std::string hex_board(const Row &p) {
    std::string text;
    constexpr char digits[] = "0123456789abcdef";
    for (int v : p) {
        text += digits[v / 16];
        text += digits[v % 16];
    }
    return text;
}
struct Periodic {
    int prime, k, n, cap, limit = 0, u = 0, base_q = 0, minimum = 0;
    Row sigma, a, fee[2];
    EightSiteFinish sorter;
    set<Row> seen;
    set<Row> unpriced;
    long long low = 0, physical = 0, short_words = 0, bank_words = 0, turns = 0;
    const map<string, Row> &bank;
    Periodic(int period, int lanes, const map<string, Row> &words)
        : prime(period), k(lanes), n(prime * k), cap((n * n / 4 + 4) / 3), sigma(k), a(k), bank(words) {
        iota(sigma.begin(), sigma.end(), 0);
        // A defect above limit is covered for all widths, directly by (794).
        while ((45 * (n * n / 4 - limit) + 67 * n + 1046 + 13 * (n % 2)) / 135 > cap)
            ++limit;
        --limit;
    }
    void price(const Row &relative, int q) {
        if (defect(relative) != q)
            throw logic_error("two-lane defect formula");
        ++low;
        for (int b = 0; b < n; ++b) {
            if (signed_price(n, b, q) <= cap)
                continue;
            Row p = relative;
            for (auto &x : p)
                x = (x + b) % n;
            if (canonical_width(p) != b)
                continue;
            if (estimate(p) <= cap)
                throw logic_error("canonical width price");
            ++physical;
            Row root = canonical(p);
            if (!seen.insert(root).second)
                continue;
            if (sorter.fits(root, cap)) {
                ++short_words;
                continue;
            }
            auto it = bank.find(hex_board(root));
            if (it == bank.end()) {
                unpriced.insert(root);
                continue;
            }
            Row check = root;
            for (int m : it->second) {
                if (!m || abs(m) > n)
                    throw logic_error("wrapped letter");
                int start = abs(m) - 1, x[4];
                for (int i = 0; i < 4; ++i)
                    x[i] = check[(start + i) % n];
                for (int i = 0; i < 4; ++i)
                    check[(start + i) % n] = x[(i + (m > 0 ? 1 : 3)) % 4];
            }
            if (!is_sorted(check.begin(), check.end()) || int(it->second.size()) > cap)
                throw logic_error("stored sorting word");
            ++bank_words;
            turns += it->second.size();
        }
    }
    // Charge the lowest pair cost in advance, then add its nonnegative excess.
    void assign(int j, int q) {
        if (j == k) {
            price(make_board(sigma, a, prime, u), q);
            return;
        }
        for (int d = 0; d < prime; ++d) {
            int more = 0;
            for (int i = 0; i < j; ++i)
                more += fee[sigma[i] > sigma[j]][(d - a[i] + prime) % prime] - minimum;
            if (q + more <= limit) {
                a[j] = d;
                assign(j + 1, q + more);
            }
        }
    }
    void run() {
        for (u = 2; u < prime - 1; ++u) {
            base_q = defect(make_board({0}, {0}, prime, u));
            minimum = prime * prime;
            for (int flip : {0, 1}) {
                fee[flip].resize(prime);
                for (int d = 0; d < prime; ++d) {
                    int value =
                        defect(make_board({flip, 1 - flip}, {0, d}, prime, u)) - 2 * base_q - flip;
                    fee[flip][d] = value;
                    minimum = min(minimum, value);
                }
            }
            do {
                int q = k * base_q + defect(sigma) + k * (k - 1) / 2 * minimum;
                if (q <= limit)
                    assign(1, q);
            } while (next_permutation(sigma.begin(), sigma.end()));
        }
        for (const auto &p : unpriced)
            cout << "Missing " << hex_board(p) << '\n';
        cout << "Periodic " << prime << ' ' << k << " limit " << limit << " low " << low << " physical "
             << physical << " classes " << seen.size() << " line " << short_words << " bank "
             << bank_words << " turns " << turns << " open " << unpriced.size() << endl;
    }
};
int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    int period = stoi(argv[1]), lanes = stoi(argv[2]);
    if (period < 5 || lanes < 2 || period * lanes > 50)
        return 2;
    for (int i = 2; i * i <= period; ++i)
        if (period % i == 0)
            return 2;
    ifstream in(argv[3]);
    if (!in)
        return 2;
    map<string, Row> bank;
    string line;
    while (getline(in, line)) {
        istringstream read(line);
        string id;
        if (!(read >> id))
            return 2;
        Row w;
        int m;
        while (read >> m)
            w.push_back(m);
        if (!read.eof() || !bank.emplace(id, w).second)
            return 2;
    }
    Periodic verify(period, lanes, bank);
    verify.run();
    return !verify.unpriced.empty();
}
