// Verify the one-spare uniform-height family on labeled circle sites.
// Build with C++17, assertions enabled, and -lz. The original paired word
// bank is decompressed on stdin. The two positional arguments name the new banks.
// An optional first and last size select a range. The original range uses width 17.
#include "one_spare_intervals.hpp"
#include <fstream>
#include <map>
#include <set>

namespace {
using namespace one_spare;

using WordKey = std::pair<int, Mask>;
std::set<WordKey> replay_physical(const char* path) {
    std::ifstream file(path);
    std::set<WordKey> solved;
    std::string line;
    int moves = 0;
    while (std::getline(file, line)) {
        std::istringstream row(line);
        int n, q;
        Mask m;
        if (!(row >> n >> q >> m) || n < 21 || n > max_size || m > low_bits(n) ||
            population(m) != q || q < 1 || q >= n)
            throw std::runtime_error("Invalid physical input");
        Profile zeros, x(n);
        std::iota(x.begin(), x.end(), 0);
        for (int j = 0; j < n; ++j) if (m & (Mask(1) << j)) zeros.push_back(j);
        for (int j = 0; j < q; ++j) x[zeros[j]] = zeros[(j+1)%q];
        for (int& v : x) v = (v + q - 1) % n;
        int g, length = 0;
        while (row >> g) {
            int s = std::abs(g) - 1;
            assert(s >= 0 && s < n);
            std::array<int,4> before;
            for (int j = 0; j < 4; ++j) before[j] = x[(s+j)%n];
            for (int j = 0; j < 4; ++j) x[(s+j)%n] = before[(j+(g>0 ? 1 : 3))%4];
            ++length;
        }
        assert(length <= (n*n/4+4)/3);
        for (int j = 0; j < n; ++j) assert(x[j] == j);
        if (!solved.insert({n, m}).second) throw std::runtime_error("Repeated physical witness");
        moves += length;
    }
    if (solved.size() != 40) throw std::runtime_error("Incomplete physical witnesses");
    std::cout << solved.size() << " full physical words replayed, " << moves << " turns\n";
    return solved;
}

struct CircularCheck {
    const Profiles& charts;
    const std::set<WordKey>& words;
    int n, q, k, allowance;
    std::vector<char> live;
    std::vector<std::vector<short>> smallest, largest;
    std::uint64_t leaves = 0, paired_checks = 0, tree_checks = 0;

    CircularCheck(const Profiles& prices, const std::set<WordKey>& words, int n, int q)
        : charts(prices), words(words), n(n), q(q), k(std::min(prices.exact_width+1,n-1)) {
        int p = n-q, cap = (n*n/4+4)/3;
        int parity = p*(q-1)%2;
        allowance = 3*(cap-((cap-parity)&1)) - p*q;
    }
    bool covers_factor(int w, int m) const {
        if (!(m&1)) return false;
        int a = population(m), rest = n-w;
        if (a >= q || w-a > n-q) return false;
        const auto& left = charts.known[w][m/2];
        if (charts.join_at(left, charts.universal[rest][q-a], q) <= allowance) return true;
        if (rest > charts.exact_width) return false;
        for (const auto& right : charts.worst[rest][q-a])
            if (charts.join_at(left, right, q) > allowance) return false;
        return true;
    }
    bool complete_tree(Mask m, const Profile& boundary) const {
        std::vector<std::vector<Profile>> table(q, std::vector<Profile>(q+1));
        for (int count = 1; count <= q; ++count) for (int s = 0; s < q; ++s) {
            int w = boundary[s+count]-boundary[s];
            auto& v = table[s][count];
            if (w <= charts.exact_width) {
                Mask local = rotate(m, n, boundary[s]) & low_bits(w);
                v = charts.known[w][local/2];
            } else {
                v = charts.universal[w][count];
                for (int h = 1; h < count; ++h) {
                    const auto& left = table[s][h];
                    const auto& right = table[(s+h)%q][count-h];
                    if (count < q) charts.join(v, left, right);
                    else if (charts.join_at(left, right, q) <= allowance) return true;
                }
            }
            if (count == q && v[q] <= allowance) return true;
        }
        return false;
    }
    bool paired_at_any_separator(Mask mask) const {
        // All separators share the same cyclic substrings. Compute each once.
        std::array<std::array<uniform_bridge::Part, max_size>, max_size> price;
        for (int start = 0; start < n; ++start) {
            int bits = 0;
            for (int w = 1; w <= uniform_bridge::window; ++w) {
                int last = (start+w-1)%n;
                bits = 2*bits + !(mask & (Mask(1)<<last));
                price[start][w] = charts.paired.part(w,bits);
            }
        }
        for (int w = uniform_bridge::window+1; w < n; ++w) {
            for (int start = 0; start < n; ++start) {
                auto previous = price[start][w-1];
                bool one = !(mask & (Mask(1)<<((start+w-1)%n)));
                auto best = charts.paired.any(previous.p+one,previous.a+!one);
                for (int left = 1; left < w; ++left) {
                    auto joined = uniform_bridge::join(price[start][left],price[(start+left)%n][w-left]);
                    best.cost = std::min(best.cost,joined.cost);
                }
                price[start][w] = best;
                if (w == n-1 && best.cost <= allowance+n-q && (mask & (Mask(1)<<((start+n-1)%n))))
                    return true;
            }
        }
        return false;
    }
    bool complete_mask(Mask m) {
        Profile boundary;
        for (int s = 0; s < n; ++s) if (m & (Mask(1)<<s)) boundary.push_back(s);
        assert(int(boundary.size()) == q);
        for (int s : boundary) {
            Mask a = rotate(m, n, s);
            for (int l = std::max(1, n-charts.exact_width); l <= charts.exact_width && l < n; ++l)
                if ((a & (Mask(1)<<l)) &&
                    charts.join_at(charts.known[l][(a&low_bits(l))/2],
                                   charts.known[n-l][(a>>l)/2], q) <= allowance) return true;
        }
        ++paired_checks;
        if (paired_at_any_separator(m)) return true;
        ++tree_checks;
        for (int s = 1; s <= 4; ++s) if (rotate(m,n,s) == m) return true;
        for (int j = 0; j < q; ++j) boundary.push_back(n+boundary[j]);
        return complete_tree(m,boundary) || words.count({n,m});
    }
    void extend(int first, int current, int length, int zeros, Mask mask) {
        if (zeros+smallest[n-length][current] > q || zeros+largest[n-length][current] < q) return;
        if (length == n) {
            for (int i = 0; i < k-1; ++i) {
                current = (current>>1) | (((mask>>i)&1)<<(k-1));
                if (current < first || !live[current]) return;
            }
            ++leaves;
            if (!complete_mask(mask)) {
                std::cerr << "Uncovered n=" << n << " zeros=" << q << " mask=" << mask << '\n';
                throw std::runtime_error("Certificate incomplete");
            }
            return;
        }
        for (int bit = 0; bit <= 1; ++bit) {
            int next = (current>>1) | (bit<<(k-1));
            if (next >= first && live[next])
                extend(first,next,length+1,zeros+bit,mask|(Mask(bit)<<length));
        }
    }
    void verify() {
        if (charts.universal[n][q][q] <= allowance ||
            2*uniform_bridge::binary_allowance(n-q,q) <= allowance+n-q) return;
        std::vector<char> covered(2, false);
        for (int w = 2; w <= k; ++w) {
            std::vector<char> next(1<<w);
            int previous = (1<<(w-1))-1;
            for (int m = 0; m < (1<<w); ++m)
                next[m] = covered[m>>1] || covered[m&previous] ||
                          ((m>>(w-1)) && covers_factor(w-1, m&previous));
            covered = std::move(next);
        }
        int size = 1<<k;
        live.resize(size);
        for (int m = 0; m < size; ++m)
            live[m] = !covered[m] && population(m) <= q && k-population(m) <= n-q;
        bool changed;
        do {
            changed = false;
            for (int m = 0; m < size; ++m) if (live[m]) {
                int l = (2*m)&(size-1), r = m>>1;
                if ((!live[l]&&!live[l+1]) || (!live[r]&&!live[r+size/2])) {
                    live[m]=false;
                    changed=true;
                }
            }
        } while (changed);
        smallest.assign(n-k+1,std::vector<short>(size));
        largest=smallest;
        for (int length = 1; length <= n-k; ++length) for (int m = 0; m < size; ++m) if (live[m]) {
            int a = m>>1, b = a+size/2;
            smallest[length][m] = std::min(live[a] ? smallest[length-1][a] : 999,
                                           live[b] ? 1+smallest[length-1][b] : 999);
            largest[length][m] = std::max(live[a] ? largest[length-1][a] : -999,
                                          live[b] ? 1+largest[length-1][b] : -999);
        }
        for (int m = 0; m < size; ++m) if (live[m]) extend(m,m,k,population(m),m);
    }
};
}

int main(int argc, char** argv) {
#ifdef NDEBUG
    std::cerr << "Build with assertions enabled\n";
    return 2;
#endif
    if (argc != 3 && argc != 5) {
        std::cerr << "Expected the interval gzip bank, the physical word file, and optionally the first and last sizes\n";
        return 2;
    }
    int first = argc == 5 ? std::stoi(argv[3]) : 21;
    int last = argc == 5 ? std::stoi(argv[4]) : 34;
    if (first < 21 || first > last || last > max_size)
        throw std::runtime_error("Unsupported range of circle sizes");
    const auto words = replay_physical(argv[2]);
    const auto literal = replay_intervals(argv[1]);
    uniform_bridge::Prices paired(std::cin);
    int width = last <= 34 ? 17 : (last <= 38 ? 19 : 20);
    Profiles charts(paired, literal, width);
    for (int n = first; n <= last; ++n) {
        std::uint64_t leaves = 0, paired_checks = 0, tree_checks = 0;
        for (int q = 2; q < n; ++q) if ((q-1)%3) {
            CircularCheck proof(charts, words, n, q);
            proof.verify();
            leaves += proof.leaves;
            paired_checks += proof.paired_checks;
            tree_checks += proof.tree_checks;
        }
        std::cout << n << " surviving circular layouts " << leaves << " paired checks "
                  << paired_checks << " full-tree checks " << tree_checks << std::endl;
    }
}
