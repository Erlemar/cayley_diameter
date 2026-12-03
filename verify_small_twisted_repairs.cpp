// Recheck the small twisted-triple subgroups without using the old centered-run filter.
#define WRAPPED4_ELEVEN_BIN_LIBRARY
#include "agy_branch/verify_eleven_twisted_triples.cpp"
#include <sstream>
#include <stdexcept>

namespace {
using TileKey = std::pair<Vec, int>;
using Prices = std::map<TileKey, std::vector<uint8_t>>;
using Classes = std::map<Vec, Vec>;

int coarse_certificate(const Vec& y, int budget) {
    const int m = int(y.size());
    Vec counts(m), residues(m);
    for (int i = 0; i < m; ++i) {
        residues[i] = (y[i] - i + m) % m;
        ++counts[residues[i]];
    }
    int quota = std::accumulate(residues.begin(), residues.end(), 0) / m;
    int cut = m - 1;
    while (cut > 0 && counts[cut] <= quota) quota -= counts[cut--];
    if (counts[cut] == m) return 0;  // Uniform shift, equation (19).
    Vec choices(counts[cut]);
    std::fill(choices.end() - quota, choices.end(), 1);
    do {
        Vec w(m), displacement(m);
        int tie = 0;
        for (int i = 0; i < m; ++i) {
            displacement[i] = residues[i];
            if (residues[i] > cut || (residues[i] == cut && choices[tie++])) displacement[i] -= m;
            w[i] = i + displacement[i];
        }
        std::array<int, 12> edges{};
        int length = 0;
        for (int i = 0; i < m; ++i) for (int j = i + 1; j < m; ++j) {
            if (w[i] > w[j] || w[j] > w[i] + m) {
                ++length;
                edges[i] |= 1 << j;
                edges[j] |= 1 << i;
            }
        }
        auto extremes = std::minmax_element(displacement.begin(), displacement.end());
        if (*extremes.second - *extremes.first <= m - 2 || m*m/4 - length >= m - 1) return 1;
        const int active = (1 << m) - 1;
        if (3*length + min_cover_cost(edges, m, active) <= budget) return 2;
        for (int s = 0; s < m; ++s) {
            int rest = active;
            for (int k = 1; k <= 3; ++k) {
                rest &= ~(1 << ((s + k - 1) % m));
                if (k >= 2 && 3*length + (k == 2 ? 6 : 8) + min_cover_cost(edges, m, rest) <= budget) return 3;
            }
        }
    } while (std::next_permutation(choices.begin(), choices.end()));
    return 4;
}

Classes unresolved_classes(int m, int budget) {
    const int n4 = 1 << (2*m);
    Vec y(m);
    std::iota(y.begin(), y.end(), 0);
    std::array<int, 5> stages{};
    std::vector<uint8_t> covered(n4), dp(n4), next(n4), additional(n4);
    Classes result;
    int total = 0;
    do {
        if (canon_sym(y) != y) continue;
        int stage = coarse_certificate(y, budget);
        ++stages[stage];
        if (stage != 4) continue;
        int remaining;
        compute_fast_cov4(y, m, budget, 18, 0, covered, dp, next, remaining);
        if (!remaining) continue;
        compute_fast_cov4(y, m, budget, 0, 0, additional, dp, next, remaining);
        for (int state = 0; state < n4; ++state) if (!covered[state] && !additional[state]) {
            result[y].push_back(state);
            ++total;
        }
    } while (std::next_permutation(y.begin(), y.end()));
    std::cerr << "Coarse stages";
    for (int count : stages) std::cerr << ' ' << count;
    std::cerr << "; cases " << result.size() << "; class tuples " << total << '\n';
    return result;
}

struct Split {
    int seam, length, extra;
    TileKey left, right;
};

std::vector<Split> interval_splits(const Vec& y, int budget, std::set<TileKey>& keys) {
    const int m = int(y.size());
    std::vector<Split> choices;
    for (int s = 0; s < m; ++s) for (int p = 0; p < m; ++p) {
        Vec relative(m);
        for (int i = 0; i < m; ++i) relative[i] = (y[(i+s)%m] - s - p + 2*m) % m;
        for (int j = 1; j < m; ++j) {
            if (std::max(j,m-j) > 7 || *std::max_element(relative.begin(), relative.begin()+j) >= j) continue;
            Vec left(relative.begin(), relative.begin()+j), right(relative.begin()+j, relative.end());
            for (int& x : right) x -= j;
            for (int b = std::max(0,p-(m-j)); b <= std::min(j,p); ++b) {
                int d = p - b;
                int extra = 3*(b*(m-j-d) + d*(j-b));
                if (extra > budget) continue;
                register_key_recursive(left,b,keys);
                register_key_recursive(right,d,keys);
                choices.push_back({s,j,extra,{left,b},{right,d}});
            }
        }
    }
    return choices;
}

void update_prices(const SeedTile& tile, Prices& prices) {
    check_seed_tile(tile);
    const int k = int(tile.sigma.size())/3;
    assert(3*k == int(tile.sigma.size()) && tile.e%3 == 0);
    Vec v(k);
    int code = 0;
    for (int i = k-1; i >= 0; --i) {
        v[i] = tile.sigma[3*i]/3;
        Perm3 order{};
        for (int j = 0; j < 3; ++j) {
            assert(tile.sigma[3*i+j]/3 == v[i]);
            order[j] = tile.sigma[3*i+j]%3;
        }
        auto it = std::find(UNITS.begin(), UNITS.end(), order);
        assert(it != UNITS.end());
        code = 6*code + int(it-UNITS.begin());
    }
    auto found = prices.find({v,tile.e/3});
    if (found != prices.end()) {
        int length = int(tile.front.size() + tile.back.size());
        if (length < found->second[code]) found->second[code] = uint8_t(length);
    }
}

Prices block_prices(const std::set<TileKey>& keys, const char* certificate) {
    Prices prices;
    for (const auto& key : keys) compute_base_local(key.first, key.second, prices[key]);
    std::ifstream input(certificate);
    if (!input) throw std::runtime_error("Cannot open eleven-bin seed words");
    std::string line;
    int seeds = 0;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        int n,e,front,back;
        if (!(row >> n >> e >> front >> back) || n<6 || n>21 || front<0 || back<0)
            throw std::runtime_error("Invalid seed header");
        SeedTile tile{Vec(n), e, Vec(front), Vec(back)};
        for (Vec* values : {&tile.sigma,&tile.front,&tile.back})
            for (int& x : *values) if (!(row >> x)) throw std::runtime_error("Incomplete seed");
        std::string extra;
        if (row >> extra) throw std::runtime_error("Unexpected seed field");
        for (const auto& image : klein4_equivalents(tile)) update_prices(image, prices);
        ++seeds;
    }
    assert(seeds == 6829);
    for (int k = 4; k <= 7; ++k) for (const auto& item : prices)
        if (int(item.first.first.size()) == k) propagate_composites_one(item.first.first, item.first.second, prices);
    return prices;
}

int code_at(const Vec& u, int start, int length) {
    int code = 0;
    for (int j = length-1; j >= 0; --j) code = 6*code + u[(start+j)%u.size()];
    return code;
}

void verify(int m, const char* certificate) {
    const int budget = (9*m*m/4+4)/3;
    init_and_verify_local_tables();
    auto classes = unresolved_classes(m, budget);
    std::map<Vec,std::vector<Split>> by_order;
    std::set<TileKey> keys;
    for (const auto& item : classes) by_order[item.first] = interval_splits(item.first,budget,keys);
    auto prices = block_prices(keys,certificate);
    struct Test { int seam, length, extra; const std::vector<uint8_t>* left; const std::vector<uint8_t>* right; };
    int tested = 0, left = 0;
    for (const auto& entry : classes) {
        const Vec& y = entry.first;
        std::vector<Test> tests;
        for (const auto& s : by_order.at(y))
            tests.push_back({s.seam,s.length,s.extra,&prices.at(s.left),&prices.at(s.right)});
        std::sort(tests.begin(),tests.end(),[](const Test& a,const Test& b){return a.extra < b.extra;});
        Vec u(m);
        for (int state : entry.second) {
            auto expand = [&](auto& search, int pos) -> void {
                if (pos < m) {
                    int type = (state >> (2*pos)) & 3;
                    for (int x = 0; x < 6; ++x) if (CLS_OF[x] == type) {
                        u[pos] = x;
                        search(search,pos+1);
                    }
                    return;
                }
                ++tested;
                for (const Test& t : tests) {
                    int a = code_at(u,t.seam,t.length), b = code_at(u,t.seam+t.length,m-t.length);
                    if (t.extra + (*t.left)[a] + (*t.right)[b] <= budget) return;
                }
                ++left;
                for (int i = 0; i < m; ++i) for (int j : UNITS[u[i]]) std::cout << 3*y[i]+j << ' ';
                std::cout << '\n';
            };
            expand(expand,0);
        }
    }
    std::cerr << "Local keys " << keys.size() << "; labeled tuples " << tested << "; physical terminals " << left << '\n';
}
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int m = std::stoi(argv[1]);
    if (m < 7 || m > 9) return 2;
    verify(m,argv[2]);
}
