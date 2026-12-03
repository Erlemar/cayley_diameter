#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using WordCode = std::uint64_t;
using Integers = std::vector<int>;
std::array<std::unordered_map<WordCode, int>, 13> prices;
constexpr int infinite = 10000;
int bitCount(unsigned x) { return __builtin_popcount(x); }
int rectangleExcess(int q, int k) {
    int a = q * k;
    return 2 * (a % 3) + ((q == 1 || k == 1) ? 6 * ((a % 3) != 0) + 6 * (a == 1) : 0);
}
int tileExcess(int q, WordCode code) {
    if (q == 1)
        return -(1 + int(code));
    auto it = prices[q].find(code);
    return it == prices[q].end() ? infinite : it->second;
}
// For each positive mark, the gap counts block positions through the next mark.
// An unfixed gap may grow by any multiple of six. A successful certificate
// returns only the gaps whose enlargement could invalidate that certificate.
struct Census {
    int weight, markCount, shard = 0, shards = 1;
    std::array<int, 13> weights{}, gaps{}, symbols{};
    WordCode bases = 0, examined = 0, tripleProofs = 0, chartProofs = 0, smallSizes = 0, open = 0,
             multipleOfThree = 0;
    int certifyExtensions(int m, const Integers &pos, const Integers &K, int variable, bool &certified) {
        const int budget = weight * weight / 4 + 4;
        int mask = variable;
        certified = false;
        std::array<int, 4> quotas =
            m % 3 == 1 ? std::array<int, 4>{4, 7, 1, 10} : std::array<int, 4>{5, 8, 11, 0};
        for (int j0 = 0; j0 < markCount; ++j0)
            for (int q : quotas) {
                if (!q || q > m)
                    continue;
                for (int p = 0; p < q; ++p) {
                    int s = (pos[j0] - p + m) % m, e = 0;
                    WordCode code = 0;
                    for (int a = 0; a < q; ++a) {
                        int x = K[(s + a) % m];
                        code = 16 * code + x;
                        e += x;
                    }
                    int E = tileExcess(q, code) + (q == m ? 0 : rectangleExcess(q, m - q + weight - e));
                    if (E >= infinite)
                        continue;
                    // In the complementary line the group index is the zero-based
                    // index of a triple. Equal triple indices may be counted twice:
                    // the extra subtraction for a marked group cancels the artificial
                    // odd empty string. Only the endpoint and index parities remain.
                    int bulk = weight - e, first = -1, last = -1, loss = 0, internalGaps = 0;
                    int idx = std::lower_bound(pos.begin(), pos.end(), s) - pos.begin();
                    int previousMark = -1;
                    for (int v = 0; v < markCount; ++v) {
                        int i = (v + idx) % markCount, loc = (pos[i] - s + m) % m;
                        if (loc < q) {
                            if (previousMark >= 0)
                                internalGaps |= 1 << previousMark;
                            previousMark = i;
                        } else {
                            int parity = ((loc - q) / 3) & 1;
                            if (first < 0)
                                first = parity;
                            else
                                loss += parity != last;
                            last = parity;
                        }
                    }
                    if (bulk) {
                        if (first < 0)
                            throw std::runtime_error("Missing mark in complement");
                        loss += first == 0;
                        loss += last == (((m - q) / 3 - 1) & 1);
                        E += 3 * (bulk + 1 - loss);
                    } else
                        E += 3 * (((m - q) / 3) & 1);
                    if (E > budget)
                        continue;
                    int need = variable & internalGaps;
                    if (!need) {
                        certified = true;
                        ++tripleProofs;
                        return 0;
                    }
                    if (!certified || bitCount(need) < bitCount(mask)) {
                        mask = need;
                        certified = true;
                    }
                }
            }
        if (certified) {
            ++tripleProofs;
            return mask;
        }
        // If the triple estimate fails, try all possible boundary positions
        // and reconstruct an actual tiling with one irregular chart.
        std::vector<std::array<int, 13>> pre(2 * m);
        for (int i = 0; i < 2 * m; ++i) {
            pre[i].fill(infinite);
            int e = 0;
            WordCode code = 0;
            for (int q = 1; q <= std::min(12, m); ++q) {
                int x = K[(i + q - 1) % m];
                e += x;
                code = code * 16 + x;
                if (q % 3 == 0)
                    pre[i][q] = tileExcess(q, code);
                else if (q % 3 == m % 3 && q != 2)
                    pre[i][q] =
                        tileExcess(q, code) + (q == m ? 0 : rectangleExcess(q, m - q + weight - e));
            }
        }
        Integers gap(m);
        for (int i = 0; i < markCount; ++i)
            for (int k = 1; k <= gaps[i]; ++k)
                gap[(pos[i] + k) % m] = i;
        for (int start = 0; start < std::min(m, 12); ++start) {
            std::vector<std::array<int, 2>> v(m + 1, {infinite, infinite}), prev(m + 1, {0, 0});
            v[0][0] = 0;
            for (int p = 0; p < m; ++p)
                for (int q = 1; q <= std::min(m - p, 12); ++q) {
                    int c = pre[start + p][q], irr = q % 3 != 0;
                    if (c >= infinite)
                        continue;
                    for (int h = 0; h + irr <= 1; ++h)
                        if (v[p][h] < infinite && v[p][h] + c < v[p + q][h + irr]) {
                            v[p + q][h + irr] = v[p][h] + c;
                            prev[p + q][h + irr] = q;
                        }
                }
            if (v[m][1] > budget)
                continue;
            int need = variable;
            for (int p = m, h = 1; p;) {
                need &= ~(1 << gap[(p + start) % m]);
                int q = prev[p][h];
                if (!q)
                    throw std::runtime_error("Missing tile");
                h -= q % 3 != 0;
                p -= q;
            }
            if (!certified || bitCount(need) < bitCount(mask)) {
                mask = need;
                certified = true;
            }
            if (!mask)
                break;
        }
        if (certified)
            ++chartProofs;
        return mask;
    }
    void checkExtensions(int variable) {
        ++examined;
        int m = 0;
        Integers P;
        for (int i = 0; i < markCount; ++i) {
            P.push_back(m);
            m += gaps[i];
            if (gaps[i] >= 12)
                variable &= ~(1 << i);
        }
        if (m % 3 == 0) {
            ++multipleOfThree;
            return;
        }
        Integers K(m, 0);
        for (int i = 0; i < markCount; ++i)
            K[P[i]] = weights[i];
        bool certified = false;
        int sensitiveGaps = certifyExtensions(m, P, K, variable, certified);
        if (!certified) {
            if (2 * m + weight <= 20) {
                ++smallSizes;
                sensitiveGaps = variable;
            } else {
                ++open;
                if (open <= 15) {
                    std::cout << "Open " << weight;
                    for (int i = 0; i < markCount; ++i)
                        std::cout << ' ' << weights[i] << ',' << gaps[i];
                    std::cout << std::endl;
                }
                return;
            }
        }
        // Partition the remaining completions by their first enlarged
        // sensitive gap. Earlier sensitive gaps are then frozen.
        for (int i = 0; i < markCount; ++i)
            if (sensitiveGaps & (1 << i)) {
                gaps[i] += 6;
                checkExtensions(variable);
                gaps[i] -= 6;
                variable &= ~(1 << i);
            }
    }
    // Lexicographically least words of length markCount in their rotation orbit, as powers of Lyndon
    // words.
    void necklaces(int i, int period, int assignedWeight) {
        if (i > markCount) {
            if (markCount % period || assignedWeight != weight)
                return;
            ++bases;
            if ((bases - 1) % shards != shard)
                return;
            for (int l = 0; l < markCount; ++l) {
                weights[l] = symbols[l + 1] / 6 + 1;
                gaps[l] = symbols[l + 1] % 6 + 1;
            }
            checkExtensions((1 << markCount) - 1);
            return;
        }
        int first = symbols[i - period], last = 6 * (weight - assignedWeight - markCount + i) - 1;
        for (int a = first; a <= last; ++a) {
            symbols[i] = a;
            int used = assignedWeight + a / 6 + 1;
            if (used + markCount - i > weight)
                break;
            necklaces(i + 1, a == first ? period : i, used);
        }
    }
    void run() {
        for (markCount = 1; markCount <= weight; ++markCount) {
            symbols.fill(0);
            necklaces(1, 1, 0);
        }
    }
};
int main(int argc, char **argv) {
    if (argc != 3 && argc != 5)
        return 2;
    std::ifstream f(argv[1]);
    int q, e;
    WordCode code;
    while (f >> q >> code >> e) {
        if (q < 2 || q > 12 || !prices[q].emplace(code, e).second)
            return 2;
    }
    if (!f.eof() || prices[3].empty())
        return 2;
    Census c{};
    c.weight = std::stoi(argv[2]);
    if (argc == 5) {
        c.shard = std::stoi(argv[3]);
        c.shards = std::stoi(argv[4]);
    }
    if (c.weight < 1 || c.weight > 10 || c.shard < 0 || c.shard >= c.shards)
        return 2;
    c.run();
    std::cout << "Final " << c.weight << ' ' << c.shard << ' ' << c.shards << ' ' << c.bases << ' '
              << c.examined << ' ' << c.multipleOfThree << ' ' << c.tripleProofs << ' ' << c.chartProofs
              << ' ' << c.smallSizes << ' ' << c.open << std::endl;
}
