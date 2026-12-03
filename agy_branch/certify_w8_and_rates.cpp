// Unified C++17 certifier and automaton-rate prover for the upgraded wrapped 4-cycle diameter bounds.
// Compile from workspace root:
//   clang++ -O3 -std=c++17 -pthread -I. new_diameter_results/certify_w8_and_rates.cpp -o /tmp/certify_w8_and_rates
//
// Modes:
//   1. build-packet0 <out_packet0_bin>
//   2. build-w8 <packet0_bin> <out_w8_bin>
//   3. certify-long-rules <packet0_bin> <rules_txt>
//   4. verify-3phase <w8_bin>
//   5. verify-1phase <w8_bin> <rules_txt>

#include "stable_order_rules.hpp"
#include "two_cut_census.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

std::int64_t inversions(const Order& p) {
    std::int64_t r = 0;
    for (int j = 0; j < int(p.size()); ++j)
        for (int i = 0; i < j; ++i) r += p[i] > p[j];
    return r;
}

Order inverse_perm(const Order& p) {
    Order q(p.size());
    for (int i = 0; i < int(p.size()); ++i) q[p[i]] = i;
    return q;
}

void turn(Order& a, int letter) {
    int i = std::abs(letter) - 1;
    std::rotate(a.begin() + i, a.begin() + i + (letter > 0 ? 1 : 3), a.begin() + i + 4);
}

int residual_waste(int d) {
    const int w[3] = {0, 14, 10};
    return w[d % 3];
}

struct FastCertifier {
    Census graph{12};
    std::vector<unsigned char> distance;

    explicit FastCertifier(const std::string& path) : distance(graph.total) {
        std::ifstream f(path, std::ios::binary);
        if (!f) throw std::runtime_error("cannot open packet0 table: " + path);
        f.read(reinterpret_cast<char*>(distance.data()), distance.size());
        if (!f) throw std::runtime_error("incomplete packet0 table: " + path);
    }

    Order pad(const Order& p, int left) const {
        Order q(12);
        std::iota(q.begin(), q.end(), 0);
        for (int i = 0; i < int(p.size()); ++i) q[left + i] = left + p[i];
        return q;
    }

    bool local(const Order& p, int budget) const {
        if (p.empty()) return true;
        int spare = 12 - int(p.size());
        std::int64_t bound = inversions(p) + budget;
        for (int left = 0; left <= spare; ++left)
            if (3 * int(distance[graph.encode(pad(p, left))]) > bound) return false;
        return true;
    }

    bool peel(const Order& original, int budget) const {
        int lo = 0, hi = original.size();
        while (lo < hi && original[lo] == lo) ++lo;
        while (lo < hi && original[hi - 1] == hi - 1) --hi;
        Order p(original.begin() + lo, original.begin() + hi);
        for (int& v : p) v -= lo;
        int n = p.size();
        if (n <= 12) return local(p, budget);
        for (bool inv : {false, true}) {
            Order q = inv ? inverse_perm(p) : p;
            for (int target : {0, n - 1}) {
                int i = std::find(q.begin(), q.end(), target) - q.begin();
                int waste = residual_waste(std::abs(i - target));
                if (waste > budget) continue;
                Order child;
                for (int v : q) if (v != target) child.push_back(v - (target == 0));
                if (peel(child, budget - waste)) return true;
            }
        }
        return false;
    }

    bool terminal(const Order& p, int budget, int steps) const {
        if (peel(p, budget)) return true;
        if (!steps) return false;
        for (bool inv : {false, true}) {
            Order q = inv ? inverse_perm(p) : p;
            for (int i = 0; i + 4 <= int(q.size()); ++i)
                for (int s : {1, -1}) {
                    int pivot = i + (s > 0 ? 0 : 3), crossed = 0;
                    for (int j = i; j < i + 4; ++j)
                        if (j != pivot) crossed += (s > 0 ? q[pivot] > q[j] : q[pivot] < q[j]);
                    int waste = 6 - 2 * crossed;
                    if (waste > budget) continue;
                    Order child = q;
                    turn(child, s * (i + 1));
                    if (terminal(child, budget - waste, steps - 1)) return true;
                }
        }
        return false;
    }
};

Order terminal_order(const Order& order, int code) {
    const int k = order.size();
    std::array<int, 14> residue{}, gaps{};
    for (int i = 0; i < k; ++i) { residue[i] = code % 3; code /= 3; }
    int following = 0, size = k;
    for (int i = k - 1; i >= 0; --i) {
        int smaller = 0;
        for (int j = i + 1; j < k; ++j) smaller += order[j] < order[i];
        int suffix = (residue[order[i]] - smaller + 3 * k) % 3;
        gaps[i] = (suffix - following + 3) % 3;
        following = suffix;
        size += gaps[i];
    }
    Order result;
    int blank = 0;
    for (int i = 0; i < k; ++i) {
        result.push_back(size - k + order[i]);
        for (int j = 0; j < gaps[i]; ++j) result.push_back(blank++);
    }
    return result;
}

void gen_matching_orders(int k, int bmask, std::vector<Order>& out) {
    std::vector<int> pi(k, -1);
    uint32_t used = 0;
    auto dfs = [&](auto& self, int t) -> void {
        if (t == k) {
            Order ord(k);
            for (int i = 0; i < k; ++i) ord[pi[i]] = k - 1 - i;
            out.push_back(std::move(ord));
            return;
        }
        int need_desc = (t > 0) ? ((bmask >> (k - 1 - t)) & 1) : -1;
        for (int v = 0; v < k; ++v) {
            if ((used >> v) & 1) continue;
            if (t > 0 && ((pi[t - 1] > v) != need_desc)) continue;
            used |= (1u << v);
            pi[t] = v;
            self(self, t + 1);
            used &= ~(1u << v);
        }
    };
    dfs(dfs, 0);
}

struct LongRule { std::string r_str, b_str; int excess; };

std::vector<LongRule> load_long_rules(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open rules file: " + path);
    std::vector<LongRule> rules;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        LongRule r;
        if (iss >> r.r_str >> r.b_str >> r.excess) rules.push_back(std::move(r));
    }
    return rules;
}

std::array<std::vector<std::vector<uint8_t>>, 9> load_w8(const std::string& path) {
    std::array<int, 9> pow3{1};
    for (int k = 1; k <= 8; ++k) pow3[k] = 3 * pow3[k - 1];
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open w8 table: " + path);
    std::array<std::vector<std::vector<uint8_t>>, 9> bit_cost;
    for (int k = 1; k <= 8; ++k) {
        bit_cost[k].assign(pow3[k], std::vector<uint8_t>(1 << (k - 1)));
        for (int code = 0; code < pow3[k]; ++code)
            in.read(reinterpret_cast<char*>(bit_cost[k][code].data()), bit_cost[k][code].size());
    }
    if (!in) throw std::runtime_error("incomplete w8 table: " + path);
    return bit_cost;
}

void cmd_build_packet0(const std::string& out_path) {
    Census graph(12);
    const std::uint64_t total = graph.total;
    std::vector<std::atomic<uint8_t>> dist(total);
    for (std::uint64_t i = 0; i < total; ++i) dist[i].store(255, std::memory_order_relaxed);

    Order id(12);
    std::iota(id.begin(), id.end(), 0);
    std::uint64_t root = graph.encode(id);
    dist[root].store(0, std::memory_order_relaxed);
    std::vector<std::uint64_t> frontier{root};

    const int threads = 10;
    for (int d = 0; !frontier.empty(); ++d) {
        std::vector<std::vector<std::uint64_t>> next_chunks(threads);
        std::vector<std::thread> pool;
        for (int th = 0; th < threads; ++th) {
            pool.emplace_back([&, th, d]() {
                std::size_t lo = frontier.size() * th / threads;
                std::size_t hi = frontier.size() * (th + 1) / threads;
                auto& local = next_chunks[th];
                for (std::size_t idx = lo; idx < hi; ++idx) {
                    Order p = graph.decode(frontier[idx]);
                    for (int i = 0; i + 4 <= 12; ++i) {
                        for (int s : {1, -1}) {
                            Order q = p;
                            turn(q, s * (i + 1));
                            std::uint64_t code = graph.encode(q);
                            uint8_t expected = 255;
                            if (dist[code].compare_exchange_strong(expected, uint8_t(d + 1), std::memory_order_relaxed))
                                local.push_back(code);
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
        std::size_t next_sz = 0;
        for (const auto& c : next_chunks) next_sz += c.size();
        frontier.clear();
        frontier.reserve(next_sz);
        for (auto& c : next_chunks) frontier.insert(frontier.end(), c.begin(), c.end());
        std::cout << "BFS depth " << d << ": " << frontier.size() << " next states\n";
    }

    std::vector<uint8_t> raw(total);
    for (std::uint64_t i = 0; i < total; ++i) raw[i] = dist[i].load(std::memory_order_relaxed);
    std::ofstream out(out_path, std::ios::binary);
    out.write(reinterpret_cast<const char*>(raw.data()), raw.size());
    std::cout << "Wrote " << total << " bytes to " << out_path << "\n";
}

void cmd_certify_long_rules(const std::string& packet0_path, const std::string& rules_path) {
    auto t0 = std::chrono::steady_clock::now();
    FastCertifier cert(packet0_path);
    auto rules = load_long_rules(rules_path);
    const int threads = 10;
    std::size_t total_orders = 0;

    for (const auto& lr : rules) {
        int k = lr.r_str.size();
        int code = 0, bmask = 0, sum = 0;
        for (int i = 0; i < k; ++i) {
            int r = lr.r_str[i] - '0';
            code = 3 * code + r;
            sum += r;
            if (i >= 1) bmask = 2 * bmask + (lr.b_str[i - 1] - '0');
        }
        if ((lr.excess - 2 * sum) % 6 != 0 || lr.excess < (2 * sum) % 6)
            throw std::runtime_error("parity mismatch in rule: " + lr.r_str);
        std::vector<Order> ords;
        gen_matching_orders(k, bmask, ords);
        total_orders += ords.size();

        std::atomic<bool> ok{true};
        std::vector<std::thread> pool;
        for (int th = 0; th < threads; ++th) {
            pool.emplace_back([&, th]() {
                std::size_t lo = ords.size() * th / threads;
                std::size_t hi = ords.size() * (th + 1) / threads;
                for (std::size_t idx = lo; idx < hi && ok.load(std::memory_order_relaxed); ++idx) {
                    Order q = terminal_order(ords[idx], code);
                    if (!cert.terminal(q, lr.excess, 2)) ok.store(false, std::memory_order_relaxed);
                }
            });
        }
        for (auto& th : pool) th.join();
        if (!ok.load()) throw std::runtime_error("rule failed certification: " + lr.r_str + " " + lr.b_str);
        std::cout << "Certified k=" << k << " " << lr.r_str << " " << lr.b_str << " <= " << lr.excess
                  << " across all " << ords.size() << " matching orders in S_" << k << "\n";
    }
    auto t1 = std::chrono::steady_clock::now();
    std::cout << "ALL " << rules.size() << " LONG RULES CERTIFIED (" << total_orders << " orders in "
              << std::chrono::duration<double>(t1 - t0).count() << "s)!\n";
}

void cmd_verify_3phase(const std::string& w8_path) {
    constexpr int phases = 3, width = 8;
    using History = std::array<int16_t, phases * width>;
    using Groups = std::vector<std::vector<History>>;

    auto bit_cost = load_w8(w8_path);
    std::array<int, 10> pow3{1};
    for (int k = 1; k <= 9; ++k) pow3[k] = 3 * pow3[k - 1];

    auto dominates = [](const History& upper, const History& lower) {
        int total = 0;
        for (int phase = 0; phase < phases; ++phase) {
            int shift = 10000;
            for (int j = phase * width; j < (phase + 1) * width; ++j)
                shift = std::min<int>(shift, upper[j] - lower[j]);
            total += shift;
        }
        return total >= 0;
    };
    auto retain = [&](std::vector<History>& group, const History& candidate) {
        for (const auto& old : group) if (dominates(old, candidate)) return;
        group.erase(std::remove_if(group.begin(), group.end(), [&](const History& old) {
            return dominates(candidate, old);
        }), group.end());
        group.push_back(candidate);
    };
    auto shift_code = [&](int word, int size, int phase) {
        int result = 0;
        for (int j = 0; j < size; ++j) {
            result += ((word % 3 + phase) % 3) * pow3[j];
            word /= 3;
        }
        return result;
    };
    auto canonicalize = [](Groups groups, int total_shift) {
        for (auto& group : groups) {
            for (auto& item : group) {
                int first = item[width - 1], second = item[2 * width - 1];
                for (int j = 0; j < width; ++j) {
                    item[j] -= first;
                    item[width + j] -= second;
                    item[2 * width + j] += first + second - total_shift;
                }
            }
            std::sort(group.begin(), group.end());
        }
        return groups;
    };

    const int suf3 = pow3[7], suf2 = 64, nstates = suf3 * suf2;
    std::vector<std::array<History, 128>> pre_price(3 * suf3);
    for (int word = 0; word < 3 * suf3; ++word)
        for (int b_word = 0; b_word < 128; ++b_word)
            for (int k = 1; k <= width; ++k) {
                int kmask = b_word & ((1 << (k - 1)) - 1);
                for (int phase = 0; phase < phases; ++phase)
                    pre_price[word][b_word][(phase + 1) * width - k] = bit_cost[k][shift_code(word, k, phase)][kmask];
            }

    Groups groups(nstates);
    History initial{};
    for (int phase = 0; phase < phases; ++phase)
        std::fill_n(initial.begin() + phase * width, width - 1, 1000);
    groups[0].push_back(initial);

    const int threads = 10;
    std::array<Groups, 7> ring_canon;
    for (int s = 1; s <= 65; ++s) {
        Groups next(nstates);
        std::vector<std::thread> pool;
        for (int h = 0; h < threads; ++h) {
            pool.emplace_back([&, s, h]() {
                int lo = nstates * h / threads, hi = nstates * (h + 1) / threads;
                for (int dst = lo; dst < hi; ++dst) {
                    int dst_r = dst >> 6, dst_b = dst & 63;
                    int r_new = dst_r % 3, r_low = dst_r / 3, b_new = dst_b & 1, b_low = dst_b >> 1;
                    if (s == 1 && b_new != 0) continue;
                    auto& dest_vec = next[dst];
                    for (int r_old = 0; r_old < 3; ++r_old) {
                        int r_suf = r_old * 729 + r_low, word = 3 * r_suf + r_new;
                        for (int b_old = 0; b_old < 2; ++b_old) {
                            int b_suf = (b_old << 5) | b_low, st = (r_suf << 6) | b_suf;
                            if (groups[st].empty()) continue;
                            const History& price = pre_price[word][(b_suf << 1) | b_new];
                            for (const auto& old : groups[st]) {
                                History advanced;
                                for (int phase = 0; phase < phases; ++phase) {
                                    int start = phase * width;
                                    int16_t best = 10000;
                                    for (int j = start; j < start + width; ++j)
                                        best = std::min<int16_t>(best, old[j] + price[j]);
                                    std::copy_n(old.begin() + start + 1, width - 1, advanced.begin() + start);
                                    advanced[start + width - 1] = best;
                                }
                                retain(dest_vec, advanced);
                            }
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();
        groups.swap(next);

        if (s >= 56) {
            int slot = s % 7;
            if (!ring_canon[slot].empty() && canonicalize(groups, 24) == ring_canon[slot]) {
                std::size_t tot = 0;
                for (const auto& g : groups) tot += g.size();
                std::cout << "PROVED 3-PHASE UNIVERSAL RATE 8/7 AT s0=" << (s - 7) << " -> s=" << s
                          << " (+24 on 3G across " << tot << " maximal histories)!\n";
                return;
            }
            ring_canon[slot] = canonicalize(groups, 0);
        }
    }
    throw std::runtime_error("3-phase invariance did not close by s=65");
}

void cmd_verify_1phase(const std::string& w8_path, const std::string& rules_path) {
    constexpr int MAXW = 12;
    using Hist = std::array<int16_t, MAXW>;
    auto bit_cost = load_w8(w8_path);
    auto long_rules = load_long_rules(rules_path);
    std::array<int, 13> pow3{1};
    for (int k = 1; k <= 12; ++k) pow3[k] = 3 * pow3[k - 1];

    int L1 = 0;
    for (int k = 1; k <= 8; ++k) {
        int nb = 1 << (k - 1);
        for (int b = 0; b < nb; ++b) {
            std::vector<int> opt(pow3[k], 10000);
            for (int u = 0; u < pow3[k]; ++u) {
                std::array<int, 9> r{}, dp{};
                int tmp = u;
                for (int i = k - 1; i >= 0; --i) { r[i] = tmp % 3; tmp /= 3; }
                for (int end = 1; end <= k; ++end) {
                    dp[end] = 10000;
                    for (int len = 1; len <= end; ++len) {
                        int sub_r = 0, sub_b = 0;
                        for (int i = end - len; i < end; ++i) {
                            sub_r = 3 * sub_r + r[i];
                            if (i > end - len) sub_b = 2 * sub_b + ((b >> (k - 1 - i)) & 1);
                        }
                        dp[end] = std::min(dp[end], dp[end - len] + int(bit_cost[len][sub_r][sub_b]));
                    }
                }
                opt[u] = dp[k];
            }
            for (int u = 0; u < pow3[k]; ++u)
                for (int pos = 0, p3 = 1; pos < k; ++pos, p3 *= 3) {
                    int dig = (u / p3) % 3;
                    for (int ndig = 0; ndig < 3; ++ndig)
                        if (ndig != dig) {
                            int v = u + (ndig - dig) * p3;
                            L1 = std::max({L1, opt[v] - opt[u], opt[v] - int(bit_cost[k][u][b])});
                        }
                }
        }
    }
    if (L1 != 16) throw std::runtime_error("unexpected L1");
    std::cout << "Verified exact residue-perturbation Lipschitz constant L1 = " << L1 << "\n";

    struct Node {
        std::array<int, 6> next;
        int fail = 0, depth = 0, r_word = 0, b_word = 0;
        Node() { next.fill(-1); }
    };
    std::vector<Node> nodes(1);
    auto ensure_path = [&](const std::vector<int>& syms) {
        int cur = 0;
        for (int sym : syms) {
            if (nodes[cur].next[sym] < 0) {
                int id = nodes.size();
                nodes.emplace_back();
                nodes[id].depth = nodes[cur].depth + 1;
                nodes[id].r_word = (nodes[cur].r_word * 3 + (sym >> 1)) % pow3[8];
                nodes[id].b_word = ((nodes[cur].b_word << 1) | (sym & 1)) & 255;
                nodes[cur].next[sym] = id;
            }
            cur = nodes[cur].next[sym];
        }
        return cur;
    };
    std::vector<int> seq(7);
    auto build7 = [&](auto& self, int d) -> void {
        if (d == 7) { ensure_path(seq); return; }
        for (int sym = 0; sym < 6; ++sym) { seq[d] = sym; self(self, d + 1); }
    };
    build7(build7, 0);

    struct TR { int node, sym, k, excess; };
    std::vector<TR> trules;
    for (const auto& lr : long_rules) {
        int k = lr.r_str.size();
        for (int b0 : {0, 1}) {
            std::vector<int> pref(k - 1);
            for (int i = 0; i < k - 1; ++i)
                pref[i] = 2 * (lr.r_str[i] - '0') + (i == 0 ? b0 : (lr.b_str[i - 1] - '0'));
            int u = ensure_path(pref);
            trules.push_back({u, 2 * (lr.r_str[k - 1] - '0') + (lr.b_str[k - 2] - '0'), k, lr.excess});
        }
    }
    std::queue<int> q;
    for (int sym = 0; sym < 6; ++sym) {
        int v = nodes[0].next[sym];
        if (v >= 0) { nodes[v].fail = 0; q.push(v); } else nodes[0].next[sym] = 0;
    }
    std::vector<int> bfs;
    while (!q.empty()) {
        int u = q.front(); q.pop(); bfs.push_back(u);
        for (int sym = 0; sym < 6; ++sym) {
            int v = nodes[u].next[sym];
            if (v >= 0) { nodes[v].fail = nodes[nodes[u].fail].next[sym]; q.push(v); }
            else nodes[u].next[sym] = nodes[nodes[u].fail].next[sym];
        }
    }
    int nstates = nodes.size();
    std::vector<std::array<Hist, 6>> trans_price(nstates);
    for (int u = 0; u < nstates; ++u)
        for (int sym = 0; sym < 6; ++sym) {
            trans_price[u][sym].fill(10000);
            int d = nodes[u].depth + 1;
            int rw = nodes[u].r_word * 3 + (sym >> 1);
            int bw = (nodes[u].b_word << 1) | (sym & 1);
            for (int k = 1; k <= std::min(8, d); ++k)
                trans_price[u][sym][MAXW - k] = bit_cost[k][rw % pow3[k]][bw & ((1 << (k - 1)) - 1)];
        }
    for (const auto& tr : trules)
        trans_price[tr.node][tr.sym][MAXW - tr.k] = std::min<int16_t>(trans_price[tr.node][tr.sym][MAXW - tr.k], tr.excess);
    for (int u : bfs)
        for (int sym = 0; sym < 6; ++sym)
            for (int j = 0; j < MAXW; ++j)
                trans_price[u][sym][j] = std::min(trans_price[u][sym][j], trans_price[nodes[u].fail][sym][j]);

    struct Edge { int src; uint8_t sym; };
    std::vector<std::vector<Edge>> rev_adj(nstates);
    for (int u = 0; u < nstates; ++u)
        for (uint8_t sym = 0; sym < 6; ++sym)
            rev_adj[nodes[u].next[sym]].push_back({u, sym});

    const int S_MAX = 65, threads = 10;
    std::vector<std::vector<std::vector<Hist>>> layers(S_MAX + 1);
    layers[0].resize(nstates);
    Hist init_h; init_h.fill(10000); init_h[MAXW - 1] = 0;
    layers[0][0].push_back(init_h);
    auto dom = [](const Hist& u, const Hist& l) {
        for (int i = 0; i < MAXW; ++i) if (u[i] < l[i]) return false;
        return true;
    };

    for (int s = 1; s <= S_MAX; ++s) {
        layers[s].resize(nstates);
        std::vector<std::thread> pool;
        for (int th = 0; th < threads; ++th) {
            pool.emplace_back([&, s, th]() {
                int lo = nstates * th / threads, hi = nstates * (th + 1) / threads;
                for (int dst = lo; dst < hi; ++dst) {
                    auto& grp = layers[s][dst];
                    for (const auto& e : rev_adj[dst]) {
                        if (s == 1 && (e.sym & 1) != 0) continue;
                        for (const auto& old : layers[s - 1][e.src]) {
                            Hist v;
                            std::copy(old.begin() + 1, old.end(), v.begin());
                            int16_t best = 10000;
                            for (int j = 0; j < MAXW; ++j)
                                best = std::min<int16_t>(best, old[j] + trans_price[e.src][e.sym][j]);
                            v[MAXW - 1] = best;
                            bool skip = false;
                            for (const auto& o : grp) if (dom(o, v)) { skip = true; break; }
                            if (skip) continue;
                            grp.erase(std::remove_if(grp.begin(), grp.end(), [&](const Hist& o) { return dom(v, o); }), grp.end());
                            grp.push_back(v);
                        }
                    }
                    std::sort(grp.begin(), grp.end());
                }
            });
        }
        for (auto& th : pool) th.join();
        if (s >= 60) {
            bool eq = true;
            for (int st = 0; st < nstates && eq; ++st) {
                if (layers[s][st].size() != layers[s - 7][st].size()) { eq = false; break; }
                for (std::size_t i = 0; i < layers[s][st].size() && eq; ++i)
                    for (int j = 0; j < MAXW; ++j)
                        if (layers[s][st][i][j] != layers[s - 7][st][i][j] + 12) { eq = false; break; }
            }
            if (eq) {
                std::cout << "PROVED 1-PHASE UNIVERSAL RATE 12/7 AT s0=" << (s - 7) << " -> s=" << s << " (+12)!\n";
                return;
            }
        }
    }
    throw std::runtime_error("1-phase invariance did not close by s=65");
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: certify_w8_and_rates <mode> [args...]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "build-packet0" && argc == 3) cmd_build_packet0(argv[2]);
    else if (mode == "certify-long-rules" && argc == 4) cmd_certify_long_rules(argv[2], argv[3]);
    else if (mode == "verify-3phase" && argc == 3) cmd_verify_3phase(argv[2]);
    else if (mode == "verify-1phase" && argc == 4) cmd_verify_1phase(argv[2], argv[3]);
    else {
        std::cerr << "Invalid mode or argument count.\n";
        return 1;
    }
    return 0;
}
