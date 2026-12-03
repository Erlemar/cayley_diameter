// Verify an integer mean-one potential, isolate its critical period, and find
// the least deficit for nonperiodic closed walks through that period by length residue.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using Id = std::uint32_t;
using Key = std::uint64_t;
constexpr Id none = std::numeric_limits<Id>::max();
constexpr Key infinity = std::numeric_limits<Key>::max();

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

Key code(const std::string& word, std::size_t length) {
    require(word.size() == length, "Incorrect word length");
    Key result = 0;
    for (char c : word) {
        require(c >= '0' && c <= '5', "Unknown alphabet symbol");
        result = (result << 3) | unsigned(c - '0');
    }
    return result;
}

struct Vertex {
    std::array<Id, 6> next{none, none, none, none, none, none};
    Key word = 0;
    int potential = 0;
    unsigned char digit = 0;
    bool has_potential = false;
};

struct Graph {
    std::vector<Vertex> vertices;
    std::vector<Id> cycle;
    std::vector<int> phase, cycle_digit;
    std::uint64_t edges = 0, tight = 0;

    Graph(int width, const std::string& period, const char* windows, const char* potential,
          std::uint64_t expected_edges, Id expected_vertices) {
        require(width >= 2 && width <= 20 && !period.empty(), "Invalid dimensions");
        code(period, period.size());
        std::unordered_map<Key, Id> index;
        index.reserve(expected_vertices);
        vertices.reserve(expected_vertices);
        auto vertex = [&](Key key) {
            auto [it, inserted] = index.emplace(key, Id(vertices.size()));
            if (inserted) {
                require(vertices.size() < expected_vertices, "Too many vertices");
                vertices.emplace_back();
                vertices.back().word = key;
                vertices.back().digit = key & 7;
            }
            return it->second;
        };
        std::ifstream in(windows);
        require(bool(in), "Cannot open windows");
        const Key mask = (Key(1) << (3*(width-1))) - 1;
        std::string word;
        while (in >> word) {
            Key k = code(word, width);
            Id u = vertex(k >> 3), v = vertex(k & mask);
            Id& to = vertices[u].next[k & 7];
            require(to == none, "Repeated window");
            to = v;
            ++edges;
        }
        require(in.eof() && edges == expected_edges && vertices.size() == expected_vertices,
                "Unexpected graph census");
        std::ifstream h(potential);
        require(bool(h), "Cannot open potential");
        while (h >> word) {
            int value;
            require(bool(h >> value) && value >= -1000000 && value <= 1000000, "Invalid potential value");
            Vertex& v = vertices.at(index.at(code(word, width-1)));
            require(!v.has_potential, "Repeated potential vertex");
            v.has_potential = true;
            v.potential = value;
        }
        require(h.eof(), "Cannot read potential");
        for (Id u = 0; u < vertices.size(); ++u) {
            for (int d = 0; d < 6; ++d) {
                if (vertices[u].next[d] == none) continue;
                int s = slack(u, d);
                require(s >= 0, "Violated potential inequality");
                tight += (s == 0);
            }
        }
        std::string repeated = period;
        while (repeated.size() < period.size()+width) repeated += period;
        phase.assign(vertices.size(), -1);
        for (std::size_t i = 0; i < period.size(); ++i) {
            Id v = index.at(code(repeated.substr(i, width-1), width-1));
            require(phase[v] == -1, "Prescribed period is not simple");
            phase[v] = int(i);
            cycle.push_back(v);
            cycle_digit.push_back(repeated[i+width-1]-'0');
        }
        for (std::size_t i = 0; i < cycle.size(); ++i) {
            Id v = cycle[i];
            int d = cycle_digit[i];
            require(vertices[v].next[d] == cycle[(i+1)%cycle.size()] && slack(v,d) == 0,
                    "Prescribed critical edge absent");
        }
    }

    int slack(Id u, int digit) const {
        return vertices[vertices[u].next[digit]].potential - vertices[u].potential + 1 - digit%3;
    }

    // Contract exactly the prescribed cycle. Every remaining tight edge has
    // weight one for the count of edges outside the period.
    unsigned longest_tight_path() const {
        Id root = cycle[0];
        auto target = [&](Id u) { return phase[u] < 0 ? u : root; };
        auto visit = [&](Id v, auto action) {
            for (int d = 0; d < 6; ++d) {
                Id w = vertices[v].next[d];
                if (w == none || slack(v,d) != 0) continue;
                if (phase[v] >= 0 && d == cycle_digit[phase[v]]) continue;
                action(target(w));
            }
        };
        std::vector<unsigned> incoming(vertices.size()), length(vertices.size());
        for (Id u = 0; u < vertices.size(); ++u) visit(u, [&](Id v) { ++incoming[v]; });
        std::vector<Id> queue;
        for (Id u = 0; u < vertices.size(); ++u)
            if (target(u) == u && incoming[u] == 0) queue.push_back(u);
        for (std::size_t i = 0; i < queue.size(); ++i) {
            Id u = queue[i];
            auto update = [&](Id v) {
                length[v] = std::max(length[v], length[u]+1);
                if (--incoming[v] == 0) queue.push_back(v);
            };
            if (u == root) for (Id phase_vertex : cycle) visit(phase_vertex, update);
            else visit(u, update);
        }
        require(queue.size()+cycle.size()-1 == vertices.size(), "Another tight cycle survives contraction");
        return *std::max_element(length.begin(), length.end());
    }

    // Lexicographic shortest paths, first in total integral slack, then in
    // ordinary length. Seed every possible first departure from the pure period.
    void detours() const {
        const unsigned p = cycle.size();
        require(std::uint64_t(vertices.size())*p+2*p < none, "Product graph too large");
        const Id states = Id(vertices.size()*p);
        std::vector<Key> best(states, infinity);
        std::vector<Id> previous(states, none);
        std::unordered_map<Id, unsigned> seed_phase;
        using Item = std::pair<Key, Id>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
        auto relax = [&](Id state, Key weight, Id parent) {
            if (weight >= best[state]) return false;
            best[state] = weight;
            previous[state] = parent;
            heap.emplace(weight, state);
            return true;
        };
        for (unsigned i = 0; i < p; ++i) {
            Id u = cycle[i];
            for (int d = 0; d < 6; ++d) {
                Id v = vertices[u].next[d];
                if (d == cycle_digit[i] || v == none) continue;
                Id state = v*p+(i+1)%p;
                if (relax(state, (Key(slack(u,d)) << 32) + i+1, none)) seed_phase[state] = i;
            }
        }
        unsigned finished = 0;
        while (!heap.empty() && finished < p) {
            auto [weight, state] = heap.top();
            heap.pop();
            if (weight != best[state]) continue;
            Id u = state/p;
            unsigned r = state%p;
            if (u == cycle.front()) {
                ++finished;
                std::string witness;
                Id cursor = state;
                for (;;) {
                    witness += char('0'+vertices[cursor/p].digit);
                    if (previous[cursor] == none) break;
                    cursor = previous[cursor];
                }
                for (int i = int(seed_phase.at(cursor))-1; i >= 0; --i)
                    witness += char('0'+cycle_digit[i]);
                std::reverse(witness.begin(), witness.end());
                Id v = cycle.front();
                unsigned loss = 0;
                for (char c : witness) {
                    int d = c-'0';
                    require(vertices[v].next[d] != none, "Missing witness edge");
                    loss += slack(v,d);
                    v = vertices[v].next[d];
                }
                require(v == cycle.front() && witness.size() == Id(weight) && witness.size()%p == r &&
                        loss == (weight >> 32) && loss > 0, "Invalid detour witness");
                std::cout << "Residue " << r << " deficit " << loss << " length " << witness.size()
                          << " word " << witness << '\n';
            }
            for (int d = 0; d < 6; ++d) {
                Id v = vertices[u].next[d];
                if (v != none) relax(v*p+(r+1)%p, weight+(Key(slack(u,d)) << 32)+1, state);
            }
        }
        require(finished == p, "A residue has no nonperiodic return to the marked vertex");
    }
};

#ifndef WRAPPED4_TIGHT_DEFICIT_LIBRARY
int main(int argc, char** argv) {
    try {
        require(argc == 7, "Usage: deficit WIDTH PERIOD WINDOWS POTENTIAL EDGE_COUNT VERTEX_COUNT");
        unsigned long n = std::stoul(argv[6]);
        require(n > 0 && n < none, "Invalid vertex count");
        Graph graph(std::stoi(argv[1]), argv[2], argv[3], argv[4], std::stoull(argv[5]), Id(n));
        std::cout << "Edges " << graph.edges << " vertices " << n << " tight " << graph.tight
                  << " longest tight path outside the contracted cycle " << graph.longest_tight_path() << std::endl;
        graph.detours();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
#endif
