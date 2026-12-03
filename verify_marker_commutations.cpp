// Worst insertion cost after reordering commuting turns on the twenty-site circle.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
constexpr int sites = 20;
using Cells = std::uint64_t;

struct Rectangle {
    int width, height, empty, full;
    std::vector<Cells> cells;
    std::map<Cells, int> index;
    std::vector<std::array<int, sites>> advance;
    std::vector<int> needed;

    Rectangle(int winding, int rows) : width(winding + rows), height(rows) {
        if (width * height >= 64)
            throw std::runtime_error("The rectangle must fit in one word");
        enumerate(0, width, 0);
        empty = index.at(0);
        full = index.at((Cells{1} << (width * height)) - 1);
        advance.resize(cells.size());
        needed.assign(cells.size(), width * height + 1);
        needed[full] = 0;
        for (int i = int(cells.size()) - 1; i >= 0; --i) {
            std::array<Cells, sites> next;
            next.fill(cells[i]);
            for (int y = 0; y < height; ++y)
                for (int x = 0; x < width; ++x) {
                    Cells cell = Cells{1} << (y * width + x);
                    if ((cells[i] & cell) || (x && !(cells[i] & (cell >> 1))) ||
                        (y && !(cells[i] & (cell >> width))))
                        continue;
                    for (int j : {1, 2, 3})
                        next[(3 * (x - y) - j + 5 * sites) % sites] |= cell;
                }
            for (int start = 0; start < sites; ++start) {
                int child = advance[i][start] = index.at(next[start]);
                if (child != i)
                    needed[i] = std::min(needed[i], 1 + needed[child]);
            }
        }
    }

    void enumerate(int row, int maximum, Cells shape) {
        if (row == height) {
            index.emplace(shape, cells.size());
            cells.push_back(shape);
            return;
        }
        for (int size = 0; size <= maximum; ++size)
            enumerate(row + 1, size, shape | (((Cells{1} << size) - 1) << (row * width)));
    }
};

struct Search {
    Rectangle grid;
    int limit;
    std::array<int, sites> commutes{};
    std::unordered_map<std::string, std::vector<int>> cache;
    std::uint64_t nodes = 0, tests = 0;

    Search(int winding, int height, int length) : grid(winding, height), limit(length) {
        for (int i = 0; i < sites; ++i)
            for (int j = 0; j < sites; ++j) {
                int d = (i - j + sites) % sites;
                if (4 <= d && d <= sites - 4)
                    commutes[i] |= 1 << j;
            }
    }

    void keep_minimal(std::vector<int> &current, int id) const {
        Cells m = grid.cells[id];
        for (int j : current)
            if ((m & grid.cells[j]) == grid.cells[j])
                return;
        current.erase(std::remove_if(current.begin(), current.end(), [&](int j) {
            return (m & grid.cells[j]) == m;
        }), current.end());
        current.push_back(id);
    }

    // The empty list certifies a reordering that will miss the full rectangle
    // under any suffix of the available length.
    const std::vector<int> &prefix(const std::string &word) {
        auto hit = cache.find(word);
        if (hit != cache.end())
            return hit->second;
        ++tests;
        if (word.empty())
            return cache.emplace(word, std::vector<int>{grid.empty}).first->second;
        int remaining = limit - int(word.size()), literal = grid.empty;
        for (unsigned char move : word)
            literal = grid.advance[literal][move];
        std::vector<int> result;
        if (grid.needed[literal] <= remaining) {
            int seen = 0;
            for (int j = int(word.size()) - 1; j >= 0; --j) {
                int v = word[j];
                bool can_finish = (seen & ~commutes[v]) == 0;
                seen |= 1 << v;
                if (!can_finish)
                    continue;
                std::string shorter = word;
                shorter.erase(j, 1);
                const auto &prior = prefix(shorter);
                bool safe = prior.empty();
                for (int x : prior) {
                    int y = grid.advance[x][v];
                    if (grid.needed[y] > remaining) {
                        safe = true;
                        break;
                    }
                    keep_minimal(result, y);
                }
                if (safe) {
                    result.clear();
                    break;
                }
            }
        }
        return cache.emplace(word, std::move(result)).first->second;
    }

    bool extend(std::string &word, int forbidden) {
        ++nodes;
        if (int(word.size()) == limit)
            return true;
        const auto &prior = prefix(word);
        int left = limit - int(word.size()) - 1;
        for (int i = 0; i < sites; ++i) {
            if ((forbidden & (1 << i)) || std::any_of(prior.begin(), prior.end(), [&](int x) {
                    return grid.needed[grid.advance[x][i]] > left;
                }))
                continue;
            word.push_back(char(i));
            if (!prefix(word).empty() && extend(word, (forbidden | ((1 << i) - 1)) & commutes[i]))
                return true;
            word.pop_back();
        }
        return false;
    }

    bool obstruction(std::string &word) {
        for (int i = 0; i < sites; ++i) {
            word.assign(1, char(i));
            if (!prefix(word).empty() && extend(word, ((1 << i) - 1) & commutes[i]))
                return true;
            cache.clear();
        }
        return false;
    }
};
} // namespace

int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    int s = std::stoi(argv[1]), h = std::stoi(argv[2]), length = std::stoi(argv[3]);
    if (s < 0 || h < 1 || s > 20 || h > 7 || length < 1 || length > 38)
        return 2;
    Search search(s, h, length);
    std::string word;
    bool found = search.obstruction(word);
    std::cout << "Winding " << s << " height " << h << " length " << length << " nodes "
              << search.nodes << " prefixes " << search.tests << " obstruction " << found << '\n';
    if (found) {
        std::cout << "Starts";
        for (unsigned char v : word) std::cout << ' ' << int(v);
        std::cout << '\n';
    }
}
