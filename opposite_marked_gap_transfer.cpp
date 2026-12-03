// Guarded partitions at three marked gaps, with a common discrepancy for the full circle.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
constexpr int low = -6, high = 9, count = high-low+1, inf = 63;
using Row = std::array<std::array<std::int8_t, 2>, count>;
using Edge = std::pair<std::string, std::string>;
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
Row empty_row() {
    Row row;
    for (auto& costs : row) costs = {inf, inf};
    return row;
}
int symbol(char c) {
    auto i = std::string("ABCM").find(c);
    require(i < 4, "unexpected chart letter");
    return static_cast<int>(i);
}
int swaps(const std::string& s) { return static_cast<int>(std::count(s.begin(), s.end(), 'A')); }
int runs(const std::string& s) {
    int total = 0;
    char previous = 'A';
    for (char c : s) {
        total += previous == 'A' && c != 'A';
        previous = c;
    }
    return total;
}
int residue(const std::string& s) {
    return static_cast<int>((std::count(s.begin(), s.end(), 'B') - std::count(s.begin(), s.end(), 'C') + 180) % 3);
}
int price(const Row& row, int discrepancy) {
    const auto& sides = row[discrepancy-low];
    return std::min(sides[0], sides[1]);
}
int parity_price(int upper, int swap_count) {
    if (upper == inf) return inf;
    return upper - (upper - 3*(swap_count%2) + 120)%6;
}

struct Tile { int length, delta, price, wide; };
struct Node {
    std::array<int,4> edge{-1,-1,-1,-1}, next{};
    std::vector<Tile> endings;
};
class Menus {
    std::vector<Node> trie{1};
    static constexpr int limit = 112;  // six paths of up to 17 letters plus their marks
    std::array<Row,limit+1> dp;
    std::array<int,limit+1> state{};
public:
    explicit Menus(const char* filename, int expected_rows=41336) {
        std::ifstream input(filename);
        require(bool(input), "missing validated chart summary");
        std::string word;
        int offset, charged, rows = 0;
        while (input >> word >> offset >> charged) {
            int at = 0, quota = 0;
            for (char c : word) {
                int k = symbol(c);
                quota += c == 'M' ? 0 : (c == 'B' ? 2 : 1);
                if (trie[at].edge[k] < 0) {
                    trie[at].edge[k] = static_cast<int>(trie.size());
                    trie.emplace_back();
                }
                at = trie[at].edge[k];
            }
            trie[at].endings.push_back({static_cast<int>(word.size()), offset-quota, charged, offset>=3});
            ++rows;
        }
        require(input.eof() && rows == expected_rows, "wrong number of guarded tiles");
        // On reaching a prefix, all its terminal suffixes are available as the last tile.
        std::vector<int> queue{0}, failure(trie.size());
        for (std::size_t j = 0; j < queue.size(); ++j) {
            int at = queue[j];
            for (int c = 0; c < 4; ++c) {
                int child = trie[at].edge[c];
                int fallback = at == 0 ? 0 : trie[failure[at]].next[c];
                trie[at].next[c] = child < 0 ? fallback : child;
                if (child < 0) continue;
                failure[child] = fallback;
                const auto& suffix = trie[fallback].endings;
                trie[child].endings.insert(trie[child].endings.end(), suffix.begin(), suffix.end());
                queue.push_back(child);
            }
        }
        dp[0] = empty_row();
        dp[0][-low][0] = 0;
    }
    const Row& append(int length, int c) {
        require(length < limit, "word exceeds the simple-path bound");
        int at = state[length+1] = trie[state[length]].next[c];
        auto& result = dp[length+1];
        result = empty_row();
        for (const auto& tile : trie[at].endings) {
            const auto& before = dp[length+1-tile.length];
            for (int k = std::max(0,-tile.delta); k < std::min(count,count-tile.delta); ++k) {
                for (int f = 0; f < 2; ++f) {
                    if (before[k][f] == inf) continue;
                    int cost = std::max(-15, before[k][f]+tile.price);
                    auto& best = result[k+tile.delta][f || tile.wide];
                    if (cost <= 21 && cost < best) best = static_cast<std::int8_t>(cost);
                }
            }
        }
        return result;
    }
    const Row& operator()(const std::string& word) {
        for (std::size_t i=0; i < word.size(); ++i) append(static_cast<int>(i), symbol(word[i]));
        return dp[word.size()];
    }
    bool circular(const std::string& word, int allowance) {
        for (bool start_with_mark : {true,false}) {
            for (std::size_t i=0; i<word.size(); ++i) {
                if ((word[i]=='M') != start_with_mark) continue;
                if ((*this)(word.substr(i)+word.substr(0,i))[3-low][1] <= allowance) return true;
            }
        }
        return false;
    }
};

bool join(const Row& a, const Row& b, int allowance) {
    for (int d=low; d<=high; ++d) {
        if (3-d<low || 3-d>high) continue;
        const auto& l = a[d-low];
        const auto& r = b[3-d-low];
        if (l[1] + std::min(r[0],r[1]) <= allowance || l[0]+r[1] <= allowance) return true;
    }
    return false;
}

template<class Visit>
void simple(Menus& menus, int length, int a, int b, unsigned visited, int r, int previous,
            std::string& gap, const Row& row, Visit& visit) {
    visit(gap, a, b, r, row);
    for (int k=0; k<3; ++k) {
        int na=(a+(k==0))%6, nb=(b+(k==1)+2*(k==2))%3;
        unsigned bit=1U<<(3*na+nb);
        if (visited & bit) continue;
        gap.push_back("ABC"[k]);
        const auto& next = menus.append(length,k);
        simple(menus,length+1,na,nb,visited|bit,r+(k!=0 && previous==0),k,gap,next,visit);
        gap.pop_back();
    }
}
template<class Visit>
void extensions(Menus& menus,const std::string& prefix,Visit visit) {
    std::string path;
    const auto& initial = menus(prefix);
    simple(menus,static_cast<int>(prefix.size()),0,0,1,0,0,path,initial,visit);
}

struct Graph {
    std::vector<Edge> high_wide, high_any;
};
Graph read_graph(Menus& menus, const char* path) {
    Graph graph;
    std::ifstream file(path);
    std::string a,b;
    int old_price, total=0, weak=0;
    while (file >> a >> b >> old_price) {
        if (a=="_") a.clear();
        if (b=="_") b.clear();
        ++total;
        require(runs(a)+runs(b)<=5,"old residual edge exceeds five runs");
        if (old_price==3) {
            require((swaps(a)+swaps(b))%2==1,"odd price on even gap pair");
            ++weak;
            continue;
        }
        require(old_price==6 || old_price==9 || old_price==inf,"unknown old price");
        require(runs(a)+runs(b)<=4,"old high edge exceeds four runs");
        graph.high_wide.emplace_back(a,b);
        if (price(menus("M"+a+"M"+b),1) > 3*((swaps(a)+swaps(b))%2))
            graph.high_any.emplace_back(a,b);
    }
    require(file.eof() && total==27971 && weak==27400,"old graph is incomplete");
    require(graph.high_wide.size()==571 && graph.high_any.size()==560,"unexpected high-edge counts");
    return graph;
}
void local_lemmas(Menus& menus, const Graph& graph) {
    std::array<int,7> hist{};
    extensions(menus,"M",[&](const std::string&,int,int,int r,const Row& row) {
        ++hist.at(r);
        if (r>=3) for (int d : {0,1})
            require(row[d-low][1] <= (r>=5 ? 0 : 6),"missing a marked singleton price");
    });
    require(hist==std::array<int,7>{6,144,1110,4080,9966,12352,6826},"incorrect simple gaps");
    int cases=0;
    for (const auto& left : graph.high_any) for (const auto& right : graph.high_any) {
        if (left.second!=right.first || runs(left.first)<3 || runs(right.second)<3) continue;
        std::string w="M"+left.first+"M"+left.second+"M"+right.second;
        require(menus(w)[2-low][1]<=-6,"one exceptional gap needs more charge");
        ++cases;
    }
    require(cases==32,"incorrect sandwich count");
    std::array<int,8> paths{}, above{};
    for (const auto& left : graph.high_wide) for (const auto& right : graph.high_wide) {
        if (left.second!=right.first) continue;
        int sum=runs(left.first)+runs(left.second)+runs(right.second);
        ++paths.at(sum);
        std::string w="M"+left.first+"M"+left.second+"M"+right.second;
        auto row=menus(w);
        above[sum] += std::min(price(row,1),price(row,2))>3*(swaps(w)%2);
    }
    require(paths==std::array<int,8>{61,344,1148,2588,1604,442,136,32},"bad two-edge census");
    require(above==std::array<int,8>{13,22,56,92,16,0,0,0},"bad complementary price census");
    std::cout<<"One exceptional gap: 32 repairs. Two adjacent high edges: 6,355 paths, "
                "none above parity at five or more runs. Uniform six-gap threshold 23.\n";
}

using Key=std::array<int,4>;  // prices at discrepancies one and two, followed by full fiber
struct Half { std::string word; Row before, after; };
struct Group { std::int64_t total=0; std::vector<Half> kept; };

void opposite(Menus& menus, const Graph& graph) {
    std::map<Key,Group> groups;
    std::int64_t total=0;
    for (const auto& [a,b] : graph.high_any) {
        std::string prefix="M"+a+"M"+b+"M";
        const int first=swaps(prefix), second=residue(prefix);
        extensions(menus,prefix,[&](const std::string& gap,int fa,int fb,int r,const Row& before) {
            if (r<3) return;
            ++total;
            int p=parity_price(before[1-low][1],first+fa);
            int q=parity_price(before[2-low][1],first+fa);
            auto& group=groups[{p,q,(first+fa)%6,(second+fb)%3}];
            ++group.total;
            // Groups omitted here must never occur in a surviving pair. This is checked below.
            if (std::max(p,q)>0 || std::min(p,q)>=0)
                group.kept.push_back({prefix+gap,before,{}});
        });
    }
    require(total==18605440,"incorrect number of three-gap halves");
    for (auto& item : groups) for (auto& half : item.second.kept)
        half.after=menus(half.word.substr(1)+"M");

    std::array<std::int64_t,4> sums{};
    for (const auto& [k,g] : groups) for (const auto& [l,h] : groups) {
        if (k>l || (k[2]+l[2])%3 || (k[3]+l[3])%3) continue;
        int cap=3*((k[2]+l[2])%2);
        if (std::min(k[0]+l[1],k[1]+l[0])<=cap) continue;
        require(static_cast<std::int64_t>(g.kept.size())==g.total &&
                static_cast<std::int64_t>(h.kept.size())==h.total,"omitted an incompatible half");
        for (std::size_t i=0; i<g.kept.size(); ++i)
            for (std::size_t j=(k==l?i:0); j<h.kept.size(); ++j) {
                const auto& a=g.kept[i];
                const auto& b=h.kept[j];
                int weight=(k==l && i==j)?1:2;
                sums[0]+=weight;
                if (join(a.before,b.before,cap)) sums[1]+=weight;
                else if (join(a.after,b.after,cap)) sums[2]+=weight;
                else {
                    require(menus.circular(a.word+b.word,cap),"uncovered opposite-edge circle");
                    sums[3]+=weight;
                }
            }
    }
    require(sums==std::array<std::int64_t,4>{14408136,3796646,4340920,6270570},"unexpected opposite-edge totals");
    std::cout<<total<<" dense exterior halves. Of "<<sums[0]<<" ordered exceptions, "<<sums[1]
             <<" use another offset, "<<sums[2]<<" a shifted seam, and "<<sums[3]<<" a circular partition.\n";
}

#include "six_mark_adjacent_edge_cover.hpp"
}
int main(int argc,char** argv) {
    if (argc==4 && std::string(argv[1])=="--adjacent-edges") {
        Menus menus(argv[2], 41407);
        adjacent_edge_cover(menus,argv[3]);
        return 0;
    }
    if (argc!=3) { std::cerr<<"usage: opposite_marked_gap_transfer CHART_SUMMARY RESIDUAL_TSV\n"; return 2; }
    Menus menus(argv[1]);
    const auto graph=read_graph(menus,argv[2]);
    local_lemmas(menus,graph);
    opposite(menus,graph);
}
