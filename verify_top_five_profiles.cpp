// Independent finite endpoints for the five highest circular adjacent layers.
// C++17. All states use the actual wrapped generators on distinct labels.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using State = std::uint64_t;
using Distances = std::unordered_map<State, unsigned char>;

struct Moves {
    int n, width;
    std::vector<std::array<int,4>> shifts;
    Moves(int size, int w) : n(size), width(w), shifts(n) {
        for (int i = 0; i < n; ++i) for (int j = 0; j < width; ++j)
            shifts[i][j] = 4*((i+j)%n);
    }
    State apply(State x, int i, int step) const {
        State result = x;
        const auto& shift = shifts[i];
        for (int j = 0; j < width; ++j) {
            State diff = ((x>>shift[j]) ^ (x>>shift[(j+step)%width])) & 15;
            result ^= diff<<shift[j];
        }
        return result;
    }
    Distances ball(State origin, int depth) const {
        Distances distance{{origin,0}};
        std::vector<State> layer{origin};
        for (int d = 1; d <= depth && !layer.empty(); ++d) {
            std::vector<State> next;
            for (State x : layer) for (int i = 0; i < n; ++i) {
                for (int step = 1; step < width; step += 2) {
                    State y = apply(x,i,step);
                    if (distance.emplace(y,d).second) next.push_back(y);
                }
            }
            layer.swap(next);
        }
        return distance;
    }
};

State make(const std::vector<int>& relative, int offset) {
    State result = 0;
    int n = int(relative.size());
    for (int i = 0; i < n; ++i) result |= State((relative[i]+offset)%n)<<(4*i);
    return result;
}

std::map<int,int> alternating_six_at_nine(const Distances& physical) {
    constexpr int n = 9;
    std::map<State,int> family;
    for (int width=1; 3*width+3<=n; ++width) {
        for (int g=1; g<n-3*width-1; ++g) {
            for (int h=1; g+h<n-3*width; ++h) {
                for (int origin=0; origin<n; ++origin) {
                    std::array<int,3> starts{origin,origin+width+g,origin+2*width+g+h};
                    for (int step : {1,2}) {
                        std::vector<int> relative(n);
                        std::iota(relative.begin(),relative.end(),0);
                        for (int j=0; j<3; ++j) for (int k=0; k<width; ++k)
                            relative[(starts[j]+k)%n]=(starts[(j+step)%3]+k)%n;
                        int positive=(3-step)*width;
                        for (int s=0; s<=n-3*width; ++s) {
                            auto board=make(relative,positive+s);
                            family.emplace(board,physical.at(board));
                        }
                    }
                }
            }
        }
    }
    std::map<int,int> histogram;
    for (auto [board,d] : family) ++histogram[d];
    return histogram;
}

// An odd eleven-site board outside the radius-nine ball has distance eleven.
bool meets_ball(State board, const Moves& moves, const Distances& short_ball,
                int depth, int last = 0) {
    if (short_ball.count(board)) return true;
    if (!depth) return false;
    for (int site = 0; site < moves.n; ++site) for (int sign : {1, -1}) {
        int turn = sign*(site+1);
        if (turn != -last && meets_ball(moves.apply(board,site,sign>0?1:3),
                                         moves,short_ball,depth-1,turn)) return true;
    }
    return false;
}

void six_run_count_at_eleven(const Moves& moves, const std::vector<int>& identity) {
    constexpr int n = 11, k = 6;
    const auto short_ball = moves.ball(make(identity,0),5);
    int checked = 0, far = 0;
    for (int mask = 0; mask < (1<<n); ++mask) {
        if (__builtin_popcount(unsigned(mask)) != k) continue;
        int shifted = mask;
        bool representative = true;
        for (int j = 1; j < n; ++j) {
            shifted = (shifted>>1) | ((shifted&1)<<(n-1));
            if (shifted < mask) representative = false;
        }
        if (!representative) continue;
        std::array<int,k> starts{}, widths{}, order{};
        int count = 0;
        for (int j=0; j<n; ++j) if (mask&(1<<j)) starts[count++] = j;
        for (int j=0; j<k; ++j) widths[j] = (n+starts[(j+1)%k]-starts[j])%n;
        std::iota(order.begin(),order.end(),0);
        do {
            bool maximal = true;
            for (int j=0; j<k; ++j)
                if (order[(j+1)%k] == (order[j]+1)%k) maximal = false;
            if (!maximal) continue;
            auto p = identity;
            int at = 0, parity = 0;
            for (int id : order) for (int j=0; j<widths[id]; ++j) p[(starts[id]+j)%n] = at++;
            for (int j=0; j<n; ++j) for (int i=0; i<j; ++i) parity ^= p[i]>p[j];
            if (!parity) continue;
            for (int offset=0; offset<n; ++offset) {
                ++checked;
                if (!meets_ball(make(p,offset),moves,short_ball,4)) ++far;
            }
        } while (std::next_permutation(order.begin()+1,order.end()));
    }
    if (short_ball.size()!=716266 || checked!=8536 || far!=18)
        throw std::runtime_error("Wrong six-run radius-nine census at eleven sites");
    std::cout << "11-site six-run boards at distance eleven: " << n*far
              << ", from " << checked << " odd rotation representatives." << std::endl;
}

int main() {
    std::vector<int> identity(9);
    std::iota(identity.begin(),identity.end(),0);
    auto adjacent = Moves(9,2).ball(make(identity,0),20);
    auto physical = Moves(9,4).ball(make(identity,0),8);
    if (adjacent.size() != 362880 || physical.size() != adjacent.size())
        throw std::runtime_error("Incomplete nine-site group");
    auto six = alternating_six_at_nine(physical);
    if (six != std::map<int,int>{{4,42},{6,330},{8,60}})
        throw std::runtime_error("Wrong nine-site alternating six-run counts");
    std::cout << "Nine-site alternating six-run histogram";
    for (auto [d,k] : six) std::cout << ' ' << d << '=' << k;
    std::cout << std::endl;
    std::array<int,10> run_max{};
    std::map<int,int> step_five_counts;
    int five_at_eight=0;
    for (auto [x,d] : physical) {
        int k=0;
        std::array<int,9> starts{};
        for (int i=0; i<9; ++i) {
            int a=(x>>(4*i))&15, b=(x>>(4*((i+1)%9)))&15;
            if (b!=(a+1)%9) starts[k++] = b;
        }
        run_max[k]=std::max(run_max[k],int(d));
        if (k==5) {
            if (d==8) ++five_at_eight;
            auto ranks=starts;
            std::sort(ranks.begin(),ranks.begin()+5);
            for (int i=0;i<5;++i)
                starts[i]=int(std::lower_bound(ranks.begin(),ranks.begin()+5,starts[i])-ranks.begin());
            int step=(5+starts[1]-starts[0])%5;
            bool constant=step==2 || step==3;
            for (int i=1;i<5;++i)
                constant = constant && starts[(i+1)%5] == (starts[i]+step)%5;
            if (constant) ++step_five_counts[d];
        }
    }
    if (run_max[3]!=7 || run_max[4]!=7 || run_max[5]!=8 || five_at_eight!=36)
        throw std::runtime_error("Wrong nine-site run maximum");
    std::cout << "Nine-site maximum at exactly three and four runs "
              << run_max[3] << ' ' << run_max[4] << std::endl;
    std::cout << "Nine-site maximum at five runs in all orders " << run_max[5]
              << " attained by " << five_at_eight << " boards" << std::endl;
    if (step_five_counts != std::map<int,int>{{2,36},{3,288},{4,594},{5,900},{6,342},{7,108}})
        throw std::runtime_error("Wrong distances for nine-site orders with five runs in steps of two");
    std::cout << "Nine-site maximum with five runs in steps of two: 7 (108 maximizers)" << std::endl;
    std::map<int,std::map<int,int>> counts;
    for (auto [x, d] : adjacent) if (d >= 16) ++counts[d][physical.at(x)];
    const std::map<int,std::map<int,int>> expected{
        {16,{{6,15537},{8,675}}}, {17,{{7,4944}}}, {18,{{6,710},{8,132}}},
        {19,{{7,72}}}, {20,{{8,2}}}
    };
    if (counts != expected) throw std::runtime_error("Wrong nine-site signed layer counts");
    for (auto& [d,row] : counts) {
        std::cout << "Adjacent " << d;
        for (auto [j,k] : row) std::cout << " at " << j << " count " << k;
        std::cout << std::endl;
    }
    identity.resize(11);
    std::iota(identity.begin(),identity.end(),0);
    auto relative = identity;
    std::array<int,4> zigzag{1,3,0,2};
    std::copy(zigzag.begin(),zigzag.end(),relative.begin());
    Moves wrapped(11,4);
    auto left = wrapped.ball(make(identity,0),4);
    auto right = wrapped.ball(make(relative,5),5);
    if (left.size() != 72722 || right.size() != 716266)
        throw std::runtime_error("Incomplete eleven-site neighborhoods");
    for (auto [x, d] : left) if (right.count(x))
        throw std::runtime_error("The eleven-site zigzag reaches the nine-turn ball");
    std::cout << "11-site zigzag, radius-four and radius-five ball sizes "
              << left.size() << ' ' << right.size() << ", intersection empty." << std::endl;
    six_run_count_at_eleven(wrapped,identity);
}
