#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using State = std::uint32_t;
using Order = std::vector<int>;

inline int rank_order(const Order& order) {
    int rank = 0;
    for (std::size_t i = 0; i < order.size(); ++i) {
        int smaller = 0;
        for (std::size_t j = i+1; j < order.size(); ++j)
            smaller += order[j] < order[i];
        rank = rank*int(order.size()-i)+smaller;
    }
    return rank;
}

struct SmallOrders {
    std::vector<Order> orders;
    std::vector<Order> rotations;
    int size;

    static int rotation_id(int i, int width, bool reverse) {
        return 8*i+2*(width-1)+int(reverse);
    }

    explicit SmallOrders(int k) : rotations(8*(k+1)) {
        Order word(k);
        std::iota(word.begin(), word.end(), 0);
        do { orders.push_back(word); } while (std::next_permutation(word.begin(),word.end()));
        size = int(orders.size());
        for (int i=0; i<k; ++i) for (int h=2; h<=4 && i+h<=k; ++h) {
            for (bool reverse : {false,true}) {
                auto& table = rotations[rotation_id(i,h,reverse)];
                for (Order p : orders) {
                    auto first = p.begin()+i, last = first+h;
                    std::rotate(first, reverse ? last-1 : first+1, last);
                    table.push_back(rank_order(p));
                }
            }
        }
    }
};

struct Turn {
    State base;
    const int* low_rotation;
    const int* high_rotation;
};

struct InversePart {
    int mask;
    int rank_contribution;
};

struct Census {
    int n, split, degree, chunk;
    SmallOrders low, high;
    Order masks, mask_index;
    std::vector<Turn> moves;
    std::vector<InversePart> inverse_low, inverse_high;
    State total;

    explicit Census(int width) : n(width), split(n/2), degree(2*(n-3)), chunk(0),
            low(split), high(n-split), mask_index(1<<n,-1) {
        for (int mask=0; mask<(1<<n); ++mask) {
            if (__builtin_popcount(unsigned(mask)) == split) {
                mask_index[mask] = int(masks.size());
                masks.push_back(mask);
            }
        }
        chunk = low.size*high.size;
        total = State(masks.size())*chunk;
        for (int mask : masks) {
            Order low_sites,high_sites;
            for (int i=0; i<n; ++i)
                ((mask>>i)&1 ? low_sites : high_sites).push_back(i);
            add_inverse_parts(low_sites,high_sites,low,true,inverse_low);
            add_inverse_parts(high_sites,low_sites,high,false,inverse_high);
            for (int i=0; i<=n-4; ++i) for (bool reverse : {false,true}) {
                int bits = (mask>>i)&15;
                int shifted = reverse ? ((bits<<1)&15)+(bits>>3) : (bits>>1)+((bits&1)<<3);
                int next = (mask&~(15<<i))+(shifted<<i);
                int left_count = __builtin_popcount(unsigned(mask&((1<<i)-1)));
                int low_count = __builtin_popcount(unsigned(bits));
                bool low_pivot = bits&(reverse ? 8 : 1);
                const int* a = nullptr;
                const int* b = nullptr;
                if (low_pivot && low_count>1)
                    a = low.rotations[SmallOrders::rotation_id(left_count,low_count,reverse)].data();
                if (!low_pivot && 4-low_count>1)
                    b = high.rotations[SmallOrders::rotation_id(i-left_count,4-low_count,reverse)].data();
                moves.push_back({State(mask_index[next])*chunk,a,b});
            }
        }
    }

    // In the inverse list, the positions of the low labels are followed by
    // the positions of the high labels. Rank the restrictions to each half
    // of the sites. For fixed disjoint value sets A,B the rank of A then B
    // is rank(A then sorted B) + the relative rank of B.
    void add_inverse_parts(const Order& sites,const Order& other,const SmallOrders& table,
                           bool first,std::vector<InversePart>& result) {
        for (const auto& order : table.orders) {
            Order inverse(sites.size()), lower, upper;
            for (std::size_t i=0; i<sites.size(); ++i) inverse[order[i]] = sites[i];
            int mask = 0;
            for (std::size_t i=0; i<inverse.size(); ++i) {
                int v = inverse[i];
                if (v<split) { lower.push_back(v); mask |= 1<<i; }
                else upper.push_back(v-split);
            }
            if (first) {
                for (int v : other)
                    (v<split ? lower : upper).push_back(v<split ? v : v-split);
            }
            int rank = rank_order(lower)*high.size+rank_order(upper);
            result.push_back({first ? mask : mask<<split,rank});
        }
    }

    State encode(const Order& p) const {
        Order a,b;
        int mask = 0;
        for (int i=0; i<n; ++i) {
            if (p[i]<split) { a.push_back(p[i]); mask |= 1<<i; }
            else b.push_back(p[i]-split);
        }
        return State(mask_index[mask])*chunk+rank_order(a)*high.size+rank_order(b);
    }

    Order decode(State id) const {
        int mask = masks[id/chunk], rank = id%chunk;
        const auto& a = low.orders[rank/high.size];
        const auto& b = high.orders[rank%high.size];
        Order p; int l=0,h=0;
        for (int i=0; i<n; ++i) p.push_back(((mask>>i)&1) ? a[l++] : split+b[h++]);
        return p;
    }

    State inverse(State id) const {
        int m=id/chunk, rank=id%chunk;
        auto a=inverse_low[m*low.size+rank/high.size], b=inverse_high[m*high.size+rank%high.size];
        return State(mask_index[a.mask|b.mask])*chunk+a.rank_contribution+b.rank_contribution;
    }

    template<class Visitor>
    bool neighbors(State id, Visitor visit) const {
        for (bool left : {false,true}) {
            State v = left ? inverse(id) : id;
            int m=v/chunk, rank=v%chunk, l=rank/high.size, h=rank%high.size;
            for (int g=0; g<degree; ++g) {
                const Turn& t = moves[m*degree+g];
                State next = t.base+(t.low_rotation ? t.low_rotation[l] : l)*high.size
                                   +(t.high_rotation ? t.high_rotation[h] : h);
                if (visit(left ? inverse(next) : next)) return true;
            }
        }
        return false;
    }

    std::vector<unsigned char> explore(int offset) const {
        Order root(n);
        for (int i=0;i<n;++i) root[i]=(i+offset)%n;
        State start=encode(root), reached=1, layer_size=1;
        std::vector<unsigned char> distance(total,255);
        distance[start]=0;
        std::vector<State> front{start},next;
        bool scan=false;
        for (int depth=0; layer_size; ++depth) {
            std::cout << depth << ' ' << layer_size << std::endl;
            if (reached==total) break;
            if (std::uint64_t(layer_size)*8>total-reached) scan=true;
            if (scan) {
                std::vector<State>().swap(front);
                std::vector<State>().swap(next);
                layer_size=0;
                for (State v=0;v<total;++v) {
                    if (distance[v]==255 && neighbors(v,[&](State w){ return distance[w]==depth; })) {
                        distance[v]=depth+1;
                        ++layer_size;
                    }
                }
            } else {
                next.clear();
                for (State v : front) neighbors(v,[&](State w){
                    if (distance[w]==255) { distance[w]=depth+1; next.push_back(w); }
                    return false;
                });
                next.swap(front);
                layer_size=State(front.size());
            }
            reached+=layer_size;
        }
        assert(reached==total);
        return distance;
    }

    template<class Distance>
    std::pair<Order,Order> recover(const Order& sigma,Distance distance) const {
        Order q(n),front,back;
        for (int i=0;i<n;++i) q[sigma[i]]=i;
        int level=distance(encode(q));
        while (level>0) {
            bool found=false;
            for (int i=0;i<=n-4 && !found;++i) for (int sign : {1,-1}) {
                if (found) break;
                for (bool left : {false,true}) {
                    Order child=q;
                    if (left) {
                        for (int& v:child)
                            if (i<=v && v<i+4) v=i+(v-i+4+sign)%4;
                    } else {
                        auto first=child.begin()+i, last=first+4;
                        std::rotate(first,sign>0 ? first+1 : last-1,last);
                    }
                    if (distance(encode(child))+1!=level) continue;
                    (left ? front : back).push_back(-sign*(i+1));
                    q.swap(child);
                    found=true;
                    break;
                }
            }
            assert(found);
            --level;
        }
        std::reverse(back.begin(),back.end());
        return {front,back};
    }

    void print_word(const Order& sigma,const std::vector<unsigned char>& distance) const {
        auto [front,back]=recover(sigma,[&](State id){return distance[id];});
        std::cout << "Word " << front.size();
        for (int v:front) std::cout << ' ' << v;
        for (int v:back) std::cout << ' ' << v;
        std::cout << '\n';
    }

    void check_representation() const {
        for (State id=0;id<total;id+=997) {
            Order p=decode(id), q(n);
            for (int i=0;i<n;++i) q[p[i]]=i;
            assert(encode(p)==id && inverse(id)==encode(q));
        }
    }
};
