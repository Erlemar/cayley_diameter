// Check the uniform 12-site bin theorem. Build as C++17 with optimization.
// Run without arguments for all exceptional coarse charts. An optional directory
// argument checks the local price bounds against the twelve-site census tables.
#include "two_cut_census.hpp"
#include <array>
#include <cstdio>
#include <fcntl.h>
#include <set>
#include <sys/mman.h>
#include <unistd.h>

constexpr int prices[3][4] = {{19,14,13,14},{22,15,12,15},{23,16,11,16}};

void verify_prices(const std::string& directory) {
    Census census(12);
    auto table = [&](int offset) {
        std::string name = directory+"/w4_packet_radius_"+std::to_string(offset)+".bin";
        int file = open(name.c_str(),O_RDONLY);
        if (file < 0 || lseek(file,0,SEEK_END) != census.total)
            throw std::runtime_error("Missing or incomplete table: "+name);
        void* address = mmap(nullptr,census.total,PROT_READ,MAP_PRIVATE,file,0);
        close(file);
        if (address == MAP_FAILED) throw std::runtime_error("Cannot map "+name);
        return static_cast<const unsigned char*>(address);
    };
    auto center = table(6), quarter = table(3), linear = table(0);
    int extreme = 0;
    for (State s = 0; s < census.total; ++s) {
        if (center[s] != 13) continue;
        ++extreme;
        if (linear[s] > 19 || quarter[s] > 14 || quarter[census.inverse(s)] > 14)
            throw std::runtime_error("Extreme local price exceeds its profile");
    }
    if (extreme != 15815) throw std::runtime_error("Incorrect extreme layer");
    std::printf("Verified the quarter and linear prices for %d extreme intervals\n",extreme);
}

int uniform_excess(const Order& coarse, int b) {
    int r = int(coarse.size());
    Order pi(r), inverse(r);
    int positive = 0, fixed = 0;
    for (int i = 0; i < r; ++i) {
        pi[i] = (coarse[i]-b+r)%r;
        inverse[pi[i]] = i;
        positive += i < pi[i];
        fixed += i == pi[i];
    }
    if (b < positive || b > positive+fixed) return 1000000;
    int levels = 0, crossings = 0;
    for (int i = 0; i < r; ++i) {
        levels += (i < pi[i]) != (i < inverse[i]);
        for (const auto* arcs : {&pi,&inverse}) {
            for (int j = i+1; j < (*arcs)[i]; ++j) crossings += (*arcs)[j] > (*arcs)[i];
        }
    }
    int t = std::abs(2*(b-positive)-fixed), imbalance = 2*b-r;
    return 3*(2*fixed-r) + 36*t + 30*std::max(0,2*t-fixed)
           - 72*levels - 144*crossings - 36*imbalance*imbalance;
}

Order canonical(const Order& coarse) {
    int n = int(coarse.size());
    Order inverse(n), best = coarse, work(n);
    for (int i = 0; i < n; ++i) inverse[coarse[i]] = i;
    for (const auto* order : {&coarse,static_cast<const Order*>(&inverse)}) {
        for (int sign : {1,-1}) for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i)
                work[i] = (sign*((*order)[(j+sign*i+n)%n]-j)+n)%n;
            best = std::min(best,work);
        }
    }
    return best;
}

// Each interval consists of four triples. Compute the adjacent length of the
// permutation of triples for the given quarter offsets, encoded in base four.
int middle_length(const Order& coarse, int offsets) {
    int r = int(coarse.size()), n = 4*r, sum = 0;
    std::array<int,40> freq{}, value{}, displacement{};
    for (int i = 0; i < r; ++i,offsets >>= 2) {
        for (int j = 0; j < 4; ++j) {
            int u = 4*i+j, v = 4*coarse[i]+((j-(offsets&3)+4)&3);
            int d = (v-u+n)%n;
            value[u] = v;
            displacement[u] = d;
            ++freq[d];
            sum += d;
        }
    }
    int left = sum/n, threshold = n-1;
    while (threshold > 0 && freq[threshold] < left) left -= freq[threshold--];
    // Lower the largest displacements until their sum is zero. Count earlier
    // targets above the current one separately for each winding number.
    std::array<std::uint64_t,3> previous{};
    std::array<int,3> counts{};
    int length = 0;
    for (int i = 0; i < n; ++i) {
        int v = value[i], d = displacement[i], winding = (d != v-i);
        if (d > threshold || (d == threshold && left > 0)) {
            --winding;
            if (d == threshold) --left;
        }
        auto mask = ~((std::uint64_t(1) << (v+1))-1);
        for (int j = 0; j < 3; ++j) {
            int difference = winding+1-j;
            int above = __builtin_popcountll(previous[j]&mask);
            length += std::abs(difference)*counts[j] + (difference > 0 ? -above : above);
        }
        previous[winding+1] |= std::uint64_t(1) << v;
        ++counts[winding+1];
    }
    return length;
}

int worst_profile_choice(const Order& coarse) {
    int r = int(coarse.size());
    Order costs(1 << (2*r));
    for (int s = 0; s < int(costs.size()); ++s) costs[s] = 3*middle_length(coarse,s);
    int block = 1;
    for (int i = 0; i < r; ++i) {
        int groups = int(costs.size())/(4*block);
        Order reduced(3*block*groups);
        for (int g = 0; g < groups; ++g) for (int t = 0; t < 3; ++t) {
            for (int j = 0; j < block; ++j) {
                int score = 100000;
                for (int d = 0; d < 4; ++d)
                    score = std::min(score,costs[(4*g+d)*block+j]+prices[t][d]);
                reduced[(3*g+t)*block+j] = score;
            }
        }
        costs.swap(reduced);
        block *= 3;
    }
    return *std::max_element(costs.begin(),costs.end());
}

void check_small(int r) {
    Order pi(r);
    std::iota(pi.begin(),pi.end(),0);
    std::set<Order> seen;
    int charts = 0, maximum = 0;
    do {
        int positive = 0, fixed = 0;
        for (int i = 0; i < r; ++i) {
            positive += i < pi[i];
            fixed += i == pi[i];
        }
        if (2*fixed > r || !fixed) continue;
        for (int b = positive; b <= positive+fixed; ++b) {
            Order coarse(r);
            for (int i = 0; i < r; ++i) coarse[i] = (pi[i]+b)%r;
            if (uniform_excess(coarse,b) <= 3) continue;
            ++charts;
            coarse = canonical(coarse);
            if (seen.insert(coarse).second)
                maximum = std::max(maximum,worst_profile_choice(coarse));
        }
    } while (std::next_permutation(pi.begin(),pi.end()));
    if (maximum > 12*r*r+1) throw std::runtime_error("Uncovered coarse order");
    std::printf("%d intervals, %d charts, %zu orbits, maximum %d\n",r,charts,seen.size(),maximum);
}

int main(int argc,char** argv) {
    if (argc > 2) return 2;
    if (argc == 2) verify_prices(argv[1]);
    for (int r : {3,5,7,9}) check_small(r);
}
