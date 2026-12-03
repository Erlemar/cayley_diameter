// Signed travel distributions for injections from named ranks to specified site sets.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace {
struct Segment { int lo = 0, hi = 0; std::size_t offset = 0; };
template<class T> struct Counts { T sign[2]{}; };
struct Query { int group, mask, parity, low, high, weight; };

int pop(int m) { return __builtin_popcount(unsigned(m)); }
int distance(int n, int r, int s) {
    int d = std::abs(r-s);
    return std::min(d,n-d);
}

template<class T, class U>
std::vector<Counts<T>> extend(int n, int rank, const std::vector<int> &sets,
                             std::vector<Segment> &segments, const std::vector<Counts<U>> &prior) {
    std::size_t size = 0;
    for (int mask : sets) {
        auto &entry = segments[mask];
        entry.lo = n*n;
        entry.hi = -1;
        entry.offset = size;
        for (int bits=mask;bits;bits&=bits-1) {
            int j=__builtin_ctz(unsigned(bits)), cost=distance(n,rank,j);
            const auto &old=segments[mask^(1<<j)];
            entry.lo=std::min(entry.lo,old.lo+cost);
            entry.hi=std::max(entry.hi,old.hi+cost);
        }
        size += entry.hi-entry.lo+1;
    }
    std::vector<Counts<T>> result(size);
    for (int mask : sets) {
        const auto &entry=segments[mask];
        for (int bits=mask;bits;bits&=bits-1) {
            int j=__builtin_ctz(unsigned(bits));
            int parity=pop(mask>>(j+1))%2;
            const auto &old=segments[mask^(1<<j)];
            int shift=old.lo+distance(n,rank,j)-entry.lo;
            auto *dst=result.data()+entry.offset+shift;
            const auto *src=prior.data()+old.offset;
            for (int t=0;t<=old.hi-old.lo;++t) {
                dst[t].sign[parity]+=src[t].sign[0];
                dst[t].sign[parity^1]+=src[t].sign[1];
            }
        }
    }
    return result;
}

template<class T>
void report(const std::vector<Query> &queries, const std::vector<Segment> &segments,
            const std::vector<Counts<T>> &counts) {
    std::uint64_t sums[2]{};
    for (const auto &q : queries) {
        const auto &s=segments[q.mask];
        std::uint64_t value=0;
        for (int t=std::max(s.lo,q.low); t<=std::min(s.hi,q.high); ++t)
            value+=counts[s.offset+t-s.lo].sign[q.parity];
        sums[q.group]+=q.weight*value;
    }
    std::cout << sums[0] << ' ' << sums[1] << '\n';
}
}

#ifndef WRAPPED4_TRAVEL_DISTRIBUTION_LIBRARY
int main() {
    int n,k;
    if (!(std::cin>>n>>k) || n<3 || n>21 || k<0 || k>18 || k>n) return 2;
    std::vector<int> ranks(k);
    int used=0, size=1<<n;
    for (int &r:ranks) {
        if (!(std::cin>>r) || r<0 || r>=n || (used&(1<<r))) return 2;
        used|=1<<r;
    }
    std::vector<Query> queries;
    std::vector<unsigned char> needed(size);
    Query q;
    while (std::cin>>q.group>>q.mask>>q.parity>>q.low>>q.high>>q.weight) {
        if (q.mask<0 || q.mask>=size || pop(q.mask)!=k ||
            (q.group & ~1) || (q.parity & ~1) || q.weight<1) return 2;
        needed[q.mask]=1;
        queries.push_back(q);
    }
    if (!std::cin.eof()) return 2;
    std::vector<std::vector<int>> layers(k+1);
    for (int m=size-1;m>=0;--m) if (needed[m]) {
        layers[pop(m)].push_back(m);
        for (int bits=m;bits;bits&=bits-1) needed[m^(bits&-bits)]=1;
    }
    std::vector<Segment> segments(size);
    std::vector<Counts<std::uint32_t>> small(1);
    std::vector<Counts<std::uint64_t>> large;
    small[0].sign[0]=1;
    for (int j=1;j<=k;++j) {
        if (j<=12) {
            small=extend<std::uint32_t>(n,ranks[j-1],layers[j],segments,small);
        } else if (j==13) {
            large=extend<std::uint64_t>(n,ranks[j-1],layers[j],segments,small);
            std::vector<Counts<std::uint32_t>>().swap(small);
        } else {
            large=extend<std::uint64_t>(n,ranks[j-1],layers[j],segments,large);
        }
    }
    if (k<=12) report(queries,segments,small);
    else report(queries,segments,large);
}
#endif
