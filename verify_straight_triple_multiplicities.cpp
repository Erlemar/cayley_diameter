// Count boards by the exact number of straight triples at either of two opposite shifts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Integer = __int128_t;
using Counts = std::array<Integer, 2>;
using Spectrum = std::vector<Counts>;

std::string decimal(Integer n) {
    if (!n) return "0";
    if (n < 0) throw std::logic_error("Negative population");
    std::string s;
    for (; n; n /= 10) s.push_back(char('0' + n % 10));
    std::reverse(s.begin(), s.end());
    return s;
}

int rotate(int a, int k, int n) {
    return int(((unsigned(a) << k) & ((1u << n) - 1)) | (unsigned(a) >> (n-k)));
}

int sign(const std::vector<int>& p) {
    int parity = 0;
    for (int i = 0; i < int(p.size()); ++i)
        for (int j = 0; j < i; ++j) parity ^= p[j] > p[i];
    return parity;
}

struct Cover {
    int mask;
    std::vector<std::pair<int,int>> ways;
};

struct MomentCensus {
    int n, d, full;
    std::vector<int> id;
    std::vector<Cover> covers;
    std::vector<Integer> factorial;
    MomentCensus(int size, int shift) : n(size), d(shift), full((1<<n)-1),
        id(full+1, -1), factorial(n+1, 1) {
        if (n > 21 || d <= 0 || 2*d >= n) throw std::invalid_argument("Census dimensions");
        for (int i = 1; i <= n; ++i) factorial[i] = i*factorial[i-1];
        std::vector<std::array<int,22>> tally;
        for (int starts = 0; starts <= full; ++starts) {
            int m = starts | rotate(starts, 1, n) | rotate(starts, 2, n);
            if (id[m] < 0) {
                id[m] = int(covers.size());
                covers.push_back({m, {}});
                tally.push_back({});
            }
            ++tally[id[m]][__builtin_popcount(unsigned(starts))];
        }
        for (int i = 0; i < int(covers.size()); ++i)
            for (int k = 0; k <= n; ++k)
                if (tally[i][k]) covers[i].ways.emplace_back(k,tally[i][k]);
    }

    Counts completions(int plus, int minus) const {
        int free = n-__builtin_popcount(unsigned(plus | minus));
        if (free >= 2) return {factorial[free]/2, factorial[free]/2};
        std::vector<int> p(n,-1);
        int used = 0;
        for (int i = 0; i < n; ++i) {
            if (plus & (1<<i)) p[i] = (i+d)%n;
            if (minus & (1<<i)) p[i] = (i+n-d)%n;
            if (p[i]>=0) used |= 1<<p[i];
        }
        if (free) p[__builtin_ctz(unsigned(full ^ (plus | minus)))] = __builtin_ctz(unsigned(full ^ used));
        Counts result{};
        ++result[sign(p)];
        return result;
    }

    Spectrum compute(bool both) const {
        Spectrum moments(n+1);
        for (const Cover& a : covers) {
            int allowed = both ? full ^ (a.mask | rotate(a.mask, (2*d)%n, n)) : 0;
            for (int m = allowed;; m = (m-1) & allowed) {
                if (id[m] >= 0) {
                    const auto& b = covers[id[m]];
                    auto count = completions(a.mask,m);
                    for (auto [i,x] : a.ways) for (auto [j,y] : b.ways) {
                        if (i+j>n) throw std::logic_error("Repeated origin");
                        Integer weight = Integer(x)*y;
                        for (int p : {0,1}) moments[i+j][p] += weight*count[p];
                    }
                }
                if (!m) break;
            }
        }
        // Binomial inversion in decreasing order, with all intermediate values exact.
        for (int k = n; k >= 0; --k) {
            Integer choose = 1;
            for (int j = k+1; j <= n; ++j) {
                choose = choose*j/(j-k);
                for (int p : {0,1}) moments[k][p] -= choose*moments[j][p];
            }
            if (std::min(moments[k][0],moments[k][1]) < 0) throw std::logic_error("Negative histogram");
        }
        return moments;
    }

    Spectrum fixed_points() const {
        // Translate the targets back by d. On the unpinned sites the permutation is a derangement.
        std::vector<Integer> der(n+1,0); der[0]=1;
        for (int k=2;k<=n;++k) der[k]=(k-1)*(der[k-1]+der[k-2]);
        Spectrum result(n+1);
        int rotation_sign=(n-std::gcd(n,d))%2;
        for (int fixed=0;fixed<=full;++fixed) {
            int u=n-__builtin_popcount(unsigned(fixed));
            int delta= u ? (u%2 ? u-1 : 1-u) : 1;
            int hits=__builtin_popcount(unsigned(fixed & rotate(fixed,1,n) & rotate(fixed,2,n)));
            for (int s : {0,1}) result[hits][s^rotation_sign] += (der[u]+(s?-delta:delta))/2;
        }
        return result;
    }
};

Spectrum literal(int n,int d) {
    Spectrum result(n+1);
    std::vector<int> p(n);
    std::iota(p.begin(),p.end(),0);
    do {
        int hits=0;
        for (int start=0;start<n;++start) for (int delta : {d,n-d}) {
            bool match=true;
            for (int i=0;i<3;++i) match &= p[(start+i)%n]==(start+i+delta)%n;
            hits+=match;
        }
        ++result[hits][sign(p)];
    } while (std::next_permutation(p.begin(),p.end()));
    return result;
}
}

int main() {
    for (int n : {7,9})
        for (int d=1;d<=n/2;++d) {
            MomentCensus job(n,d);
            if (job.compute(true)!=literal(n,d) || job.compute(false)!=job.fixed_points())
                throw std::logic_error("Literal or fixed-point control");
        }
    std::cout<<"Checked complete signed spectra at seven small-board shifts"<<std::endl;
    for (int d : {9,10}) {
        MomentCensus job(21,d);
        auto a=job.compute(false),b=job.compute(true);
        if (a!=job.fixed_points()) throw std::logic_error("Single-shift control");
        for (int k=0;k<=21;++k)
            std::cout<<d<<' '<<k<<' '<<decimal(a[k][0])<<' '<<decimal(a[k][1])
                     <<' '<<decimal(b[k][0])<<' '<<decimal(b[k][1])<<'\n';
    }
}
