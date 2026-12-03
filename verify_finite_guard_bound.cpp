// Finite part of the explicit 17/54 linear bound. Compile with C++17 and -O3.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <stdexcept>

namespace {
using Int = std::int64_t;
constexpr Int infinity = 1LL << 55;

// Absolute upper bound on 3*d4-T when both fixed quotas are at least four.
// These estimates are (289), (295), (296), (308) and the earlier chart bounds
// tabulated in verify_scattered_charts.py. Dropping the width saving is safe.
Int four_fixed(Int n, Int q, Int m, Int uniform) {
    const Int f = n-m;
    Int upper = uniform-q;
    if (f >= 4) upper = std::min(upper, (14*n+608+104*m/f)/9-q);
    if (f > 8) {
        upper = std::min({upper, (12*n+568+1636*m/f)/9-q,
            (19*q*f+477*f+918*m)/(3*f), (54*n+2912+8384*m/f)/45-q,
            (31*q*f+800*f+1550*m)/(5*f),
            n+(604+1738*m/f-3*std::max<Int>(0,f-m-11))/9-q});
    }
    return upper;
}

Int floor_root(Int x) {
    Int r=static_cast<Int>(std::sqrt(static_cast<long double>(x)));
    while ((r+1)*(r+1)<=x) ++r;
    while (r*r>x) --r;
    return r;
}

Int shortest_from_crossings(Int z) { return (1+floor_root(1+8*z))/2; }

Int chart_bound(Int n, Int q, Int m, Int uniform, bool all_widths, bool use_short_arrows=false) {
    const Int f = n-m;
    const Int both_four = four_fixed(n,q,m,uniform);
    Int worst = -infinity;
    // j=4 includes all minimum fixed quotas of four or more.
    for (Int j = 0; j <= 4; ++j) {
        const Int low = j == 4 ? n%2 : std::max(n%2,n-2*q-2*j);
        const Int last = all_widths ? n-8 : std::min(n-8,std::max(low,32+n%2));
        for (Int t = low; t <= last; t += 2) {
            Int allowance = std::min(uniform,(67*n+1046+13*t)/45);
            if (f >= 3) allowance = std::min(allowance,(92*n+2098+20*t)/63+2*(m/f));
            Int extra = 0;
            for (Int guards = 1; guards <= 2; ++guards) {
                if (guards > j) {
                    const Int i=guards-j;
                    Int span=std::max<Int>(1,2*q-n+2*t+4*j+2*i-1);
                    if (use_short_arrows) {
                        Int z=q-(n-t)/2+j;
                        if (z<0) throw std::logic_error("Infeasible deficient quota");
                        span=std::min(span,t+2*j+2*(i-1)+shortest_from_crossings(z));
                    }
                    extra+=2*span;
                }
                if (guards == 1 && f >= 2)
                    allowance = std::min(allowance,(6*n+192)/5+2*(m/f)+extra);
                if (guards == 2 && f >= 4)
                    allowance = std::min(allowance,(8*n+376+84*m/f)/7+extra);
            }
            Int excess = allowance-q-t*t/4;
            if (j == 4) excess = std::min(excess,both_four);
            worst = std::max(worst,excess);
        }
    }
    return worst;
}

Int reciprocal_bound(Int n, Int q, Int m) {
    const Int retained = 4*m-6*q;
    if (retained < 2) return infinity;
    const Int missing = n-retained;
    Int value = (6*n+288)/5 + 2*(missing/2)-q;
    if (retained >= 4) value = std::min(value,(8*n+432)/7+8*missing-q);
    return value;
}

Int local_arrow_bound(Int n, Int q, Int m) {
    const Int z=q-(m+1)/2;
    const Int bin=6+floor_root(6*z);
    const Int parts=std::max<Int>(1,n/bin);
    const Int span=std::min(n,2*((n+parts-1)/parts));
    return (6*n+268)/5+4*(span-1)+2*shortest_from_crossings(z)+4-q;
}

Int radius(Int n, bool direct = false, bool use_short_arrows=false) {
    const Int top = n*n/4;
    const Int uniform = (16*n+204)/9;
    Int result = (top+4)/3;
    for (Int q = 6; q <= uniform; ++q) {
        if (uniform-q < 3*(result+1)-top) continue;
        const Int high = std::min(2*q,n-1);
        const auto ordinary = [&](Int m) { return chart_bound(n,q,m,uniform,direct,use_short_arrows); };
        const auto paired = [&](Int m) {
            Int upper=reciprocal_bound(n,q,m);
            return use_short_arrows ? std::min(upper,local_arrow_bound(n,q,m)) : upper;
        };
        Int worst;
        if (direct) {
            worst = -infinity;
            for (Int m = 0; m <= high; ++m)
                worst = std::max(worst,std::min(ordinary(m),paired(m)));
        } else {
            worst = ordinary(high);
            if (paired(high) < worst) {
                // The ordinary allowance increases with m, the chord allowance decreases.
                Int left = 0, right = high;
                while (right-left > 1) {
                    const Int mid = (left+right)/2;
                    if (ordinary(mid) < paired(mid)) left = mid;
                    else right = mid;
                }
                worst = std::max(std::min(ordinary(left),paired(left)),
                                 std::min(ordinary(right),paired(right)));
            }
        }
        result = std::max(result,(top+worst)/3);
    }
    return std::min(result,(306*top+413*n+16524)/918); // (153)
}
} // namespace

#ifndef WRAPPED4_GUARD_LIBRARY
int main() {
    Int maximum = -infinity, large_maximum = -infinity;
    Int at = 0, large_at = 0;
    for (Int n = 30; n < 3600; ++n) {
        const Int value = radius(n);
        if ((n <= 75 || n == 100) && radius(n,true) != value)
            throw std::runtime_error("Direct and shortened parameter searches differ");
        const Int intercept = 54*value-18*(n*n/4)-17*n;
        if (intercept > maximum) { maximum = intercept; at = n; }
        if (n >= 1000 && intercept > large_maximum) {
            large_maximum = intercept;
            large_at = n;
        }
        if (n == 100 || n == 372 || n == 1000)
            std::printf("n=%lld  diameter <= %lld\n",
                        static_cast<long long>(n),static_cast<long long>(value));
    }
    std::printf("Maximum intercept times 54: %lld at %lld, from 1000: %lld at %lld\n",
                static_cast<long long>(maximum),static_cast<long long>(at),
                static_cast<long long>(large_maximum),static_cast<long long>(large_at));
    if (maximum > 54*25 || large_maximum > 54*12)
        throw std::runtime_error("The claimed finite intercept was exceeded");
}
#endif
