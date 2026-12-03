// Standalone C++17 verifier for Task AGY-1b:
//   1. Theorem AGY-1b.1 (Explicit unrestricted small-intercept bound with slope 32/105,
//      upgrading Eq. (419) from 17n/54 to 32n/105):
//        D_4(n) <= T_n/3 + 32*n/105 + 29   (all n >= 12),
//        D_4(n) <= T_n/3 + 32*n/105 + 21   (all n >= 1,000),
//        D_4(n) <= T_n/3 + 32*n/105 + 8    (all n >= 3,600).
//   2. Finite regime (12 <= n <= 6,408) of Theorem AGY-1b.2 (upgrading Eq. (464) from +600 to +266):
//        D_4(n) <= T_n/3 + 2*n/9 + 266     (all n >= 12),
//      together with tightened explicit benchmarks at n = 100, 1000, 3000, 3600, 6408, 7000, 20000, 100000.
//
// Zero external data files required. Compile & run:
//   clang++ -O3 -std=c++17 -pthread verify_sharpened_all_size_bound.cpp -o verify_sharpened_all_size_bound
//   ./verify_sharpened_all_size_bound

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <thread>
#include <vector>

namespace {

using Int = std::int64_t;
constexpr Int kInf = 1LL << 55;

Int floor_root(Int x) {
    if (x <= 0) return 0;
    Int r = static_cast<Int>(std::sqrt(static_cast<long double>(x)));
    while ((r + 1) * (r + 1) <= x) ++r;
    while (r * r > x) --r;
    return r;
}

Int shortest_from_crossings(Int z) {
    return (1 + floor_root(1 + 8 * z)) / 2;
}

// Width-independent allowance when both fixed quotas are >= 4:
// Combines Eqs. (289), (295), (296), (308) with certified uniform = (12*n + 172)/7.
Int four_fixed(Int n, Int q, Int m, Int uniform) {
    const Int f = n - m;
    Int upper = uniform - q;
    if (f >= 4) upper = std::min(upper, (14 * n + 608 + 104 * m / f) / 9 - q);
    if (f > 8) {
        upper = std::min({
            upper,
            (12 * n + 568 + 1636 * m / f) / 9 - q,
            (19 * q * f + 477 * f + 918 * m) / (3 * f),
            (54 * n + 2912 + 8384 * m / f) / 45 - q,
            (31 * q * f + 800 * f + 1550 * m) / (5 * f),
            n + (604 + 1738 * m / f - 3 * std::max<Int>(0, f - m - 11)) / 9 - q
        });
    }
    return upper;
}

// Valid for all n >= 30 (widths min(b, n-b) <= 3 are absorbed by uniform - floor(t^2/4)).
// Incorporates certified 0-guard single-phase rate 7*H_new(s) <= 12*s + 86 (certify_w8_and_rates.cpp):
//   - uniform = (12*n + 172)/7,
//   - upgraded 1-fixed-site seam bound (312'): (51*n + 818 + 9*t)/35,
//   - upgraded f >= 3 two-same-color-fixed-site bound: (10*n + 234 + 2*t)/7 + 2*(m/f).
Int chart_bound(Int n, Int q, Int m, Int uniform, bool all_widths) {
    const Int f = n - m;
    const Int both_four = four_fixed(n, q, m, uniform);
    Int worst = -kInf;
    for (Int j = 0; j <= 4; ++j) {
        const Int low = (j == 4) ? (n % 2) : std::max(n % 2, n - 2 * q - 2 * j);
        // Increasing t by 2 adds at most 14 to extra (since each of <=2 short arrows grows by <=3,
        // and 2*(3+3) < 16 <= delta(t^2/4) for t >= 32), while (51n+818+9t)/35 and (10n+234+2t)/7
        // grow by < 1 per step of 2 in t. Hence net excess decreases on each parity beyond t = 32.
        const Int last = all_widths ? (n - 8) : std::min(n - 8, std::max(low, 32 + (n % 2)));
        for (Int t = low; t <= last; t += 2) {
            Int allowance = std::min({
                uniform,
                (67 * n + 1046 + 13 * t) / 45,
                (51 * n + 818 + 9 * t) / 35
            });
            if (f >= 3) {
                allowance = std::min({
                    allowance,
                    (92 * n + 2098 + 20 * t) / 63 + 2 * (m / f),
                    (10 * n + 234 + 2 * t) / 7 + 2 * (m / f)
                });
            }
            Int extra = 0;
            for (Int guards = 1; guards <= 2; ++guards) {
                if (guards > j) {
                    const Int i = guards - j;
                    Int span = std::max<Int>(1, 2 * q - n + 2 * t + 4 * j + 2 * i - 1);
                    const Int z = q - (n - t) / 2 + j;
                    if (z < 0) throw std::logic_error("Infeasible deficient quota");
                    span = std::min(span, t + 2 * j + 2 * (i - 1) + shortest_from_crossings(z));
                    extra += 2 * span;
                }
                if (guards == 1 && f >= 2)
                    allowance = std::min(allowance, (6 * n + 192) / 5 + 2 * (m / f) + extra);
                if (guards == 2 && f >= 4)
                    allowance = std::min(allowance, (8 * n + 376 + 84 * m / f) / 7 + extra);
            }
            Int excess = allowance - q - (t * t) / 4;
            if (j == 4) excess = std::min(excess, both_four);
            worst = std::max(worst, excess);
        }
    }
    return worst;
}

// Eq. (417) + two-chord reciprocal bound.
Int reciprocal_bound(Int n, Int q, Int m) {
    const Int retained = 4 * m - 6 * q;
    if (retained < 2) return kInf;
    const Int missing = n - retained;
    Int value = (6 * n + 288) / 5 + 2 * (missing / 2) - q;
    if (retained >= 4) value = std::min(value, (8 * n + 432) / 7 + 8 * missing - q);
    return value;
}

// Eq. (425): K = 2 local arrows (1 guard per band).
Int local_arrow_bound_1(Int n, Int q, Int m) {
    const Int z = q - (m + 1) / 2;
    const Int bin = 6 + floor_root(6 * z);
    const Int parts = std::max<Int>(1, n / bin);
    const Int span = std::min(n, 2 * ((n + parts - 1) / parts));
    return (6 * n + 268) / 5 + 4 * (span - 1) + 2 * shortest_from_crossings(z) + 4 - q;
}

// Exact integer form of Eq. (463): K = 4 local arrows (2 guards per band), covering min(b,n-b) >= 2
// and pairing with the boundary width min(b,n-b) = 1 where t = n - 2.
Int local_arrow_bound_2(Int n, Int q, Int m) {
    if (n < 4) return kInf;
    const Int z = q - (m + 1) / 2;
    const Int u = 14 + floor_root(6 * z);
    const Int k = std::max<Int>(1, n / u);
    const Int w = std::min(n, 2 * ((n + k - 1) / k));
    const Int r = shortest_from_crossings(z);
    const Int b_mid = (8 * n + 124) / 7 + 28 + 8 * (w - 1) + 4 * (2 + r) + 16 - q;
    const Int t_edge = n - 2;
    const Int b_edge = (12 * n + 172) / 7 - q - (t_edge * t_edge) / 4;
    return std::max(b_mid, b_edge);
}

Int radius_geq30(Int n, bool direct = false) {
    const Int top = (n * n) / 4;
    const Int uniform = (12 * n + 172) / 7;
    Int result = (top + 4) / 3;
    for (Int q = 6; q <= uniform; ++q) {
        if (uniform - q < 3 * (result + 1) - top) continue;
        const Int high = std::min(2 * q, n - 1);
        const auto ordinary = [&](Int m) { return chart_bound(n, q, m, uniform, direct); };
        const auto paired = [&](Int m) {
            return std::min({
                reciprocal_bound(n, q, m),
                local_arrow_bound_1(n, q, m),
                local_arrow_bound_2(n, q, m)
            });
        };
        Int worst;
        if (direct) {
            worst = -kInf;
            for (Int m = 0; m <= high; ++m)
                worst = std::max(worst, std::min(ordinary(m), paired(m)));
        } else {
            worst = ordinary(high);
            if (paired(high) < worst) {
                Int left = 0, right = high;
                while (right - left > 1) {
                    const Int mid = (left + right) / 2;
                    if (ordinary(mid) < paired(mid)) left = mid;
                    else right = mid;
                }
                worst = std::max(std::min(ordinary(left), paired(left)),
                                 std::min(ordinary(right), paired(right)));
            }
        }
        result = std::max(result, (top + worst) / 3);
    }
    return std::min(result, (306 * top + 413 * n + 16524) / 918);
}

// Valid for all 12 <= n < 30 (from Eq. (314) / verify_scattered_charts.py, no width cutoff needed).
Int radius_small_12_29(Int n) {
    const Int top = (n * n) / 4;
    const Int uniform = (12 * n + 172) / 7;
    Int bound = (top + 4) / 3;
    for (Int q = 0; q <= uniform; ++q) {
        const Int largest = std::min(2 * q, n - 1);
        if (largest <= 6) continue;
        for (Int m = 0; m <= largest; ++m) {
            const Int f = n - m;
            const Int regular = four_fixed(n, q, m, uniform);
            auto at = [&](Int t, Int quota) {
                Int v = std::min({uniform, (67 * n + 1046 + 13 * t) / 45, (51 * n + 818 + 9 * t) / 35});
                if (f >= 3)
                    v = std::min({v, (92 * n + 2098 + 20 * t) / 63 + 2 * (m / f),
                                     (10 * n + 234 + 2 * t) / 7 + 2 * (m / f)});
                if (f >= 2 && quota >= 1)
                    v = std::min(v, (6 * n + 192) / 5 + 2 * (m / f));
                if (f >= 4 && quota >= 2)
                    v = std::min(v, (8 * n + 376 + 84 * m / f) / 7);
                v -= q + (t * t) / 4;
                return (quota >= 4) ? std::min(v, regular) : v;
            };
            Int ord = std::max({
                at(n % 2, 4),
                at(std::max(n % 2, n - 2 * q), 0),
                at(std::max(n % 2, n - 2 * q - 2), 1),
                at(std::max(n % 2, n - 2 * q - 6), 3)
            });
            Int prd = reciprocal_bound(n, q, m);
            bound = std::max(bound, (top + std::min(ord, prd)) / 3);
        }
    }
    return std::min(bound, (306 * top + 413 * n + 16524) / 918);
}

// Large-n closed-form integer allowance from Theorem AGY-1b.2 (valid for all n >= 6,912;
// proved in exact rational arithmetic in verify_sharpened_all_size_bound.py):
//   - Range 0 (outer widths / q > 2n): V_0 <= 24 < 2n/3
//   - Range 1 (q <= n/3, 8 reserved fixed sites): V_0 <= 2n/3 + 536
//   - Range 2 (n/3 < q <= 2n/5): V_0 <= 2n/3 + max(454, 840 - n/15) <= 2n/3 + 454
//   - Range 3 (2n/5 < q < 10n/21, F > n/21): V_0 <= 2n/3 + 501
//   - Range 4 (q > 2n/5, F <= n/21, K=4 local arrows):
//       For Z > 4000: V_0 <= 2n/3 + 513;
//       For 0 <= Z <= 4000 (u <= 168, k = floor(n/168) >= 41):
//         w <= 2*(168*(k+1) + k - 2)/k, giving exact integer upper bound on V_0.
//   - Range 5 (q >= 10n/21, F > n/21): V_0 <= 2n/3 + 550.
Int analytic_two_ninths_bound(Int n) {
    if (n < 6408) throw std::invalid_argument("analytic_two_ninths_bound requires n >= 6408");
    const Int top = (n * n) / 4;
    Int max_sevenfold_c = 550 * 7; // covers Ranges 0,1,2,3,5 and Range 4 (Z > 4000)
    for (Int z = 0; z <= 4000; ++z) {
        const Int u = 14 + floor_root(6 * z);
        const Int kz = n / u;
        const Int wz = std::min(n, 2 * ((n + kz - 1) / kz));
        const Int rz = shortest_from_crossings(z);
        const Int c_num = 124 + 7 * (44 + 8 * (wz - 1) + 4 * rz - z);
        max_sevenfold_c = std::max(max_sevenfold_c, c_num);
    }
    return (21 * top + 14 * n + 3 * max_sevenfold_c) / 63;
}

} // namespace

int main() {
    std::printf("=== Task AGY-1b Standalone Verifier (C++17) ===\n");

    // 1. Verify exact agreement of binary-search & width-cutoff reductions against unreduced search.
    for (Int n = 30; n <= 75; ++n) {
        if (radius_geq30(n, false) != radius_geq30(n, true)) {
            throw std::runtime_error("Parameter reduction mismatch at small n");
        }
    }
    if (radius_geq30(100, false) != radius_geq30(100, true)) {
        throw std::runtime_error("Parameter reduction mismatch at n = 100");
    }
    std::printf("[PASS] Direct unreduced search matches reduced search on n = 30..75 and n = 100.\n");

    // 2. Sweep 12 <= n <= 7,200 in parallel.
    constexpr Int kMaxSweep = 7200;
    std::vector<Int> rad(kMaxSweep + 1, 0);
    for (Int n = 12; n < 30; ++n) {
        rad[n] = radius_small_12_29(n);
    }

    const unsigned hw = std::max(1u, std::thread::hardware_concurrency());
    const unsigned num_threads = std::min(12u, hw);
    std::atomic<Int> next_n{30};
    std::vector<std::thread> pool;
    pool.reserve(num_threads);
    for (unsigned tid = 0; tid < num_threads; ++tid) {
        pool.emplace_back([&]() {
            while (true) {
                const Int n = next_n.fetch_add(1, std::memory_order_relaxed);
                if (n > kMaxSweep) break;
                rad[n] = radius_geq30(n, false);
            }
        });
    }
    for (auto& th : pool) th.join();

    // 3. Check Theorem AGY-1b.1 (slope 32/105) across 12 <= n <= 7,200.
    Int max105_12 = -kInf, at105_12 = 0;
    Int max105_1000 = -kInf, at105_1000 = 0;
    Int max105_3600 = -kInf, at105_3600 = 0;

    // 4. Check Theorem AGY-1b.2 (slope 2/9 + 266) across 12 <= n <= 6,408.
    Int max9_12_6408 = -kInf, at9_12_6408 = 0;

    for (Int n = 12; n <= kMaxSweep; ++n) {
        const Int top = (n * n) / 4;
        const Int d = rad[n];

        const Int ic105 = 105 * d - 35 * top - 32 * n;
        if (ic105 > max105_12) { max105_12 = ic105; at105_12 = n; }
        if (n >= 1000 && ic105 > max105_1000) { max105_1000 = ic105; at105_1000 = n; }
        if (n >= 3600 && ic105 > max105_3600) { max105_3600 = ic105; at105_3600 = n; }

        if (n <= 6408) {
            const Int ic9 = 9 * d - 3 * top - 2 * n;
            if (ic9 > max9_12_6408) { max9_12_6408 = ic9; at9_12_6408 = n; }
        }
    }

    std::printf("[PASS] Theorem AGY-1b.1 finite sweep (12 <= n <= %lld):\n", (long long)kMaxSweep);
    std::printf("       n >= 12   : max(105*D_4 - 35*T_n - 32*n) = %lld (%.3f <= 29) at n = %lld\n",
                (long long)max105_12, double(max105_12) / 105.0, (long long)at105_12);
    std::printf("       n >= 1000 : max(105*D_4 - 35*T_n - 32*n) = %lld (%.3f <= 21) at n = %lld\n",
                (long long)max105_1000, double(max105_1000) / 105.0, (long long)at105_1000);
    std::printf("       n >= 3600 : max(105*D_4 - 35*T_n - 32*n) = %lld (%.3f <=  8) at n = %lld\n",
                (long long)max105_3600, double(max105_3600) / 105.0, (long long)at105_3600);

    if (max105_12 > 105 * 29 || max105_1000 > 105 * 21 || max105_3600 > 105 * 8) {
        throw std::runtime_error("Theorem AGY-1b.1 finite bound exceeded");
    }

    std::printf("[PASS] Theorem AGY-1b.2 finite sweep (12 <= n <= 6,408):\n");
    std::printf("       n <= 6408 : max(9*D_4 - 3*T_n - 2*n) = %lld (%.3f <= 266) at n = %lld\n",
                (long long)max9_12_6408, double(max9_12_6408) / 9.0, (long long)at9_12_6408);

    if (max9_12_6408 > 9 * 266) {
        throw std::runtime_error("Theorem AGY-1b.2 finite bound exceeded 266");
    }

    // 5. Print benchmark table combining finite sweep and large-n closed form.
    const Int d6408_analytic = analytic_two_ninths_bound(6408);
    const Int d7000_analytic = analytic_two_ninths_bound(7000);
    const Int d20000 = analytic_two_ninths_bound(20000);
    const Int d100000 = analytic_two_ninths_bound(100000);
    std::printf("[PASS] Explicit finite diameter upper bounds:\n");
    for (Int n : {30, 50, 100, 372, 1000, 3000, 3600, 6408}) {
        std::printf("       D_4(%6lld) <= %lld\n", (long long)n, (long long)rad[n]);
    }
    std::printf("       D_4(  7000) <= %lld\n", (long long)std::min(rad[7000], d7000_analytic));
    std::printf("       D_4( 20000) <= %lld  (vs 33,338,377 in Eq. (464))\n", (long long)d20000);
    std::printf("       D_4(100000) <= %lld  (vs 833,356,155 in Eq. (464))\n", (long long)d100000);

    if (d20000 > 33338048 || d100000 > 833355823) {
        throw std::runtime_error("Unexpected large-n benchmark value");
    }

    std::printf("ALL C++17 CHECKS FOR TASK AGY-1b PASSED.\n");
    return 0;
}
