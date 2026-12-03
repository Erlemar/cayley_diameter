// Size-specific unrestricted bounds from (516)--(522). Compile as C++17.
#define WRAPPED4_GUARD_LIBRARY
#include "verify_finite_guard_bound.cpp"
#include <array>
#include <iostream>
#include <string>
#include <vector>

namespace {
std::vector<Int> sliding_spans(Int guards, Int limit) {
    const Int budget = 2*guards-1;
    std::vector<Int> positive(limit+1), through(limit+1), spans(limit+1);
    for (Int z=0; z<=limit; ++z) {
        Int best = infinity;
        for (Int a=1; a<=floor_root(z)+2; ++a) {
            best = std::min(best, std::max(a+z/a, a+budget+z/(a+budget)));
        }
        positive[z] = 2*budget+best;
        through[z] = shortest_from_crossings(z);
    }
    for (Int z=0; z<=limit; ++z) {
        for (Int a=0; 2*a<=z; ++a) {
            const Int bin = std::min(positive[a]+through[z-a], positive[z-a]+through[a]);
            spans[z] = std::max(spans[z], 2*bin);
        }
    }
    return spans;
}

Int fixed_seam_bound(Int n, Int q, Int m, Int uniform) {
    const Int fixed = n-m;
    if (5*q>2*n || n-2*q<9 || fixed<8) return infinity;
    // On good widths the comparison bound is 2n/3+952/9+(1750/9)m/F
    // plus t*m/(6F)-floor(t^2/4), at most (m/(6F))^2+1/4.
    const Int f2 = fixed*fixed;
    const Int good = (24*n*f2+3808*f2+7000*m*fixed+m*m+9*f2)/(36*f2);
    const Int t = n-2*q-8;
    return std::max(good, uniform-q-t*t/4);
}

Int diameter_bound(Int n, const std::array<std::vector<Int>,2>& spans) {
    const Int top = n*n/4;
    const Int uniform = (16*n+220)/9;
    Int result = (top+4)/3;
    for (Int q=6; q<=uniform; ++q) {
        if (uniform-q<3*(result+1)-top) continue;
        for (Int m=7; m<=std::min(2*q,n-1); ++m) {
            const Int z = q-(m+1)/2;
            const Int root = shortest_from_crossings(z);
            const Int w1 = std::min(n,spans[0][z]), w2 = std::min(n,spans[1][z]);
            const Int local = std::min((6*n+268)/5+4*(w1-1)+2*root+4-q,
                                       (8*n+124)/7+40+8*(w2-1)+4*root-q);
            const Int edge = uniform-q-(n-2)*(n-2)/4;
            Int allowance = std::min({std::max(local,edge), fixed_seam_bound(n,q,m,uniform),
                                      reciprocal_bound(n,q,m)});
            if (top+allowance<3*(result+1)) continue;
            allowance = std::min(allowance, chart_bound(n,q,m,uniform,false,true));
            result = std::max(result, (top+allowance)/3);
        }
    }
    return result;
}
// A lower bound on this evaluator's output, for comparing two proved upper
// bounds. The selected rows have z=0 and the j=4 central width is feasible
// in its maximization. A lower bound here is not a lower bound on distance.
Int benchmark_witness(Int n, const std::array<std::vector<Int>,2>& spans) {
    const Int top=n*n/4, uniform=(16*n+220)/9;
    Int best=(top+4)/3;
    for (Int q=n/4; q<n/2; ++q) for (Int m : {2*q, 2*q-1}) {
        Int f=n-m, t=n%2;
        Int local=std::min((6*n+268)/5+4*(spans[0][0]-1)+6-q,
                           (8*n+124)/7+40+8*(spans[1][0]-1)+4-q);
        Int price=std::min({local, fixed_seam_bound(n,q,m,uniform), reciprocal_bound(n,q,m)});
        if ((top+price)/3<=best) continue;
        const Int plain=std::min({uniform, (67*n+1046+13*t)/45,
                                  (92*n+2098+20*t)/63+2*(m/f),
                                  (6*n+192)/5+2*(m/f), (8*n+376+84*m/f)/7});
        price=std::min({price, plain-q, four_fixed(n,q,m,uniform)});
        best=std::max(best,(top+price)/3);
    }
    return best;
}

}

int main(int argc, char** argv) {
    const std::array<Int,7> standard = {30,100,372,1000,2000,3000,7000};
    const std::array<Int,7> expected = {95,884,11673,83653,333915,750821,4085053};
    if (argc==4 && std::string(argv[1])=="--witness-range") {
        const Int first=std::stoll(argv[2]), last=std::stoll(argv[3]);
        if (first<30 || last<first || last>100000) throw std::out_of_range("Invalid witness interval");
        const std::array<std::vector<Int>,2> spans = {sliding_spans(1,0), sliding_spans(2,0)};
        for (Int n=first; n<=last; ++n) std::cout << n << ' ' << benchmark_witness(n,spans) << '\n';
        return 0;
    }
    std::vector<Int> sizes;
    if (argc == 1) sizes.assign(standard.begin(), standard.end());
    for (int i = 1; i < argc; ++i) {
        const auto n = std::stoll(argv[i]);
        // The original integer expression for the fixed-seam price uses 24*n^3.
        if (n < 12 || n > 100000) throw std::out_of_range("Use a size from 12 through 100000");
        sizes.push_back(n);
    }
    const Int limit = (16 * *std::max_element(sizes.begin(), sizes.end()) + 220) / 9;
    const std::array<std::vector<Int>,2> spans = {sliding_spans(1,limit), sliding_spans(2,limit)};
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        const Int value = diameter_bound(sizes[i],spans);
        std::cout << "D4(" << sizes[i] << ") <= " << value << std::endl;
        if (argc == 1 && value != expected[i])
            throw std::logic_error("Unrestricted benchmark changed");
    }
}
