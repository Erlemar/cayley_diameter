// Integer checks for the unrestricted n/4 finite upper bound and its examples.
#define WRAPPED4_GUARD_LIBRARY
#include "verify_finite_guard_bound.cpp"

int main() {
    // In this sector both fixed quotas are available. The two estimates are
    // (308) and (313), with m <= 2q, retaining their original integer rounding.
    Int maximum=-infinity;
    for (Int n=1000; n<8000; ++n) {
        for (Int q=(n+3)/4; 20*q<=9*n; ++q) {
            const Int f=n-2*q;
            Int bound=std::min(n+(604*f+1738*2*q)/(9*f),
                               ((8*n+376)*f+84*2*q)/(7*f))-q;
            maximum=std::max(maximum,4*bound-3*n);
        }
    }
    std::printf("Largest fourfold intercept in the intermediate sector: %lld\n",
                static_cast<long long>(maximum));
    if (maximum>4*264) throw std::logic_error("Finite sector exceeded its allowance");
    for (Int n=973; n<1000; ++n)
        if (12*radius(n,false,true)>4*(n*n/4)+3*n+1056)
            throw std::logic_error("Small circumference exceeded the universal bound");
    for (Int n : {30,33,50,75,100,372,1000,3000,8000,20000}) {
        Int value=radius(n,false,true);
        if ((n<=75 || n==100) && radius(n,true,true)!=value)
            throw std::logic_error("Unreduced parameter search disagrees");
        std::printf("n=%lld  diameter <= %lld\n",static_cast<long long>(n),
                    static_cast<long long>(value));
    }
}
