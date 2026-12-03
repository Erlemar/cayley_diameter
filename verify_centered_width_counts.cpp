// Permanent of a circular band, retaining only bijections of winding zero.
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    const int n=std::stoi(argv[1]), k=std::stoi(argv[2]);
    if (n<3 || n>21 || n%2!=1 || k<0 || k>6 || 2*k>=n) return 2;
    const int full=(1<<n)-1;
    struct Edge {int bit,winding;};
    std::vector<std::vector<Edge>> allowed(n);
    for (int i=0;i<n;++i) for (int d=-k;d<=k;++d) {
        int raw=i+d, j=(raw+n)%n;
        allowed[i].push_back({1<<j,(raw-j)/n});
    }
    using Row=std::array<std::uint64_t,13>;
    std::vector<Row> counts(full+1);
    counts[0][k]=1;
    for (int mask=0;mask<full;++mask) {
        int i=__builtin_popcount(unsigned(mask));
        for (auto edge:allowed[i]) if (!(mask & edge.bit)) {
            Row& next=counts[mask|edge.bit];
            for (int w=-k;w<=k;++w) {
                auto add=counts[mask][k+w];
                if (!add) continue;
                int index=k+w+edge.winding;
                // Only the first or last k source rows can cross the seam.
                if (index<0 || index>2*k) throw std::runtime_error("Invalid winding");
                if (add>std::numeric_limits<std::uint64_t>::max()-next[index])
                    throw std::overflow_error("Band permanent");
                next[index]+=add;
            }
        }
    }
    std::cout<<n<<' '<<k;
    for (int j=0;j<=2*k;++j) std::cout<<' '<<counts[full][j];
    std::cout<<'\n';
}
