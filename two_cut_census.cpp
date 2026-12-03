// Exhaust the two-sided orbit of a rotation using linear four-window moves.
// Build with a C++17 compiler at -O3. Usage: two_cut_census n offset.
// Sizes five through twelve are supported. The twelve-site distance array uses 479 MB.
#include "two_cut_census.hpp"

int main(int argc,char** argv) {
    bool words=argc==4 && std::string(argv[3])=="--words";
    bool layers=argc==4 && std::string(argv[3])=="--layers";
    bool tail=argc==5 && std::string(argv[3])=="--tail";
    if (argc!=3 && !words && !layers && !tail) { std::cerr << "Usage: two_cut_census n offset [--words | --layers | --tail minimum]\n"; return 2; }
    int n=std::atoi(argv[1]), b=std::atoi(argv[2]);
    if (n<5 || n>12 || b<0 || b>=n) return 2;
    Census graph(n);
    graph.check_representation();
    auto distance=graph.explore(b);
    if (layers) return 0;
    if (tail) {
        int minimum=std::stoi(argv[4]);
        for (State v=0;v<graph.total;++v) if (distance[v]>=minimum) {
            std::cout << "order " << int(distance[v]);
            for (int value : graph.decode(v)) std::cout << ' ' << value;
            std::cout << '\n';
        }
        return 0;
    }
    if (words) {
        Order sigma(n), identity(n);
        std::iota(identity.begin(),identity.end(),0);
        while (std::cin >> sigma[0]) {
            for (int i=1;i<n;++i) if (!(std::cin >> sigma[i])) return 2;
            auto sorted=sigma;
            std::sort(sorted.begin(),sorted.end());
            if (sorted!=identity) return 2;
            graph.print_word(sigma,distance);
        }
        return 0;
    }
    int cap=(n*n/4+4)/3;
    State over=0, all_seams=0;
    for (State v=0;v<graph.total;++v) {
        if (distance[v]<=cap) continue;
        ++over;
        Order q=graph.decode(v), x(n);
        for (int i=0;i<n;++i) x[q[i]]=(i+b)%n;
        int best=distance[v];
        for (int seam=1;seam<n;++seam) {
            Order s(n);
            for (int i=0;i<n;++i) s[i]=(x[(i+seam)%n]-seam-b+2*n)%n;
            best=std::min(best,int(distance[graph.inverse(graph.encode(s))]));
        }
        all_seams+=best>cap;
        if (over<=12) {
            std::cout << "Physical source";
            for (int a:x) std::cout << ' ' << a;
            std::cout << "   fixed " << int(distance[v]) << "   best seam " << best << '\n';
        }
    }
    std::cout << "Over bound at fixed seam " << over << ", at all seams " << all_seams << '\n';
}
