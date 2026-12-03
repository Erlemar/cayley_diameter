// Search the anchored complete-sum orders that can exceed the second-distance construction.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>

class AnchoredOrders {
    const int n,half,limit;
    const unsigned all;
    std::uint64_t visits=0,terminals=0,nontrivial=0,violations=0;
    void visit(int i,unsigned unused,unsigned sums,int inv,int energy) {
        ++visits;
        if (i==n) {
            ++terminals;
            if (!inv) return;
            ++nontrivial;
            if (energy%n) throw std::logic_error("Nonintegral centered triple count");
            if (inv-energy/n<half-1) ++violations;
            return;
        }
        int digit=0;
        for (unsigned bits=unused;bits && inv+digit<=limit;bits&=bits-1,++digit) {
            int y=__builtin_ctz(bits),d=y-i;
            unsigned bit=1u<<y,mid=1u<<((i+y)%n);
            if (!(sums&mid)) continue;
            visit(i+1,unused^bit,sums^mid,inv+digit,energy+d*d);
        }
    }
public:
    explicit AnchoredOrders(int size):n(size),half(n/2),limit(3*(half-2)),all((1u<<n)-1) {}
    bool run() {
        visit(1,all^1u,all^1u,0,0);
        std::cout<<"Size "<<n<<" budget "<<limit<<" visits "<<visits<<" terminals "<<terminals
                 <<" nonrotations "<<nontrivial<<" violations "<<violations<<std::endl;
        return !violations;
    }
};
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    int n=std::stoi(argv[1]);
    if (n<5 || n>=31 || !(n%2)) return 2;
    return AnchoredOrders(n).run()?0:1;
}
