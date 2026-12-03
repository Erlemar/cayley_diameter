// Route a red first endpoint and a blue first endpoint through arbitrary physical turns.
#include "twentyone_pair_propagation.hpp"
#include "uniform_bridge_prices.hpp"
namespace {
constexpr int n=21,K=1<<n,full=K-1;
int rot(int m) { return (m>>1)|((m&1)<<(n-1)); }
#include "w4variedchart.hpp"
using pair_propagation::Quotient;
using Price=JointChart::Price;
using Panel=std::array<std::array<Price,12>,12>;
void include(Price &bound,const Price &source) {
    for (std::size_t i=0;i<bound.size();++i) bound[i]=std::max(bound[i],source[i]);
}
void boundaries(Quotient &g,int w,std::ostream *checks=nullptr) {
    int blue=n-w;
    JointChart chart(w,38);
    Panel first_first{},last_last{},blue_ends{};
    for (int a=0;a<w;++a) for (int b=0;b<w;++b) if (a!=b)
    for (int c=0;c<blue;++c) for (int z=0;z<blue;++z) if (c!=z) {
        const auto &p=chart.H[chart.group(a,b,c,z)];
        include(first_first[a][c],p); include(last_last[b][z],p); include(blue_ends[c][z],p);
    }
    for (int t=0;t<n;++t) {
        int s=g.relative((1<<w)-1,(n-t)%n);
        auto add=[&](int mask,int a,int c,int o,const Price &p) {
            for (int sign:{0,1}) {
                int val=p[sign*n+(o-t+n)%n];
                if (!val) throw std::runtime_error("missing projected boundary price");
                g.seed(mask,a,c,sign,val);
                if (checks && (mask+3*a+19*c+13*t+o)%61==0)
                    *checks<<w<<' '<<t<<' '<<o<<' '<<mask<<' '<<a<<' '<<c<<' '<<sign<<' '<<val<<'\n';
            }
        };
        if (w==10) for (int r=0;r<w;++r) for (int k=0;k<blue;++k) {
            int x=(t+r)%n,y=(t+w+k)%n;
            add(s,x,y,0,first_first[r][k]);
            add(s^(1<<x)^(1<<y),y,x,1,last_last[r][k]);
        }
        for (int f=0;f<blue;++f) for (int l=0;l<blue;++l) if (f!=l) {
            int x=(t+w+f)%n,y=(t+w+l)%n;
            if (w==9) add(s|(1<<y),y,x,1,blue_ends[f][l]);
            else add((full^s)^(1<<y),x,y,11,blue_ends[f][l]);
        }
    }
}
}
int main(int argc,char **argv) {
    if (argc==6 && std::string(argv[1])=="--literal") {
        int size=std::stoi(argv[2]),cap=std::stoi(argv[3]);
        if (size<7 || size>21 || size%2==0 || cap<0) return 2;
        Quotient g(size);
        std::ifstream src(argv[4]);
        int m,a,c,p,d;
        while (src>>m>>a>>c>>p>>d) g.seed(m,a,c,p,d);
        if (!src.eof()) return 1;
        g.propagate(cap,argv[5],0);
        return 0;
    }
    if (argc==2 && std::string(argv[1])=="--boundary-check") {
        Quotient g(n);
        for (int w:{9,10}) boundaries(g,w,&std::cout);
        return 0;
    }
    if (argc!=4 || std::string(argv[1])!="--physical") return 2;
    Quotient g(n);
    const std::string prefix=argv[2];
    for (int p:{0,1}) g.prior_masks(p,("fourcut-masks-10-"+std::to_string(p)+".bin").c_str());
    for (int c:{36,37,38}) g.prior_edges(c,(prefix+std::to_string(c)).c_str());
    boundaries(g,9);
    boundaries(g,10);
    g.propagate(38,argv[3],36);
}
