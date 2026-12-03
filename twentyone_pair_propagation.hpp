// Signed upper bounds on a fixed-width color mask with one named site of each color.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pair_propagation {
constexpr int max_n=21,max_red=10,max_blue=11;
using Row=std::array<int,max_red>;
using Costs=std::array<std::uint8_t,2*max_red*max_blue>;
int pop(int x) { return __builtin_popcount(unsigned(x)); }
int take(int &s) { int x=__builtin_ctz(unsigned(s)); s&=s-1; return x; }

struct Move {
    int start,n;
    std::array<int,max_n> site{};
    std::array<int,16> difference{};
    Move(int size,int s,int dir):start(s),n(size) {
        for (int x=0;x<n;++x) {
            int d=(x-start+n)%n;
            site[x]=d>=4?x:(start+(d+dir+4)%4)%n;
        }
        for (int v=1;v<16;++v) for (int s=v;s;) {
            int x=(start+take(s))%n;
            difference[v]^=(1<<x)^(1<<site[x]);
        }
    }
    int operator()(int mask) const {
        int v=((mask>>start)|(unsigned(mask)<<(n-start)))&15;
        return mask^difference[v];
    }
};
struct State {
    int mask;
    std::array<std::uint8_t,max_n> ordinal{};
    std::array<std::uint8_t,max_red> red{};
    std::array<std::uint8_t,max_blue> blue{};
    std::array<int,2*max_n> neighbor{};
};
struct Quotient {
    int n,h,all;
    std::vector<int> id;
    std::vector<State> states;
    std::vector<Move> moves;
    std::vector<Costs> costs;

    explicit Quotient(int size):n(size),h(n/2),all((1<<n)-1),id(all+1,-1) {
        for (int m=0;m<=all;++m) if (pop(m)==h) {
            State state{m};
            int r=0,b=0;
            for (int x=0;x<n;++x) {
                if (m&(1<<x)) {state.red[r]=x; state.ordinal[x]=r++;}
                else {state.blue[b]=x; state.ordinal[x]=b++;}
            }
            id[m]=int(states.size()); states.push_back(state);
        }
        for (int i=0;i<n;++i) for (int dir:{-1,1}) moves.emplace_back(n,i,dir);
        for (auto &s:states) for (int g=0;g<2*n;++g) s.neighbor[g]=id[moves[g](s.mask)];
        costs.resize(states.size());
        for (auto &row:costs) row.fill(255);
    }
    int relative(int m,int o) const {
        return (m>>o)|((m&((1<<o)-1))<<(n-o));
    }
    void seed(int m,int a,int c,int sign,int cost) {
        if (m<0 || m>all || a<0 || a>=n || c<0 || c>=n || id[m]<0 || !(m&(1<<a)) ||
            (m&(1<<c)) || sign<0 || sign>1 || cost<sign || cost>255) throw std::runtime_error("invalid seed");
        const auto &s=states[id[m]];
        auto &old=costs[id[m]][(sign*h+s.ordinal[a])*(h+1)+s.ordinal[c]];
        old=std::min<int>(old,cost-((cost-sign)&1));
    }
    void prior_masks(int sign,const char *file) {
        std::ifstream input(file,std::ios::binary);
        std::vector<std::uint8_t> prior(all+1);
        if (!input.read(reinterpret_cast<char*>(prior.data()),all+1) || input.peek()!=EOF)
            throw std::runtime_error("invalid mask prices");
        for (std::size_t i=0;i<states.size();++i) {
            const auto &s=states[i];
            for (int j=0;j<h;++j) for (int k=0;k<=h;++k) {
                int a=s.red[j],c=s.blue[k],augmented=s.mask|(1<<c);
                int price=std::min({prior[s.mask],prior[relative(augmented^(1<<a),1)],
                                     prior[relative(all^augmented,h+1)]});
                if (!price || price==255) throw std::runtime_error("invalid inherited price");
                auto &old=costs[i][(sign*h+j)*(h+1)+k];
                old=std::min<int>(old,price-((price-sign)&1));
            }
        }
    }
    void prior_edges(int cap,const char *path) {
        std::ifstream in(path);
        int m;
        std::vector<Row> possible(states.size());
        while (in>>m) {
            if (m<0 || m>all || id[m]<0) throw std::runtime_error("invalid sliding mask");
            for (int a=0;a<h;++a)
                if (!(in>>possible[id[m]][a])) throw std::runtime_error("invalid sliding edge row");
        }
        if (!in.eof()) throw std::runtime_error("cannot read sliding edges");
        for (std::size_t i=0;i<states.size();++i) {
            const auto &s=states[i];
            for (int a=0;a<h;++a) for (int k=0;k<=h;++k) if (!(possible[i][a]&(1<<s.blue[k]))) {
                auto &v=costs[i][((cap%2)*h+a)*(h+1)+k];
                v=std::min<int>(v,cap);
            }
        }
    }

    void propagate(int cap,const std::string &out,int write_from) const {
        std::array<std::vector<Row>,2> seen{std::vector<Row>(states.size()),std::vector<Row>(states.size())};
        std::vector<Row> current(states.size()),next(states.size());
        std::array<long long,2> total{};
        int first=255;
        for (const auto &row:costs) first=std::min<int>(first,*std::min_element(row.begin(),row.end()));
        for (int d=first;d<=cap;++d) {
            long long added=0; int sign=d%2;
            for (std::size_t i=0;i<states.size();++i) {
                const auto &s=states[i];
                for (int j=0;j<h;++j) {
                    int known=current[i][j];
                    const auto *p=costs[i].data()+(sign*h+j)*(h+1);
                    for (int k=0;k<=h;++k) if (p[k]==d) known|=1<<s.blue[k];
                    int fresh=known&~seen[sign][i][j];
                    current[i][j]=fresh; seen[sign][i][j]|=fresh;
                    added+=pop(fresh);
                }
            }
            total[sign]+=added;
            std::cout<<"Budget "<<d<<" new "<<added<<" covered "<<total[sign]<<" of "
                     <<states.size()*h*(h+1)<<std::endl;
            if (d>=write_from) {
                std::ofstream table(out+std::to_string(d));
                for (std::size_t i=0;i<states.size();++i) {
                    const auto &s=states[i];
                    table<<s.mask;
                    for (int a=0;a<h;++a) table<<' '<<((all^s.mask)&~seen[sign][i][a]);
                    table<<'\n';
                }
                if (!table) throw std::runtime_error("cannot write quotient table");
            }
            if (d==cap) break;
            std::fill(next.begin(),next.end(),Row{});
            for (std::size_t i=0;i<states.size();++i) {
                const auto &s=states[i];
                int active=0;
                for (int j=0;j<h;++j) if (current[i][j]) active|=1<<j;
                if (!active) continue;
                for (int g=0;g<2*n;++g) {
                    const auto &move=moves[g];
                    int dest=s.neighbor[g];
                    const auto &q=states[dest];
                    Row &dst=next[dest];
                    for (int as=active;as;) {
                        int j=take(as),k=q.ordinal[move.site[s.red[j]]];
                        dst[k]|=move(current[i][j]);
                    }
                }
            }
            current.swap(next);
        }
    }
};
}
