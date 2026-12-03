// C++17, link -lz. "build DIR LOCAL" generates the small two-part prices.
// "check LOCAL four_grid_words.gz [4|5]" verifies the finite covering argument.
#include "four_grid_words.hpp"
#include <unordered_set>

using namespace four_grid;
using Edges = std::vector<Code>;
constexpr Code pow24[] = {1,24,576,13824,331776,7962624,191102976,4586471424ULL,110075314176ULL};

struct Arc { int vertex, symbol; };

Edges relevant(const Edges& edges, int length, int sign, const Alphabet& alphabet) {
    // Two occurrences of a vertex overlap in length-1 letters. Compute the
    // strongly connected components, then the subgroup of closed-walk weights.
    std::unordered_map<Code,int> ids;
    std::vector<Code> names;
    std::vector<std::vector<Arc>> out;
    std::vector<std::vector<int>> back;
    const auto index = [&](Code name) {
        auto [it, added] = ids.try_emplace(name, int(names.size()));
        if (added) { names.push_back(name); out.emplace_back(); back.emplace_back(); }
        return it->second;
    };
    Code suffix = pow24[length-1];
    for (Code w : edges) {
        int u = index(w/24), v = index(w%suffix);
        out[u].push_back({v,int(w%24)});
        back[v].push_back(u);
    }
    int n = int(names.size());
    std::vector<bool> seen(n);
    Order post;
    for (int u = 0; u < n; ++u) if (!seen[u]) {
        std::vector<std::pair<int,int>> stack{{u,0}};
        seen[u] = true;
        while (!stack.empty()) {
            auto& [v,j] = stack.back();
            if (j==int(out[v].size())) { post.push_back(v); stack.pop_back(); continue; }
            int t = out[v][j++].vertex;
            if (!seen[t]) { seen[t]=true; stack.emplace_back(t,0); }
        }
    }
    Order component(n,-1), potential(n,-1);
    Edges answer;
    for (auto it = post.rbegin(); it != post.rend(); ++it) {
        int root = *it;
        if (component[root]>=0) continue;
        Order stack{root};
        component[root]=root;
        while (!stack.empty()) {
            int v=stack.back();
            stack.pop_back();
            for (int t : back[v]) if (component[t]<0) { component[t]=root; stack.push_back(t); }
        }
        Edges inside;
        unsigned symbols=0;
        int divisor=6;
        potential[root]=0;
        stack.push_back(root);
        while (!stack.empty()) {
            int v=stack.back();
            stack.pop_back();
            for (auto arc : out[v]) if (component[arc.vertex]==root) {
                inside.push_back(24*names[v]+arc.symbol);
                symbols |= 1u<<arc.symbol;
                int value=potential[v]+(alphabet.sign[10+arc.symbol]?1:4);
                if (potential[arc.vertex]<0) { potential[arc.vertex]=value%6; stack.push_back(arc.vertex); }
                divisor = std::gcd(divisor, std::abs(value-potential[arc.vertex]));
            }
        }
        int target=length%3;
        if (target%2!=sign) target+=3;
        constexpr unsigned neighboring=(1u<<0)|(1u<<1)|(1u<<2)|(1u<<6)|(1u<<7);
        if (target%divisor || (symbols&(symbols-1))==0 || (symbols&~neighboring)==0) continue;
        answer.insert(answer.end(),inside.begin(),inside.end());
    }
    return answer;
}

using Changes = std::array<std::vector<std::pair<int,int>>,576>;
Changes coupled_moves(const Alphabet& alphabet) {
    Census graph(8);
    std::vector<std::array<std::uint16_t,20>> moves(graph.total);
    for (State s=0; s<graph.total; ++s) {
        int j=0;
        graph.neighbors(s,[&](State t) { moves[s][j++]=t; return false; });
        if (j!=20) throw std::runtime_error("Unexpected two-sided degree");
    }
    std::array<State,576> roots;
    for (int i=0; i<576; ++i) roots[i]=graph.encode(alphabet.expand(Alphabet::decode(i,2)));
    Changes result;
    for (int i=0; i<576; ++i) {
        std::vector<unsigned char> distance(graph.total,255);
        std::vector<State> front{roots[i]};
        distance[roots[i]]=0;
        for (int d=1; d<=6; ++d) {
            std::vector<State> next;
            for (State v : front) for (State t : moves[v]) if (distance[t]==255) {
                distance[t]=d;
                next.push_back(t);
            }
            front.swap(next);
        }
        for (int j=0; j<576; ++j) if (i!=j && distance[roots[j]]<=6)
            result[i].emplace_back(distance[roots[j]],j);
        std::sort(result[i].begin(),result[i].end());
    }
    return result;
}

struct Cover {
    const SmallCharts& small;
    const Alphabet& alphabet;
    const WordBank& bank;
    const Changes& changes;
    JoinedCharts charts;
    std::vector<Price> bins[5];
    int tau[5][5][17][17]{};
    Cover(const SmallCharts& s, const Alphabet& a, const WordBank& b, const Changes& moves) :
        small(s), alphabet(a), bank(b), changes(moves), charts(s,a) {
        for (int k=1; k<=3; ++k) {
            bins[k].reserve(pow24[k]);
            for (Code w=0; w<pow24[k]; ++w)
                bins[k].push_back(s.at(a.expand(Alphabet::decode(w,k))));
        }
        for (int l=1; l<=4; ++l) for (int r=1; r<=4; ++r)
            for (int j=0; j<=4*l; ++j) for (int u=0; u<=4*r; ++u)
                tau[l][r][j][u]=toll(4*l-j,u)+toll(4*r-u,j);
        bins[4].reserve(pow24[4]);
        for (Code w=0; w<pow24[4]; ++w) bins[4].push_back(ordinary(w,4));
    }
    Price ordinary(Code word,int k) const {
        Price out=empty_price();
        for (int l=1; l<k; ++l) {
            int r=k-l;
            auto& a=bins[l][word/pow24[r]];
            auto& b=bins[r][word%pow24[r]];
            for (int j=0; j<=4*l; ++j) for (int u=0; u<=4*r; ++u)
                out[j+u]=std::min<int>(out[j+u],a[j]+b[u]+tau[l][r][j][u]);
        }
        return out;
    }
    int split_charge(const Order& a, int cut, int e) {
        Order left(a.begin(),a.begin()+cut), right(a.begin()+cut,a.end());
        auto& p=charts.lookup(left);
        auto& q=charts.lookup(right);
        Price z=empty_price();
        JoinedCharts::join(z,e,4*cut,4*(int(a.size())-cut),p,q);
        return z[e];
    }
    void close_costs(std::vector<unsigned char>& price,int k) const {
        int cap=(4*k*k+4)/3, N=int(price.size());
        for (int level=0; level<cap; ++level) for (int id=0; id<N; ++id) if (price[id]==level) {
            for (int j=0; j<k-1; ++j) {
                int place=int(pow24[j]), pair=id/place%576;
                for (auto [cost,other] : changes[pair]) {
                    if (level+cost>cap) break;
                    auto& target=price[id+(other-pair)*place];
                    target=std::min<int>(target,level+cost);
                }
            }
        }
    }
    static int charge(int length,int k,int e) { return 3*length-e*(4*k-e); }
    bool short_core(Code w, int k, int d, int p) const {
        int h=k-3,e=2*h-d;
        if (e<0) return false;
        for (int start=0; start<=3; ++start) {
            Code code=w/pow24[start]%pow24[h];
            int s=alphabet.word_sign(Alphabet::decode(code,h));
            if (bins[h][code][e]+3*(p^s)<=4+d*d) return true;
        }
        return false;
    }
    template<class Pass>
    static Edges keep_failures(const Edges& edges, Pass pass) {
        Edges result;
        for (Code w : edges) if (!pass(w)) result.push_back(w);
        return result;
    }
    bool extendable(const Order& w,int k,int d,int p,const std::vector<unsigned char>& root) {
        int m=k+3, e=2*k-d, threshold=4+d*d-3*(p^alphabet.word_sign(w));
        if (bank.charge(m,d,Alphabet::code(w))<=threshold) return true;
        for (int c=0; c<=k; ++c) {
            Order core(w.begin(),w.begin()+c);
            core.insert(core.end(),w.begin()+c+3,w.end());
            Order three(w.begin()+c,w.begin()+c+3);
            int allowance=threshold-bins[3][Alphabet::code(three)][6];
            Code code=Alphabet::code(core);
            if (c==0 || c==k) {
                if (charge(root[code],k,e)<=allowance) return true;
            } else if (bank.charge(k,d,code,c)<=allowance || split_charge(core,c,e)<=allowance) return true;
        }
        return false;
    }
    static Edges extend(const Edges& edges,int k) {
        std::unordered_map<Code,Order> next;
        for (Code w : edges) next[w/24].push_back(int(w%24));
        Edges current=edges;
        for (int j=0; j<3; ++j) {
            Edges expanded;
            for (Code w : current) {
                auto it=next.find(w%pow24[k-1]);
                if (it!=next.end()) for (int t : it->second) expanded.push_back(24*w+t);
            }
            current.swap(expanded);
        }
        return current;
    }
    void test(int k) {
        int last=k==4?6:9, N=int(pow24[k]);
        std::vector<std::vector<unsigned char>> price(last+1,std::vector<unsigned char>(N));
        std::vector<unsigned char> signs(N);
        for (int w=0; w<N; ++w) {
            signs[w]=signs[w/24]^alphabet.sign[10+w%24];
            Price row=k==4 ? bins[4][w] : ordinary(w,k);
            for (int d=0; d<=last; ++d) {
                int e=2*k-d, length=(row[e]+e*(4*k-e))/3;
                price[d][w]=length;
            }
        }
        for (int d=0; d<=last; ++d) {
            auto& root=price[d];
            int e=2*k-d;
            for (const auto& [word,prices] : bank.entries[k][d]) root.at(word)=std::min(root.at(word),prices[0]);
            if (d<=1) close_costs(root,k);
            for (int p=0; p<2; ++p) {
                Edges initial;
                int cap=(4*k*k+4)/3;
                for (int w=0; w<N; ++w) if (root[w]>cap-(p^signs[w]) && !short_core(w,k,d,p))
                    initial.push_back(w);
                auto first=relevant(initial,k,p,alphabet);
                auto local=keep_failures(first,[&](Code w) {
                    return charts.calculate(Alphabet::decode(w,k),e)[e] <= 4+d*d-3*(p^signs[w]);
                });
                auto core=relevant(local,k,p,alphabet);
                // The only smaller circle before the longer windows apply is m=k.
                // A surviving cycle of this length is represented by its k-letter edge.
                std::unordered_set<Code> contained(core.begin(),core.end());
                int small_cases=0;
                for (Code w : core) if (signs[w]==p) {
                    Code t=w;
                    bool cyclic=true;
                    for (int j=1; j<k && cyclic; ++j) {
                        t=24*(t%pow24[k-1])+t/pow24[k-1];
                        cyclic=contained.count(t)!=0;
                    }
                    small_cases+=cyclic;
                }
                if (small_cases && k!=4) throw std::runtime_error("Uncovered twenty-site cycle");
                auto paths=extend(core,k);
                auto left=keep_failures(paths,[&](Code w) {
                    return extendable(Alphabet::decode(w,k+3),k,d,p,root);
                });
                auto middle=relevant(left,k+3,p,alphabet);
                auto last_edges=keep_failures(middle,[&](Code w) {
                    auto bins=Alphabet::decode(w,k+3);
                    int q=2*(k+3)-d;
                    return charts.calculate(bins,q)[q] <= 4+d*d-3*(p^alphabet.word_sign(bins));
                });
                auto final_edges=relevant(last_edges,k+3,p,alphabet);
                std::cout<<"k "<<k<<" delta "<<d<<" sign "<<p<<" cycles at first pass "<<first.size()
                    <<" local "<<core.size()<<" paths "<<paths.size()<<" joined "<<middle.size()
                    <<" final "<<final_edges.size()<<" small "<<small_cases<<std::endl;
                if (!final_edges.empty()) throw std::runtime_error("Uncovered cyclic grid sequence");
                charts.memo.clear();
            }
        }
    }
};

int main(int argc,char** argv) try {
    if (argc<4) throw std::runtime_error("Use build DIR LOCAL or check LOCAL BANK [4|5]");
    std::string mode=argv[1];
    SmallCharts local;
    if (mode=="build") { local.build(argv[2]); local.write(argv[3]); return 0; }
    if (mode!="check") throw std::runtime_error("Unknown mode");
    local.read(argv[2]);
    Alphabet alphabet;
    WordBank bank(alphabet);
    bank.read(argv[3]);
    std::cout<<"Replayed "<<bank.records<<" physical sorting words"<<std::endl;
    auto changes=coupled_moves(alphabet);
    Cover proof(local,alphabet,bank,changes);
    for (int k : {4,5}) if (argc==4 || std::stoi(argv[4])==k) proof.test(k);
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<std::endl; return 1; }
