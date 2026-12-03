// Exact parity counts of completions of a straight triple having no second start.
// A suffix automaton also detects a legal turn to a disjoint odd straight four.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using Word = std::vector<int>;
using Counts = std::array<std::uint64_t, 2>;
using Patterns = std::map<Word, unsigned>;
static int residue(int x, int n) {return (x % n + n) % n;}
static int population(unsigned a) {return __builtin_popcount(a);}

using Geometries = std::map<int,Word>;
static Patterns patterns(int n, int shift, const Geometries& widths) {
    Patterns results;
    for (const auto& [width,destinations]:widths)
      for (int r=3; r+width<=n; ++r) for (int d:destinations)
        for (int site=0; site<n; ++site) for (int direction:{-1,1}) {
            Word pins(n,-1), window;
            bool valid=true;
            for(int i=0;i<3;++i) {
                pins[i]=(shift+i)%n;
                if(residue(pins[i]-site,n)<4) valid=false;
            }
            if(!valid) continue;
            for(int j=0;j<width;++j) {
                int desired=residue(r+j+d,n);
                if(residue(desired-shift,n)<3) valid=false;
                int k=residue(desired-site,n);
                int from=k<4?(site+residue(k+direction,4))%n:desired;
                pins[r+j]=from;
                window.push_back(from);
            }
            if(!valid) continue;
            for(int a=1;a<n;++a) if(pins[a]>=0 && pins[(a+1)%n]==(pins[a]+1)%n &&
                                      pins[(a+2)%n]==(pins[a]+2)%n) valid=false;
            if(valid) results[window] |= 1u << (r+width-1);
        }
    Patterns minimal=results;
    for(const auto& [w,ends]:results) for(int h=3;h<int(w.size());++h)
        for(int j=0;j+h<=int(w.size());++j) {
            auto it=results.find(Word(w.begin()+j,w.begin()+j+h));
            if(it!=results.end())
                minimal[w] &= ~(it->second << (int(w.size())-j-h));
        }
    for(auto it=minimal.begin();it!=minimal.end();)
        if(!it->second) it=minimal.erase(it); else ++it;
    return minimal;
}

struct Step {int target; bool triple; unsigned ends;};

class Avoidance {
    int n, shift;
    Word free_sites;
    std::vector<std::vector<Step>> transitions;
public:
    Avoidance(int size,int displacement,const Patterns& forbidden):n(size),shift(displacement) {
        std::set<Word> suffixes{{}};
        for(int x=0;x<n;++x) {
            suffixes.insert({x});
            suffixes.insert({x,(x+1)%n});
            if(residue(x-shift,n)>=3) free_sites.push_back(x);
        }
        for(const auto& [p,ignored]:forbidden)
            for(int l=1;l<int(p.size());++l) suffixes.emplace(p.begin(),p.begin()+l);
        std::map<Word,int> ids;
        for(const auto& s:suffixes) {int i=int(ids.size()); ids.emplace(s,i);}
        if(ids.at({})!=0) throw std::logic_error("Empty suffix");
        transitions.resize(ids.size(),std::vector<Step>(n));
        for(const auto& [s,id]:ids) for(int x=0;x<n;++x) {
            Word next=s;
            next.push_back(x);
            const int l=int(next.size());
            bool triple=l>=3 && next[l-2]==(next[l-3]+1)%n && x==(next[l-2]+1)%n;
            unsigned ends=0;
            for(int h=3;h<=l;++h) {
                auto it=forbidden.find(Word(next.end()-h,next.end()));
                if(it!=forbidden.end()) ends|=it->second;
            }
            while(!ids.count(next)) next.erase(next.begin());
            transitions[id][x]={ids.at(next),triple,ends};
        }
    }

    Counts count() const {
        const int f=int(free_sites.size()), states=int(transitions.size()), full=(1<<f)-1;
        std::vector<std::vector<int>> layers(f+1);
        std::vector<int> index(full+1);
        for(int m=0;m<=full;++m) {
            auto& group=layers[population(m)];
            index[m]=int(group.size());group.push_back(m);
        }
        int initial=0, seen=0, parity=0;
        for(int i=0;i<3;++i) {
            int x=(shift+i)%n;
            parity^=population(unsigned(seen)>>(x+1))&1;
            seen|=1<<x;
            initial=transitions[initial][x].target;
        }
        std::vector<Counts> current(states);
        current[initial][parity]=1;
        for(int k=0;k<f;++k) {
            std::vector<Counts> next(layers[k+1].size()*states);
            for(int m:layers[k]) {
                const Counts* row=&current[size_t(index[m])*states];
                for(int available=full^m;available;available&=available-1) {
                    int j=__builtin_ctz(unsigned(available)), x=free_sites[j];
                    int toggle=(population(unsigned(m)>>(j+1))+population(unsigned(seen)>>(x+1)))&1;
                    Counts* dest=&next[size_t(index[m|(1<<j)])*states];
                    for(int st=0;st<states;++st) {
                        if(!(row[st][0]|row[st][1])) continue;
                        const auto &edge=transitions[st][x];
                        if(edge.triple || (edge.ends & (1u << (k+3)))) continue;
                        auto& c=dest[edge.target];
                        c[toggle]+=row[st][0]; c[1-toggle]+=row[st][1];
                    }
                }
            }
            current.swap(next);
        }
        Counts total{};
        for(int st=0;st<states;++st) {
            int state=st;
            bool closed=true;
            for(int j=0;j<2;++j) {
                const auto& edge=transitions[state][(shift+j)%n];
                if(edge.triple) closed=false;
                state=edge.target;
            }
            if(closed) for(int p=0;p<2;++p) total[p]+=current[st][p];
        }
        return total;
    }
};

static Counts literal(int n,int d,const Patterns& forbidden) {
    Word p(n),free;
    for(int i=0;i<3;++i) p[i]=(d+i)%n;
    for(int x=0;x<n;++x) if(residue(x-d,n)>=3) free.push_back(x);
    Counts result{};
    do {
        std::copy(free.begin(),free.end(),p.begin()+3);
        bool ok=true;
        for(int i=1;i<n;++i) if(p[(i+1)%n]==(p[i]+1)%n && p[(i+2)%n]==(p[i]+2)%n) ok=false;
        for(int i=3;i<n && ok;++i) for(int h=3;h<=5 && i+h<=n;++h) {
            auto it=forbidden.find(Word(p.begin()+i,p.begin()+i+h));
            if(it!=forbidden.end() && (it->second & (1u<<(i+h-1)))) ok=false;
        }
        if(ok) {
            int sign=0;
            for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) sign^=p[i]>p[j];
            ++result[sign];
        }
    } while(std::next_permutation(free.begin(),free.end()));
    return result;
}

static void audit(int n,int d,bool all_runs) {
        Geometries geometries{{4,n==21?Word{-9,-8,8,9}:Word{-2,-1,1,2}}};
        if(all_runs) {
            int triples=n==21?5:1, fours=n==21?6:1, fives=n/2;
            for(int s=-triples;s<=triples;++s) geometries[3].push_back(s);
            for(int s=-fours;s<=fours;++s) geometries[4].push_back(s);
            for(int s=-fives;s<=fives;++s) geometries[5].push_back(s);
        }
        auto forbidden=patterns(n,d,geometries);
        int events=0;for(const auto& entry:forbidden) events+=population(entry.second);
        auto base=Avoidance(n,d,{}).count();
        auto remaining=Avoidance(n,d,forbidden).count();
        if(n<=11 && (base!=literal(n,d,{}) || remaining!=literal(n,d,forbidden)))
            throw std::logic_error("Literal small-board counts disagree");
        if(n==21 && ((!all_runs && d==10 && events!=267) || (all_runs && events!=1305) ||
                     21*base[0]!=57126392663923548ull))
            throw std::logic_error("Triple profile or physical event disagreement");
        if(n==21) {
            std::uint64_t expected=d==9 ? (all_runs?400994256474818ull:8347206219226ull)
                                        : (all_runs?397116450265716ull:8683630786866ull);
            if(base[0]-remaining[0]!=expected) throw std::logic_error("Protected even union");
        }
        std::cout<<"Sites "<<n<<" shift "<<d<<" all runs "<<all_runs<<" patterns "<<events<<" unique "<<base[0]<<' '<<base[1]
                 <<" avoiding "<<remaining[0]<<' '<<remaining[1]<<" in union "
                 <<base[0]-remaining[0]<<' '<<base[1]-remaining[1]<<std::endl;
}

int main() {
    for(int n:{9,11,21}) for(int d:{n/2-1,n/2}) for(bool all_runs:{false,true}) audit(n,d,all_runs);
}
