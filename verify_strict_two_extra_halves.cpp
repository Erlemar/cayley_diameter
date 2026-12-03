// Universal natural-offset charges for groups of four nonneutral components.
// Inputs are regenerated and authenticated by verify_strict_two_extra_complete.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {
using Four = std::array<int,4>;
using Eight = std::array<int,8>;
constexpr int Alphabet = 128, Infinity = 100000, Phases = 1296, MaxLength = 42;

int rectangle(int a, int b) {
    int area = a*b;
    return area/3 + area%3 + 2*(std::min(a,b)==1 && area%3) + 2*(area==1);
}

Four digits(int code) {
    Four r{};
    for (int i=3; i>=0; --i) {r[i]=code%6; code/=6;}
    return r;
}

struct Node {
    std::array<int,Alphabet> next{};
    int price = Infinity;
};

struct Half {
    int positive = 0, negative = 0;
    std::array<int,Phases> charge{};
};

class Verifier {
    std::vector<Node> bank{1};
    std::array<int,Alphabet> positive{}, negative{};
    std::map<Four,Half> halves;
    std::array<int,Phases> sums{};

    int line_charge(const Four& atoms, const Four& residues, int flags) const {
        std::array<int,MaxLength> seq{}, last_end{};
        Four marks{};
        int length = 0;
        for (int j=0;j<4;++j) {
            marks[j]=length;
            seq[length++]=atoms[j];
            length+=residues[j]+6*((flags>>j)&1); // Zero is a neutral swapped pair.
        }
        assert(length<=MaxLength);
        std::fill_n(last_end.begin(),length,length);
        // To have a leaf boundary in a required gap, no leaf may contain both
        // of its adjacent nonneutral components. End indices are exclusive.
        for (int j=0;j<3;++j) if(flags&(1<<j))
            for (int i=0;i<=marks[j];++i) last_end[i]=std::min(last_end[i],marks[j+1]);
        std::array<int,MaxLength+1> pos{}, neg{};
        for (int i=0;i<length;++i) {
            pos[i+1]=pos[i]+positive[seq[i]];
            neg[i+1]=neg[i]+negative[seq[i]];
        }
        int cost[MaxLength+1][MaxLength+1];
        for (int i=length-1;i>=0;--i) {
            int node=0;
            for (int j=i+1;j<=length;++j) {
                if(node>=0 && j<=last_end[i]) {
                    int next=bank[node].next[seq[j-1]];
                    node=next ? next : -1;
                } else node=-1;
                int value=node>=0 ? bank[node].price : Infinity;
                for (int cut=i+1;cut<j;++cut) {
                    int first=rectangle(neg[cut]-neg[i],pos[j]-pos[cut]);
                    int second=rectangle(neg[j]-neg[cut],pos[cut]-pos[i]);
                    value=std::min(value,cost[i][cut]+cost[cut][j]+first+second);
                }
                assert(value<Infinity);
                cost[i][j]=value;
            }
        }
        return 3*cost[0][length]-pos[length]*neg[length];
    }

    const Half& table(const Four& atoms) {
        auto [where,fresh]=halves.try_emplace(atoms);
        auto& half=where->second;
        if(fresh) {
            for(int a:atoms) {half.positive+=positive[a];half.negative+=negative[a];}
            for(int code=0;code<Phases;++code) {
                Four r=digits(code);
                int bound=-Infinity;
                for(int flags=0;flags<8;++flags) bound=std::max(bound,line_charge(atoms,r,flags));
                half.charge[code]=bound;
            }
        }
        return half;
    }

    bool affordable(const Half& a,int first,const Half& b,int second) const {
        int g=sums[first], h=sums[second];
        int q=a.positive+g, k=a.negative+g, e=b.positive+h, l=b.negative+h;
        int m=q+e, large=k+l, n=m+large;
        assert(q>=4 && k>=4 && e>=4 && l>=4 && m==10+g+h && large==m+6);
        int cross=2*((q*l)%3+(e*k)%3);
        int turns=(m*large+a.charge[first]+b.charge[second]+cross)/3;
        turns-=turns%2; // Two odd four-site orders, and #swaps = m mod 2.
        return turns<=(n*n/4+4)/3;
    }

public:
    explicit Verifier(std::istream& input) {
        std::string line;
        int entries=0;
        while(std::getline(input,line)) {
            std::istringstream row(line);
            int q,k,c,a; row>>q>>k>>c;
            std::vector<int> seq;
            while(row>>a) {assert(0<=a && a<Alphabet);seq.push_back(a);}
            assert(row.eof() && !seq.empty() && q>0 && k>0 && c>=0);
            if(seq.size()==1) {positive[seq[0]]=q;negative[seq[0]]=k;}
            int node=0;
            for(int x:seq) {
                if(!bank[node].next[x]) {
                    int next=int(bank.size());
                    bank[node].next[x]=next;
                    bank.emplace_back();
                }
                node=bank[node].next[x];
            }
            assert(bank[node].price==Infinity);
            bank[node].price=c;
            ++entries;
        }
        assert(entries==18771 && positive[0]==1 && negative[0]==1);
        for(int i=0;i<Phases;++i) for(int v:digits(i)) sums[i]+=v;
    }

    int certify(int id,const Eight& kernel) {
        std::array<const Half*,8> pieces{};
        for(int i=0;i<8;++i) {
            Four w{};
            for(int j=0;j<4;++j) w[j]=kernel[(i+j)%8];
            pieces[i]=&table(w);
        }
        int open=0;
        for(int a=0;a<Phases;++a) for(int b=0;b<Phases;++b) {
            int l=a,r=b; bool passed=false;
            for(int start=0;start<4;++start) {
                if(affordable(*pieces[start],l,*pieces[start+4],r)) {passed=true;break;}
                // Move the first base-six digit of each half to the end of the other.
                int u=l/216,v=r/216;
                l=6*(l%216)+v; r=6*(r%216)+u;
            }
            if(!passed) {
                std::cout<<"Residual "<<id;
                for(int z:digits(a)) std::cout<<' '<<z;
                for(int z:digits(b)) std::cout<<' '<<z;
                std::cout<<'\n';
                ++open;
            }
        }
        std::cout<<"List "<<id<<" bases "<<Phases*Phases<<" residual "<<open<<'\n';
        return open;
    }

    void write_tables(std::ostream& out) const {
        assert(halves.size()==191);
        for(const auto& [word,half]:halves) {
            for(int a:word) out<<a<<' ';
            out<<'|';
            for(int v:half.charge) out<<' '<<v;
            out<<'\n';
        }
    }
};
}

int main(int argc,char** argv) {
    if(argc!=4) return 2;
    std::ifstream prices(argv[1]),lists(argv[2]);
    std::ofstream tables(argv[3]);
    if(!prices || !lists || !tables) return 2;
    Verifier verifier(prices);
    int id, count=0, residual=0;
    while(lists>>id) {
        Eight kernel{};
        for(int& a:kernel) {lists>>a; assert(lists && a>0 && a<Alphabet);}
        residual+=verifier.certify(id,kernel); ++count;
    }
    assert(lists.eof() && count==153);
    verifier.write_tables(tables);
    std::cout<<"Total "<<count<<" bases "<<1LL*count*Phases*Phases
             <<" residual "<<residual<<'\n';
}
