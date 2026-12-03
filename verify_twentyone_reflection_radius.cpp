// Project adjacent paths from a reflection onto two intervals and two named ranks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int n=21, N=1<<n, full=N-1, red=(1<<10)-1, blue=((1<<9)-1)<<11;
int bit(int x) {return 1<<x;}
int pc(int x) {return __builtin_popcount(unsigned(x));}
int norm(int x) {return (x%n+n)%n;}
int relative(int m,int origin) {return (m>>origin)|((m&((1<<origin)-1))<<(n-origin));}
#include "twentyone_partial_window_marks.hpp"

struct Split {int set,a,b;};
std::uint32_t pack(Split s) {return unsigned(s.set)|(unsigned(s.a)<<21)|(unsigned(s.b)<<26);}
Split unpack(std::uint32_t x) {return {int(x&full),int((x>>21)&31),int(x>>26)};}

class ReflectionQuotient {
    int cap;
    PartialMarks marks;
    std::vector<int> rank=std::vector<int>(N,-1),next=std::vector<int>(N);
    std::vector<std::uint64_t> seen;
    std::array<std::array<int,n>,2> intervals{};

    bool insert(Split s) {
        int complement=full^s.set;
        int a=pc(complement&(bit(s.a)-1)), b=pc(complement&(bit(s.b)-1))-(s.a<s.b);
        int id=(rank[s.set]*11+a)*10+b;
        auto& word=seen[id/64];
        std::uint64_t flag=std::uint64_t{1}<<(id%64);
        if (word&flag) return false;
        word|=flag;
        return true;
    }
    bool permits(int mask,int o,int first,int last,int after,int before) const {
        auto site=[&](int x){return x<0 ? -1 : norm(x-o);};
        int m=relative(mask,o),z=site(before);
        return next[m] && (z<0 || (next[m]&bit(z))) &&
               marks.permits(m,site(first),site(last),site(after),z);
    }
    bool escapes(Split s) const {
        int other=full^s.set^bit(s.a)^bit(s.b);
        if (pc(s.set&red)>4+(cap==37) || pc(other&blue)>4) return false;
        if (!permits(s.set,0,-1,-1,s.a,s.b) ||
            !permits(other|bit(s.a),10,s.a,-1,s.b,-1) ||
            !permits(other|bit(s.b),11,-1,s.b,-1,s.a)) return false;
        // Every bijection between the source and destination parts must put
        // at least the following number of ranks in an aligned interval.
        for (int k=0;k<2;++k) for (int arc:intervals[k]) {
            int same=std::max(0,pc(arc&red)+pc(arc&s.set)-10)
                +std::max(0,pc(arc&blue)+pc(arc&other)-9)
                +int((arc&bit(10)) && (arc&bit(s.a)))
                +int((arc&bit(20)) && (arc&bit(s.b)));
            if (9+k-same<(k==1 && cap==38 ? 6 : 5)) return false;
        }
        for (int left=s.set;left;left&=left-1) {
            int first=__builtin_ctz(unsigned(left));
            bool right_ok=false;
            for (int v=other;v;v&=v-1) {
                int x=__builtin_ctz(unsigned(v));
                if (permits(other|bit(s.b),11,x,s.b,first,s.a)) {right_ok=true;break;}
            }
            if (!right_ok) continue;
            for (int last_bits=s.set^bit(first);last_bits;last_bits&=last_bits-1) {
                int last=__builtin_ctz(unsigned(last_bits));
                if (!permits(s.set,0,first,last,s.a,s.b)) continue;
                for (int v=other;v;v&=v-1) {
                    int x=__builtin_ctz(unsigned(v));
                    if (permits(other|bit(s.a),10,s.a,x,s.b,last)) return true;
                }
            }
        }
        return false;
    }
public:
    ReflectionQuotient(int budget,const std::string& graph):cap(budget) {
        int count=0;
        for (int m=0;m<N;++m) if (pc(m)==10) rank[m]=count++;
        seen.resize((110*count+63)/64);
        std::ifstream in(graph);
        int m,mirror,step,v;
        while (in>>m>>mirror>>step) {
            if (m<0 || m>=N || rank[m]<0) throw std::runtime_error("Invalid root mask");
            next[m]=step;
            for (int i=0;i<10;++i) if (!(in>>v)) throw std::runtime_error("Missing endpoints");
        }
        if (!in.eof()) throw std::runtime_error("Incomplete root graph");
        marks.load((graph+".bin").c_str());
        for (int k=0;k<2;++k) for (int j=0;j<n;++j)
            for (int d=0;d<9+k;++d) intervals[k][j]|=bit((j+d)%n);
    }

    void run(int budget,std::ostream& candidates) {
        // Reflection i -> 9-i fixes both parts and interchanges their two exterior ranks.
        Split identity{red,20,10};
        insert(identity);
        std::vector<std::uint32_t> front{pack(identity)},following;
        for (int distance=0;distance<=budget;++distance) {
            std::uint64_t open=0;
            for (auto value:front) {
                Split s=unpack(value);
                if (escapes(s)) {
                    ++open;
                    candidates<<distance<<' '<<s.set<<' '<<s.a<<' '<<s.b<<'\n';
                }
                if (distance==budget) continue;
                int changed=s.set^relative(s.set,1);
                changed|=bit(s.a)|bit(norm(s.a-1))|bit(s.b)|bit(norm(s.b-1));
                for (;changed;changed&=changed-1) {
                    int i=__builtin_ctz(unsigned(changed)),j=(i+1)%n;
                    auto move=[&](int x){return x==i?j:(x==j?i:x);};
                    int new_mask=s.set;
                    if (bool(s.set&bit(i))!=bool(s.set&bit(j))) new_mask^=bit(i)|bit(j);
                    Split next_state{new_mask,move(s.a),move(s.b)};
                    if (insert(next_state)) following.push_back(pack(next_state));
                }
            }
            std::cout<<"Radius "<<distance<<" quotient "<<front.size()<<" possible "<<open<<std::endl;
            front.swap(following);
            following.clear();
        }
    }
};
}

int main(int argc,char** argv) {
    if (argc!=5) return 2;
    int cap=std::stoi(argv[1]),radius=std::stoi(argv[3]);
    if ((cap!=37 && cap!=38) || radius<0 || radius>110) return 2;
    std::ofstream out(argv[4]);
    if (!out) return 1;
    ReflectionQuotient search(cap,argv[2]);
    search.run(radius,out);
    return out ? 0 : 1;
}
