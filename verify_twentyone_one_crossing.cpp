// One connected triangle and six noncrossing gaps on the doubled 21-site circle.
#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include "twentyone_target_phase_masks.hpp"

bool covered_sharp_board(const int*,int);

namespace triangle_gaps {
constexpr int n=21,full=(1<<n)-1;
using Shape=std::array<int,6>;
using Board=std::array<int,n>;
using Phases=std::array<int,2>;
using Word=std::uint64_t;
int bit(int i) {return 1<<i;}
int pc(int x) {return __builtin_popcount(unsigned(x));}

struct GapOrders {
    using Local=std::array<unsigned char,18>;
    std::array<std::vector<Word>,19> words;
    std::array<std::array<std::vector<Local>,2>,19> orders;
    GapOrders() {
        words[0].push_back(0);
        for (int s=1;s<=18;++s) {
            std::function<void(int,int,Word)> append=[&](int x,int marks,Word used) {
                if (x==s) {words[s].push_back(used);return;}
                for (int y=x+1;y<=s;++y) {
                    bool excluded=false;
                    for (int w=8;w<=13 && w<=y;++w) excluded|=bool(marks&bit(y-w));
                    if (excluded) continue;
                    for (Word inside:words[y-x-1])
                        append(y,marks|bit(y),used|((1|(inside<<1))<<(2*x)));
                }
            };
            append(0,1,0);
        }
        for (int s=0;s<=18;++s) for (Word word:words[s]) {
            Local maps[2]{};
            std::array<int,18> stack{};
            int depth=0;
            for (int j=0;j<2*s;++j) {
                if (word&(Word(1)<<j)) {stack[depth++]=j;continue;}
                if (!depth) throw std::runtime_error("Malformed Dyck interval");
                int i=stack[--depth],black=(i%2?j:i)/2,white=(i%2?i:j)/2;
                maps[0][black]=white;
                maps[1][white]=black;
            }
            if (depth) throw std::runtime_error("Unclosed Dyck interval");
            for (int c=0;c<2;++c) orders[s][c].push_back(maps[c]);
        }
    }
};

bool canonical(const Shape& s) {
    for (int sign:{1,-1}) for (int j=0;j<6;++j) {
        Shape shifted;
        for (int i=0;i<6;++i) shifted[i]=s[(j+sign*i+6)%6];
        if (shifted<s) return false;
    }
    return true;
}

struct Gap { int source,target,size,color,smask,tmask; };
struct Window { int origin,direction,known,partial; };
struct Total {
    std::uint64_t shapes=0,orders=0,processed=0,leaves=0,phase_tests=0,charts=0;
};

class Search {
    const GapOrders& catalog;
    TargetPhaseMasks& phases;
    Total& stats;
    Board p{},inverse{};
    std::array<Gap,6> gap{};
    std::vector<int> variables;
    std::array<int,6> level{};
    std::array<std::vector<Window>,7> windows;
    std::array<std::uint64_t,7> volume{};
    static int sites(int start,int length) {
        return TargetPhaseMasks::rotate((1<<length)-1,start);
    }
    void insert(int j,const GapOrders::Local& order) {
        const auto& g=gap[j];
        for (int a=0;a<g.size;++a) {
            int x=(g.source+a)%n,y=(g.target+order[a])%n;
            p[x]=y;inverse[y]=x;
        }
    }
    void make_windows() {
        for (int direction=0;direction<2;++direction) for (int o=0;o<n;++o) {
            int mask=sites(o,10),used=0,fixed=0,partial=0,when=0;
            for (int j=0;j<6;++j) {
                const auto& g=gap[j];
                int dom=direction?g.tmask:g.smask,img=direction?g.smask:g.tmask;
                int part=mask&dom;
                if (!part) continue;
                used|=part;
                if (part==dom) fixed|=img;
                else {partial|=part;when=std::max(when,level[j]);}
            }
            const auto& map=direction?inverse:p;
            for (int b=mask^used;b;b&=b-1) fixed|=bit(map[__builtin_ctz(unsigned(b))]);
            windows[when].push_back({o,direction,fixed,partial});
        }
    }
    void terminal(Phases live) {
        ++stats.leaves;
        int e=0,m=0,u=0,runs=0;
        for (int i=0;i<n;++i) {
            e+=p[i]>i;m+=p[i]!=i;u+=p[i]!=(i+1)%n;
            runs+=p[(i+1)%n]!=(p[i]+1)%n;
        }
        int q=e+1,other=22-q,s=q%2;
        auto earlier=[](int q,int m) {return q<=8 || 2*q-m<=2 || m-q<=2 || (q==10 && m==13);};
        if (!live[s] || earlier(q,m) || earlier(other,u) || runs<=12-s) return;
        for (int bits=live[s];bits;bits&=bits-1) {
            int t=__builtin_ctz(unsigned(bits)),next=(t+1)%n;
            if (t*(n-t)-q>=100 || next*(n-next)-other>=100) continue;
            ++stats.phase_tests;
            Board board,inv;
            int travel=0;
            for (int i=0;i<n;++i) {
                int y=(p[i]+t)%n,d=std::abs(y-i);
                board[i]=y;inv[y]=i;
                travel+=std::min(d,n-d);
            }
            if (travel<(s?124:135) || travel>(s?183:179)) continue;
            if (!phases.graph[s]->all(board) || !phases.graph[s]->all(inv)) continue;
            ++stats.charts;
            if (!covered_sharp_board(board.data(),38-s)) {
                std::cout<<"Open phase "<<t<<" board";
                for (int x:board) std::cout<<' '<<x;
                std::cout<<std::endl;
                throw std::runtime_error("An individual sorting chart remains open");
            }
        }
    }
    void visit(int depth,Phases live) {
        for (const auto& w:windows[depth]) {
            int mask=w.known;
            const auto& map=w.direction?inverse:p;
            for (int b=w.partial;b;b&=b-1) mask|=bit(map[__builtin_ctz(unsigned(b))]);
            int normalized=TargetPhaseMasks::rotate(mask,-w.origin);
            const auto& lookup=w.direction?phases.inverse:phases.direct;
            for (int s=0;s<2;++s) live[s]&=lookup[s][normalized];
            if (!(live[0]|live[1])) {stats.processed+=volume[depth];return;}
        }
        if (depth==int(variables.size())) {++stats.processed;terminal(live);return;}
        int j=variables[depth];
        for (const auto& choice:catalog.orders[gap[j].size][gap[j].color]) {
            insert(j,choice);
            visit(depth+1,live);
        }
    }
public:
    Search(const Shape& s,const GapOrders& lists,TargetPhaseMasks& graphs,Total& totals):
        catalog(lists),phases(graphs),stats(totals) {
        Shape endpoint{};
        int cursor=0;
        for (int j=0;j<6;++j) {
            endpoint[j]=cursor;
            int start=cursor+1,source=(start+1)/2%n,target=(start/2+1)%n;
            gap[j]={source,target,s[j],start%2,sites(source,s[j]),sites(target,s[j])};
            if (s[j]>=2) variables.push_back(j);
            else insert(j,catalog.orders[s[j]][start%2].front());
            cursor+=1+2*s[j];
        }
        if (cursor!=2*n) throw std::runtime_error("Incorrect triangle circumference");
        for (int j=0;j<6;j+=2) {
            int x=endpoint[j]/2,y=(endpoint[(j+3)%6]+1)/2%n;
            p[x]=y;inverse[y]=x;
        }
        std::stable_sort(variables.begin(),variables.end(),[&](int a,int b) {return s[a]<s[b];});
        for (int i=0;i<int(variables.size());++i) level[variables[i]]=i+1;
        volume[variables.size()]=1;
        for (int i=int(variables.size())-1;i>=0;--i)
            volume[i]=volume[i+1]*catalog.words[s[variables[i]]].size();
        make_windows();
        ++stats.shapes;stats.orders+=volume[0];
        visit(0,{full,full});
    }
};

void run(const char* graphs,int part,int parts) {
    GapOrders orders;
    TargetPhaseMasks phases(graphs);
    Shape shape{};
    Total totals;
    int count=0;
    std::function<void(int,int)> enumerate=[&](int j,int remaining) {
        if (j==6) {
            if (remaining || !canonical(shape)) return;
            if ((count++)%parts==part) Search(shape,orders,phases,totals);
            return;
        }
        for (int a=0;a<=remaining;++a) if (!orders.words[a].empty()) {
            shape[j]=a;enumerate(j+1,remaining-a);
        }
    };
    enumerate(0,18);
    if (count!=1465 || totals.processed!=totals.orders) throw std::runtime_error("Incomplete gap census");
    std::cout<<"Shard "<<part<<" of "<<parts<<" shapes "<<totals.shapes<<" orders "<<totals.orders
             <<" processed "<<totals.processed<<" leaves "<<totals.leaves<<" phases "<<totals.phase_tests
             <<" charts "<<totals.charts<<" open 0"<<std::endl;
}
}
int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int k=std::stoi(argv[2]),total=std::stoi(argv[3]);
    if (total<1 || k<0 || k>=total) return 2;
    triangle_gaps::run(argv[1],k,total);
}
