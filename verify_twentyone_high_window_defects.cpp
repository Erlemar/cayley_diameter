// Join two consecutive rank groups at an exact relative footrule-minus-inversion budget.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
#include "twentyone_signed_window_screen.hpp"
#ifdef WRAPPED4_PRICE_PREFIXES
#include "twentyone_prefix_certificates.hpp"
#endif

bool covered_sharp_board(const int*,int);

namespace {
constexpr int n=21,full=(1<<n)-1,maximum=15;
int bit(int x) {return 1<<x;}
int size(int m) {return __builtin_popcount(unsigned(m));}
int first(int m) {return __builtin_ctz(unsigned(m));}
int travel(int i,int j) {int d=std::abs(i-j);return std::min(d,n-d);}
using Board=std::array<int,n>;

int exchange_change(int i,int x,int y) {
    return 2*(int(y>i)-int(x>i))-(x<y?1:-1);
}
bool lowers_three(const Board& relative,int start) {
    std::array<int,4> p{};
    for (int j=0;j<4;++j) p[j]=(relative[(start+j)%n]+n-start)%n;
    return exchange_change(0,p[0],p[1])+exchange_change(1,p[0],p[2])+
           exchange_change(2,p[0],p[3])<=-3 ||
           exchange_change(2,p[2],p[3])+exchange_change(1,p[1],p[3])+
           exchange_change(0,p[0],p[3])<=-3;
}

struct Budget {
    short minimum=0;
    unsigned short possible=0;
    std::array<unsigned char,maximum+1> low{},high{};
};
class Block {
    int finish,length,bound,shift;
    std::vector<Budget> table;
public:
    Block(int end,int width,int q,int b):finish(end),length(width),bound(q),shift(b),table(1<<20) {
        // All target masks omit zero, which is prescribed at the source origin.
        table[0].possible=1;
        for (int key=1;key<int(table.size());++key) {
            int mask=key<<1,k=size(mask);
            if (k>length) continue;
            auto& row=table[key];
            row.minimum=200;row.low.fill(255);
            int i=finish-k;
            for (int bits=mask,digit=0;bits;bits&=bits-1,++digit) {
                int y=first(bits);
                row.minimum=std::min<int>(row.minimum,std::abs(i-y)-digit+get(mask^bit(y)).minimum);
            }
            for (int bits=mask,digit=0;bits;bits&=bits-1,++digit) {
                int y=first(bits),cost=travel(i,(y+shift)%n);
                const auto& next=get(mask^bit(y));
                int extra=std::abs(i-y)-digit+next.minimum-row.minimum;
                for (int z=0;z<=bound-extra;++z) if (next.possible&(1<<z)) {
                    int d=z+extra;
                    row.possible|=1<<d;
                    row.low[d]=std::min<int>(row.low[d],cost+next.low[z]);
                    row.high[d]=std::max<int>(row.high[d],cost+next.high[z]);
                }
            }
        }
    }
    const Budget& get(int mask) const {return table[unsigned(mask)>>1];}
    int extra(int mask,int y) const {
        int i=finish-size(mask);
        return std::abs(i-y)-size(mask&(bit(y)-1))+get(mask^bit(y)).minimum-get(mask).minimum;
    }
};

void check_blocks() {
    std::mt19937 rng(12591);
    std::uint64_t rows=0,orders=0;
    for (int shift:{9,10}) for (int end:{10,20}) {
        Block table(end,7,maximum,shift);
        std::vector<int> labels(20);
        std::iota(labels.begin(),labels.end(),1);
        for (int width=1;width<=7;++width) for (int trial=0;trial<12;++trial) {
            std::shuffle(labels.begin(),labels.end(),rng);
            std::vector<int> ys(labels.begin(),labels.begin()+width);
            std::sort(ys.begin(),ys.end());
            int mask=0;
            for (int y:ys) mask|=bit(y);
            const auto& row=table.get(mask);
            int least=200,possible=0;
            std::array<int,maximum+1> low,high{};
            low.fill(255);
            do {
                int contribution=0,distance=0,partial=mask,extra=0;
                for (int k=0;k<width;++k) {
                    int i=end-width+k,y=ys[k];
                    contribution+=std::abs(i-y);
                    distance+=travel(i,(y+shift)%n);
                    for (int l=0;l<k;++l) contribution-=ys[l]>y;
                    extra+=table.extra(partial,y);
                    partial^=bit(y);
                }
                least=std::min(least,contribution);
                if (extra!=contribution-row.minimum || extra<0)
                    throw std::runtime_error("Incorrect telescoping block defect");
                if (extra<=maximum) {
                    possible|=bit(extra);
                    low[extra]=std::min(low[extra],distance);
                    high[extra]=std::max(high[extra],distance);
                }
                ++orders;
            } while (std::next_permutation(ys.begin(),ys.end()));
            if (least!=row.minimum || possible!=row.possible) throw std::runtime_error("Incorrect block minimum");
            for (int z=0;z<=maximum;++z)
                if (low[z]!=row.low[z] || high[z]!=row.high[z]) throw std::runtime_error("Incorrect block travel");
            ++rows;
        }
    }
    Board p;
    std::iota(p.begin(),p.end(),0);
    auto defect=[](const Board& b) {
        int q=0;
        for (int i=0;i<n;++i) {
            q+=std::abs(b[i]-i);
            for (int j=0;j<i;++j) q-=b[j]>b[i];
        }
        return q;
    };
    for (int trial=0;trial<512;++trial) {
        std::shuffle(p.begin(),p.end(),rng);
        int q=defect(p);
        for (int j=0;j<n;++j) {
            Board left=p,right=p;
            for (int k=0;k<4;++k) {
                left[(j+k)%n]=p[(j+(k+1)%4)%n];
                right[(j+k)%n]=p[(j+(k+3)%4)%n];
            }
            if (lowers_three(p,j)!=(std::min(defect(left),defect(right))<=q-3))
                throw std::runtime_error("Incorrect local defect change");
        }
    }
    std::cout<<"Direct block rows "<<rows<<" orders "<<orders<<std::endl;
    std::cout<<"Literal three-unit neighbor tests "<<512*n<<std::endl;
}

int projected(int mask,int j) {
    int bits=bit(j)-1;
    return (mask&bits)|(((mask>>10)&bits)<<j)|(((mask>>20)&1)<<(2*j));
}

class Windows {
    int shift,goal,cap,lower,upper;
    bool prefix_prices, high_neighbor;
    Block a,b;
    SignedWindowScreen screen;
    std::array<int,n> site{};
    Board board{},relative{};
    int root_mask=0;
    std::array<int,n> interval{},red_count{},last_right{};
    std::array<std::vector<unsigned>,10> inverse_origins;
    std::uint64_t masks=0,roots=0,admissible=0,visits=0,full_orders=0,charts=0,open=0;

    void prepare_inverse() {
        for (int j:{4,6,8,9}) inverse_origins[j].resize(11*bit(2*j+1));
        for (int o=0;o<n;++o) {
            interval[o]=screen.g.relative(bit(10)-1,(n-o)%n);
            for (const auto& node:screen.g.nodes) {
                int absolute=screen.g.relative(node.mask,(n-o)%n);
                int red=size(absolute&(bit(10)-1));
                for (int j:{4,6,8,9})
                    inverse_origins[j][(red<<(2*j+1))+projected(absolute,j)]|=bit(o);
            }
        }
    }
    bool inverse_fits(int j) const {
        for (int o=0;o<n;++o) {
            int window=interval[o],value=((window>>board[20])&1)<<(2*j);
            for (int k=0;k<j;++k)
                value|=(((window>>board[k])&1)<<k)|(((window>>board[10+k])&1)<<(j+k));
            if (!(inverse_origins[j][(red_count[o]<<(2*j+1))+value]&bit(o))) return false;
        }
        return true;
    }
    bool ends_fit(int left,int right) const {
        for (int z=left;z;z&=z-1)
            if (last_right[first(z)]&right) return true;
        return false;
    }
    bool run_sorted(int i,int initial) const {
        static constexpr int needed[2][11]={{3,3,3,3,3,3,4,4,5,5,5},{3,3,3,3,3,3,4,5,6,6,7}};
        int length=needed[cap%2][travel(i,board[i])];
        if (i-initial+1<length) return false;
        for (int k=1;k<length;++k)
            if ((board[i-k]+k)%n!=board[i]) return false;
        return true;
    }
    bool fits(int left,int right,int surplus,int paid) const {
        if (surplus<0) return false;
        const auto& u=a.get(left);const auto& v=b.get(right);
        for (int i=0;i<=surplus;++i) if ((u.possible&bit(i)) && (v.possible&bit(surplus-i)))
            if (paid+u.high[i]+v.high[surplus-i]>=lower && paid+u.low[i]+v.low[surplus-i]<=upper) return true;
        return false;
    }
    void terminal() {
        ++full_orders;
        Board inv{};int support=0,runs=0;
        bool involution=true;
        for (int i=0;i<n;++i) {
            inv[board[i]]=i;
            support+=relative[i]!=i;
            involution&=relative[relative[i]]==i;
            runs+=board[(i+1)%n]!=(board[i]+1)%n;
        }
        if (support<=9 || involution || runs<=(cap==37?11:12)) return;
        if (high_neighbor) {
            Board inverse_relative;
            for (int j=0;j<n;++j) inverse_relative[relative[j]]=j;
            for (int j=0;j<n;++j)
                if (lowers_three(relative,j) || lowers_three(inverse_relative,j)) return;
        }
        if (!screen.all(board) || !screen.all(inv)) return;
        ++charts;
        if (!covered_sharp_board(board.data(),cap)) {
            ++open;
            std::cout<<"Unpriced";
            for (int x:board) std::cout<<' '<<x;
            std::cout<<std::endl;
        }
    }
    void search(int j,int left,int right,int first_mask,int surplus,int paid) {
        if (!fits(left,right,surplus,paid)) return;
        ++visits;
        if (j==10) {terminal();return;}
        if (!ends_fit(left,right)) return;
        if (!inverse_origins[j].empty() && !inverse_fits(j)) return;
#ifdef WRAPPED4_PRICE_PREFIXES
        if (prefix_prices && (j==4 || j==6 || j==8)) {
            Board known;
            known.fill(-1);
            known[20]=board[20];
            std::copy_n(board.begin(),j,known.begin());
            std::copy_n(board.begin()+10,j,known.begin()+10);
            if (price_prefixes::covers(root_mask,known,cap)) return;
        }
#endif
        int previous=board[j-1],previous_other=board[j+9];
        int previous_two=j==1?board[20]:board[j-2];
        int second_mask=full^first_mask^bit(previous);
        if (screen.id[screen.g.relative(first_mask,j)]<0 || screen.id[screen.g.relative(second_mask,j+10)]<0) return;
        for (int l=left;l;l&=l-1) {
            int x=first(l),s=surplus-a.extra(left,x);
            if (s<0) continue;
            int px=site[x],cost=paid+travel(j,px);
            board[j]=px;relative[j]=x;
            if (run_sorted(j,0)) continue;
            if (high_neighbor && j>=3 && lowers_three(relative,j-3)) continue;
            for (int r=right;r;r&=r-1) {
                int y=first(r),t=s-b.extra(right,y);
                if (t<0) continue;
                int py=site[y];
                if (!screen.pass(j,first_mask,px,previous_other,py,previous) ||
                    !screen.pass(j+10,second_mask,py,previous_two,previous,previous_other)) continue;
                board[j+10]=py;relative[j+10]=y;
                if (run_sorted(j+10,10)) continue;
                if (high_neighbor && j>=3 && lowers_three(relative,j+7)) continue;
                search(j+1,left^bit(x),right^bit(y),first_mask^bit(px)^bit(py),t,cost+travel(j+10,py));
            }
        }
    }
public:
    Windows(int b_shift,int q,const char* graphs,bool prefixes):shift(b_shift),goal(q),cap(38-q%2),lower(cap==37?124:135),
        upper(cap==37?183:179),prefix_prices(prefixes),high_neighbor(b_shift*(n-b_shift)-q==98),
        a(10,9,q,shift),b(20,10,q,shift),screen(graphs,cap) {
        for (int i=0;i<n;++i) site[i]=(i+shift)%n;
        prepare_inverse();
    }
    bool run(int shard,int pieces) {
        board[0]=shift;relative[0]=0;
        for (int left=2;left<=full;left+=2) {
            if (size(left)!=9) continue;
            int physical=bit(shift);
            for (int z=left;z;z&=z-1) physical|=bit(site[first(z)]);
            if (screen.id[physical]<0) continue;
            if ((masks++)%pieces!=unsigned(shard)) continue;
            root_mask=physical;
            for (int o=0;o<n;++o) red_count[o]=size(physical&interval[o]);
            for (int last=full^left^1;last;last&=last-1) {
                int e=first(last),right=full^left^1^bit(e);
                int phys_b=full^physical^bit(site[e]);
                if (screen.id[screen.g.relative(phys_b,10)]<0) continue;
                ++roots;
                int cross=size(right&~(bit(e+1)-1));
                for (int z=left;z;z&=z-1) cross+=size((right|bit(e))&(bit(first(z))-1));
                int surplus=goal+cross-std::abs(20-e)-a.get(left).minimum-b.get(right).minimum;
                if (surplus>goal) throw std::logic_error("Negative minimum total relative defect");
                int base=travel(0,shift)+travel(20,site[e]);
                if (!fits(left,right,surplus,base)) continue;
                ++admissible;
                board[20]=site[e];relative[20]=e;
                for (int z=right;z;z&=z-1) {
                    int y=first(z);
                    board[10]=site[y];relative[10]=y;
                    for (int l=left;l;l&=l-1) {
                        int last_a=first(l);
                        last_right[last_a]=0;
                        if (!screen.pass(0,physical,shift,site[last_a],site[y],site[e])) continue;
                        for (int v=right^bit(y);v;v&=v-1) {
                            int last_b=first(v);
                            if (screen.pass(10,phys_b,site[y],site[last_b],site[e],site[last_a]))
                                last_right[last_a]|=bit(last_b);
                        }
                    }
                    search(1,left,right^bit(y),physical^bit(shift)^bit(site[y]),surplus-b.extra(right,y),base+travel(10,site[y]));
                }
            }
        }
        std::cout<<"Width "<<shift<<" defect "<<goal<<" shard "<<shard<<" of "<<pieces<<" masks "<<masks
                 <<" roots "<<roots<<" admissible "<<admissible<<" visits "<<visits<<" full "<<full_orders
                 <<" charts "<<charts<<" open "<<open<<std::endl;
        return !open;
    }
};
}
int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--block-controls") {
        check_blocks();
        return 0;
    }
    if (argc!=6 && argc!=7) return 2;
    bool prefixes=argc==7 && std::string(argv[6])=="--prefix";
    if (argc==7 && !prefixes) return 2;
#ifndef WRAPPED4_PRICE_PREFIXES
    if (prefixes) return 2;
#endif
    int b=std::stoi(argv[2]),q=std::stoi(argv[3]),part=std::stoi(argv[4]),parts=std::stoi(argv[5]);
    if (b<1 || b>10 || q<6 || q>maximum || part<0 || parts<=part) return 2;
    return Windows(b,q,argv[1],prefixes).run(part,parts)?0:1;
}
