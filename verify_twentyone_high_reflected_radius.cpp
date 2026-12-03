// A high reflected radius forces a cut at a label with few ordinary inversions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifndef WRAPPED4_METRIC_ONLY
#include "twentyone_signed_window_screen.hpp"

bool covered_sharp_board(const int*,int);
#endif

namespace {
constexpr int n=21,full=(1<<n)-1,uniform=770;
using Order=std::array<int,n>;
#ifdef WRAPPED4_METRIC_ONLY
int pop(int x) {return __builtin_popcount(unsigned(x));}
#endif
int square_distance(int d) {
    d=(d+2*n)%n;
    d=std::min(d,n-d);
    return d*d;
}
int variance(const Order& h) {
    int sum=0,sq=0;
    for (int z=0;z<n;++z) {sum+=z*h[z];sq+=z*z*h[z];}
    int best=sq-sum*(sum/n);
    for (int z=0;z<n-1;++z) {
        sq+=n*(2*z+n)*h[z];
        sum+=n*h[z];
        best=std::min(best,sq-sum*(sum/n));
    }
    return best;
}

struct HighRadius {
    int threshold,odd,known,limit,inversion_limit,bounds;
    bool metric,pruned;
#ifndef WRAPPED4_METRIC_ONLY
    SignedWindowScreen screen;
#endif
    Order p{};
    std::vector<unsigned char> interval;
    std::vector<int> index,allowed,edges;
    // The first suffix bound counts reversed triples. The other bounds use a center on each diagonal.
    using Bound=std::array<int,3*n+1>;
    std::vector<Bound> suffix;
    std::array<Bound,n*n> fixed{};
    std::array<Order,n> crossing{};
    std::uint64_t visits=0,leaves=0,annulus=0,charts=0;
    HighRadius(const char* graph,int r,int sign,int near,bool seams,bool distances,bool prune):
        threshold(r),odd(sign),known(near),limit(n*(100-r)),inversion_limit(3*(100-r)),
        bounds(1+(seams?3:2)*n),metric(distances),pruned(prune),
#ifndef WRAPPED4_METRIC_ONLY
        screen(graph,38-sign),
#endif
        interval(1<<n),index(1<<n,-1) {
        for (int y=0;y<n;++y) for (int j=0;j<n;++j) {
            int last=-1;
            for (int edge:{j,(j+n/2)%n}) if (edge<y) last=std::max(last,edge);
            crossing[y][j]=(1<<(last+1))-1;
        }
        for (int i=0;i<n;++i) {
            int m=0;
            for (int w=1;w<=(pruned?13:10);++w) {
                m|=1<<((i+w-1)%n);
                if (w>=8) interval[m]=1;
            }
            for (int y=0;y<n;++y) {
                auto& f=fixed[i*n+y];
                f[0]=-(y-i)*(y-i);
                for (int c=0;c<n;++c) {
                    f[1+c]=f[0]-square_distance(i+y-c);
                    f[1+n+c]=-f[0]-square_distance(y-i-c);
                    if (pruned) f[1+2*n+c]=-square_distance(i+y-c)-square_distance(y-i);
                }
            }
        }
        std::vector<int> weight(1<<n);
        for (int m=1;m<=full;++m) {
            int b=m&-m;
            weight[m]=weight[m^b]+__builtin_ctz(unsigned(b))-pop(m)+1;
            if ((m&1) && weight[m]<=inversion_limit && (!pruned || !interval[m])) {
                index[m]=int(allowed.size());
                allowed.push_back(m);
            }
        }
        edges.resize(allowed.size());
        for (size_t ix=0;ix<allowed.size();++ix) {
            int m=allowed[ix];
            for (int rest=full^m;rest;rest&=rest-1) {
                int b=rest&-rest;
                if (index[m|b]>=0) edges[ix]|=b;
            }
        }
        suffix.resize(allowed.size());
        update_suffix();
        if (pruned) propagate();
    }
    Bound charges(int m,int i,int y,int inc) const {
        Bound v=fixed[i*n+y];
        for (int j=0;j<=n;++j) v[j]+=n*inc;
        for (int j=n+1;j<=2*n;++j) v[j]-=n*inc;
        if (!pruned) for (int j=2*n+1;j<bounds;++j)
            v[j]=inc-2*pop((full^m)&crossing[y][j-2*n-1]);
        return v;
    }
    void update_suffix() {
        for (int ix=int(allowed.size())-2;ix>=0;--ix) {
            int m=allowed[ix],i=pop(m);
            auto& row=suffix[ix];
            row.fill(100000);
            for (int rest=edges[ix];rest;rest&=rest-1) {
                int b=rest&-rest,y=__builtin_ctz(unsigned(b)),nx=index[m|b];
                const auto& later=suffix[nx];
                auto value=charges(m,i,y,pop((full^m)&(b-1)));
                for (int j=0;j<bounds;++j) row[j]=std::min(row[j],later[j]+value[j]);
            }
        }
    }
    void propagate() {
        std::vector<Bound> prefix(allowed.size());
        for (int pass=0;pass<5;++pass) {
            for (auto& row:prefix) row.fill(100000);
            prefix.front()=fixed[0];
            bool changed=false;
            for (size_t ix=0;ix<allowed.size();++ix) {
                int m=allowed[ix],i=pop(m);
                for (int rest=edges[ix];rest;rest&=rest-1) {
                    int b=rest&-rest,y=__builtin_ctz(unsigned(b)),next=index[m|b];
                    auto value=charges(m,i,y,pop((full^m)&(b-1)));
                    for (int j=0;j<bounds;++j) value[j]+=prefix[ix][j];
                    if (!possible(value,next)) {edges[ix]^=b;changed=true;continue;}
                    for (int j=0;j<bounds;++j) prefix[next][j]=std::min(prefix[next][j],value[j]);
                }
            }
            if (!changed) break;
            update_suffix();
        }
    }
    bool possible(const Bound& value,int ix) const {
        const auto& next=suffix[ix];
        if (value[0]+next[0]>limit) return false;
        for (int c=0;c<n;++c) {
            if (value[1+c]+next[1+c]>limit-uniform) return false;
            if (value[1+n+c]+next[1+n+c]>-n*(known+2)) return false;
        }
        int extra=pruned?limit-uniform-n*(known+2):100-threshold;
        for (int j=2*n+1;j<bounds;++j)
            if (value[j]+next[j]>extra) return false;
        return true;
    }
    void finish(int inv,int triples) {
        ++leaves;
        if (inv%2!=odd) return;
        Order plus{},minus{};
        int runs=0;
        for (int j=0;j<n;++j) {
            ++plus[(p[j]+j)%n];
            ++minus[(p[j]-j+n)%n];
            runs+=p[(j+1)%n]!=(p[j]+1)%n;
        }
        if (!metric && (runs<=12-odd || *std::max_element(minus.begin(),minus.end())>=12)) return;
        int rho=(1330-triples+variance(plus))/n,tau=(triples+variance(minus))/n;
        if (rho<threshold || tau<=known) return;
        ++annulus;
        if (metric) {
            std::cout<<"Metric witness reflected "<<rho<<" nearest rotation "<<tau<<" board";
            for (int y:p) std::cout<<' '<<y;
            std::cout<<std::endl;
            throw std::runtime_error("Nonempty metric annulus");
        }
#ifndef WRAPPED4_METRIC_ONLY
        for (int t=0;t<n;++t) {
            int used=0,inverted=0,f=0,e=0;
            for (int j=0;j<n;++j) {
                int y=(p[j]+t)%n;
                inverted+=pop(used>>(y+1));used|=1<<y;
                f+=std::abs(y-j);e+=y>j;
            }
            if (f-inverted<=8 || f-inverted==e) return;
        }
        for (int t=0;t<n;++t) {
            int travel=0;
            Order board,inverse;
            for (int j=0;j<n;++j) {
                int y=(p[j]+t)%n,d=std::abs(y-j);
                board[j]=y;inverse[y]=j;travel+=std::min(d,n-d);
            }
            if (travel<(odd?124:135) || travel>(odd?183:179)) continue;
            if (!screen.all(board) || !screen.all(inverse)) continue;
            ++charts;
            if (!covered_sharp_board(board.data(),38-odd)) throw std::runtime_error("Open physical phase");
        }
#endif
    }
    void visit(int m,int i,int inversions,const Bound& value) {
        ++visits;
        if (!possible(value,index[m])) return;
        if (i==n) {finish(inversions,value[0]);return;}
        int endpoints=0;
        for (int k=1;k<=std::min(i,7);++k) endpoints|=1<<p[i-k];
        int choice=pruned?edges[index[m]]:full^m;
        for (int rest=choice;rest;rest&=rest-1) {
            int b=rest&-rest,y=__builtin_ctz(unsigned(b)),next=m|b;
            int inc=pop((full^m)&(b-1));
            if (inversions+inc>inversion_limit || index[next]<0) break;
            int tail=endpoints|b;
            bool common=false;
            for (int w=8;w<=(pruned?13:10) && w<=i+1;++w) {
                if (w>8) tail|=1<<p[i-w+1];
                common|=interval[tail];
            }
            if (!metric && common) continue;
            auto v=charges(m,i,y,inc);
            for (int j=0;j<bounds;++j) v[j]+=value[j];
            p[i]=y;
            visit(next,i+1,inversions+inc,v);
        }
    }
    void run() {
        visit(1,1,0,fixed[0]);
        std::cout<<"Threshold "<<threshold<<" sign "<<odd<<" known "<<known<<" masks "<<allowed.size()
                 <<" visits "<<visits<<" leaves "<<leaves<<" annulus "<<annulus
                 <<" charts "<<charts<<" open 0"<<std::endl;
    }
};
}

int main(int argc,char** argv) {
    if (argc!=5 && argc!=6) return 2;
    std::string option=argc==6?argv[5]:"";
    if (argc==6 && option!="--seams" && option!="--metric" && option!="--pruned") return 2;
#ifdef WRAPPED4_METRIC_ONLY
    if (option!="--metric") return 2;
#endif
    int r=std::stoi(argv[2]),s=std::stoi(argv[3]),k=std::stoi(argv[4]);
    if (r<1 || r>100 || (s!=0 && s!=1) || s!=r%2 || k%2!=s || k<0 || k>20) return 2;
    try {
        HighRadius(argv[1],r,s,k,argc==6,option=="--metric",option=="--pruned").run();
    } catch (const std::runtime_error& e) {
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
