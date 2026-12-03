// Signed physical words near a rotation, using unused edges of an adjacent word.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include "twentyone_signed_window_screen.hpp"

bool covered_sharp_board(const int*,int);

namespace {
constexpr int sites=21;
using Board=std::array<int,sites>;
using Orders=std::vector<std::vector<int>>;

int pc(int mask) {return __builtin_popcount(unsigned(mask));}
int inversions(const std::vector<int>& p) {
    int mask=0,cost=0;
    for (int y:p) {cost+=pc(mask>>(y+1));mask|=1<<y;}
    return cost;
}

struct Search {
    int cost,cap,width=0;
    SignedWindowScreen screen;
    Board p{};
    std::vector<unsigned char> interval;
    std::vector<int> best;
    std::vector<Orders> outside;
    std::uint64_t orders=0,common=0,previous=0,charts=0;

    Search(const char* path,int k):cost(k),cap(38-k%2),screen(path,cap),interval(1<<sites) {
        for (int s=8;s<=10;++s) for (int o=0;o<sites;++o) {
            int m=0;
            for (int j=0;j<s;++j) m|=1<<((o+j)%sites);
            interval[m]=1;
        }
    }
    bool common_interval() const {
        int mask=0;
        for (int j=0;j<7;++j) mask|=1<<p[j];
        for (int j=0;j<sites;++j) {
            mask|=1<<p[(j+7)%sites];
            int nine=mask|(1<<p[(j+8)%sites]);
            if (interval[mask] || interval[nine] || interval[nine|(1<<p[(j+9)%sites])]) return true;
            mask^=1<<p[j];
        }
        return false;
    }
    void test() {
        ++orders;
        if (common_interval()) {++common;return;}
        int q=-cost,runs=0;
        for (int i=0;i<sites;++i) {
            q+=std::abs(p[i]-i);
            runs+=p[(i+1)%sites]!=(p[i]+1)%sites;
        }
        if (q<=8 || runs<=12-cost%2) {++previous;return;}
        for (int b=0;b<=10;++b) {
            if (b*(sites-b)-q>=100 || b*(sites-b)+cost<=(cost%2?77:80)) continue;
            Board board,inv;
            int travel=0;
            for (int i=0;i<sites;++i) {
                int y=(p[i]+b)%sites,diff=std::abs(i-y);
                board[i]=y;
                inv[y]=i;
                travel+=std::min(diff,sites-diff);
            }
            if (travel<(cost%2?124:135) || travel>(cost%2?183:179)) continue;
            if (!screen.all(board) || !screen.all(inv)) continue;
            ++charts;
            if (!covered_sharp_board(board.data(),cap))
                throw std::runtime_error("Unresolved physical board at cost "+std::to_string(cost));
        }
    }
    void visit(int mask,int used,int left) {
        if (used==width) {
            for (const auto& order:outside[left]) {
                for (int j=0;j<int(order.size());++j) p[width+j]=width+order[j];
                test();
            }
            return;
        }
        int full=(1<<width)-1;
        for (int rest=full^mask;rest;rest&=rest-1) {
            int y=__builtin_ctz(unsigned(rest)),next=mask|(1<<y);
            int remaining=left-pc((full^mask)&((1<<y)-1));
            if (next!=full && next==(1<<(used+1))-1) continue;
            if (remaining<best[next]) continue;
            p[used]=y;
            visit(next,used+1,remaining);
        }
    }
    void long_block(int w) {
        width=w;
        int full=(1<<w)-1;
        best.assign(full+1,1000);
        best[full]=0;
        for (int m=full-1;m>=0;--m) {
            int len=pc(m);
            for (int rest=full^m;rest;rest&=rest-1) {
                int y=__builtin_ctz(unsigned(rest)),next=m|(1<<y);
                if (next!=full && next==(1<<(len+1))-1) continue;
                best[m]=std::min(best[m],pc((full^m)&((1<<y)-1))+best[next]);
            }
        }
        outside.assign(cost+1,{});
        std::vector<int> order(sites-w);
        std::iota(order.begin(),order.end(),0);
        do {
            int k=inversions(order);
            if (k+w-1<=cost) outside[k].push_back(order);
        } while (std::next_permutation(order.begin(),order.end()));
        visit(0,0,cost);
    }
    void three_blocks() {
        std::array<Orders,10> list;
        std::vector<int> order(7);
        std::iota(order.begin(),order.end(),0);
        do {
            int m=0;
            bool indecomposable=true;
            for (int i=0;i<6;++i) {
                m|=1<<order[i];
                if (m==(1<<(i+1))-1) indecomposable=false;
            }
            int k=inversions(order);
            if (indecomposable && k<10) list[k].push_back(order);
        } while (std::next_permutation(order.begin(),order.end()));
        for (int x=6;x<=cost-12;++x) for (int y=6;y<=cost-6-x;++y)
            for (auto& a:list[x]) for (auto& b:list[y]) for (auto& c:list[cost-x-y]) {
                for (int i=0;i<7;++i) {p[i]=a[i];p[7+i]=7+b[i];p[14+i]=14+c[i];}
                test();
            }
    }
    void run() {
        for (int w=14;w<=std::min(sites,cost+1);++w) long_block(w);
        if (cost>=18) three_blocks();
        std::cout<<"Cost "<<cost<<" orders "<<orders<<" common "<<common<<" previous "<<previous
                 <<" charts "<<charts<<" open 0"<<std::endl;
    }
};
}

int main(int argc,char** argv) {
    if (argc!=3) return 2;
    int k=std::stoi(argv[2]);
    if (k<13 || k>20) return 2;
    Search(argv[1],k).run();
}
