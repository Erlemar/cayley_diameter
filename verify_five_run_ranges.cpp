// Reconstruct the finite five-run charts whose two stable routes exceed the cap.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>

namespace {
using Four = std::array<int,4>;
using Six = std::array<int,6>;
std::uint64_t tested = 0, exceptional = 0;
bool strict = false;

int rectangle(int u,int v) {
    int area=u*v, cost=area/3+area%3;
    if (std::min(u,v)==1) cost+=2*(area%3!=0)+2*(area==1);
    return cost;
}

int gather(const Six& original,const Six& wanted,int count,const Six& length) {
    int remaining=63, price=0;
    for (int i=0;i<count;++i) {
        int block=wanted[i], before=0;
        for (int at:original) {
            if (at==block) break;
            if (remaining&(1<<at)) before+=length[at];
        }
        price+=rectangle(before,length[block]);
        remaining^=1<<block;
    }
    return price;
}

int route(const Four& blocks,const Four& target,const Four& displacement,int c,int d,bool last) {
    Six source{0,1,2,3,4,5}, order=source, lengths{}, front{}, back{};
    std::copy(blocks.begin(),blocks.end(),lengths.begin());
    std::copy(target.begin(),target.end(),order.begin());
    lengths[4]=last?d:c;
    lengths[5]=last?c:d;
    auto selected=[&](int id) {return id<4 ? displacement[id]>=0 : id==4+int(last);};
    int nf=0,nb=0;
    for (int id:order) if (selected(id) && lengths[id]) front[nf++]=id;
    for (int id:source) if (!selected(id) && lengths[id]) back[nb++]=id;
    return gather(source,front,nf,lengths)+gather(order,back,nb,lengths);
}

void check(const Four& target,Four blocks,int fixed) {
    Four delta{};
    int start=0, inversions=0;
    for (int i=0;i<4;++i) {
        int id=target[i];
        delta[id]=start-std::accumulate(blocks.begin(),blocks.begin()+id,0);
        start+=blocks[id];
        for (int j=0;j<i;++j)
            if (target[j]>id) inversions+=blocks[id]*blocks[target[j]];
    }
    int positive=0, negative=0, q=-inversions;
    for (int id=0;id<4;++id) {
        if ((delta[id]==0)!=(fixed==id)) return;
        if (delta[id]>0) positive+=blocks[id];
        if (delta[id]<0) negative+=blocks[id];
        q+=std::abs(delta[id])*blocks[id];
    }
    int moved=positive+negative;
    int maximum_loss=strict ? 54 : 53;
    if (q>maximum_loss || (!strict && (moved<=6 || (fixed<0 && moved<=12)))) return;
    int cutoff=std::max(5,19+negative-positive);
    for (int y=fixed<0?0:1;y<(fixed<0?1:cutoff);++y) {
        if (fixed>=0) blocks[fixed]=y;
        for (int imbalance=-14;imbalance<=14;++imbalance) {
            int loss=q+imbalance*imbalance/4;
            if (loss<=5 || loss>maximum_loss) continue;
            int difference=imbalance-positive-y+negative;
            for (int low=0;low<=10;++low) {
                int c=low+std::max(0,difference), d=low+std::max(0,-difference);
                int w=c+d, n=moved+y+w;
                if (!w || n<15 || (low>4 && n>20) || (strict && n%6!=3)) continue;
                if (!strict && w>=4 && *std::min_element(blocks.begin(),blocks.end())>=4) continue;
                int T=n*n/4, goal=(T+4)/3-int(strict);
                if (T-loss+56<=3*goal) continue;
                ++tested;
                if (std::min(route(blocks,target,delta,c,d,false),route(blocks,target,delta,c,d,true))<=goal)
                    continue;
                ++exceptional;
                for (int id:target) std::cout<<id;
                for (int v:blocks) std::cout<<' '<<v;
                std::cout<<' '<<c<<' '<<d<<' '<<fixed<<' '<<q<<'\n';
            }
        }
    }
}

void enumerate(const Four& target,Four& widths,int fixed,int index,int room) {
    if (index==4) {
        check(target,widths,fixed);
        return;
    }
    if (index==fixed) {
        widths[index]=1;
        enumerate(target,widths,fixed,index+1,room);
    } else {
        for (int w=1;w<=room;++w) {
            widths[index]=w;
            enumerate(target,widths,fixed,index+1,room-w);
        }
    }
}
}

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--strict") strict=true;
    else if (argc!=1) return 2;
    Four target{0,1,2,3}, widths{};
    do {
        if (target.front()==0 || target.back()==3) continue;
        bool merged=false;
        for (int i=0;i<3;++i) if (target[i+1]==target[i]+1) merged=true;
        if (merged || target==Four{1,3,0,2} || target==Four{2,0,3,1}) continue;
        for (int fixed:{-1,1,2}) enumerate(target,widths,fixed,0,strict?108:106);
    } while (std::next_permutation(target.begin(),target.end()));
    std::cout<<"Checked "<<tested<<" exceptional "<<exceptional<<'\n';
}
