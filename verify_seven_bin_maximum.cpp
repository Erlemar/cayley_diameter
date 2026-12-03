// Direct seven-bin subgroup check at cap 36 using physical charts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <string>
#include <stdexcept>
bool covered_sharp_board(const int*,int);
using Coarse=std::array<int,7>;
bool in_four_bins(const Coarse& y) {
    for(int shift=0;shift<7;++shift)for(int start=0;start<7;++start){
        bool covered=true;
        for(int i=0;i<7;++i)
            if((i+7-start)%7>=4 && y[i]!=(i+shift)%7)covered=false;
        if(covered)return true;
    }
    return false;
}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    int parts=std::stoi(argv[1]),shard=std::stoi(argv[2]);
    if(parts<1 || shard<0 || shard>=parts)return 2;
    Coarse initial;std::iota(initial.begin(),initial.end(),0);
    std::map<Coarse,int> dist{{initial,0}};std::queue<Coarse> todo;todo.push(initial);
    while(!todo.empty()){
        auto y=todo.front();todo.pop();
        for(int i=0;i<7;++i){
            auto v=y;std::swap(v[i],v[(i+1)%7]);
            if(dist.emplace(v,dist.at(y)+1).second)todo.push(v);
        }
    }
    std::array<std::array<int,3>,6> shapes;std::array<int,3> p{0,1,2};
    int q=0;do{shapes[q++]=p;}while(std::next_permutation(p.begin(),p.end()));
    const int sign[6]={0,1,1,0,0,1};
    std::uint64_t canonical=0,covered=0,tested=0,local=0,retained=0,yindex=0;
    for(const auto& entry:dist){
        const auto& y=entry.first;
        int d=entry.second;
        bool least=true;
        for(int j=1;j<7;++j){Coarse image;for(int i=0;i<7;++i)image[i]=(y[(i+j)%7]+7-j)%7;if(image<y)least=false;}
        if(!least || yindex++%parts!=shard)continue;
        ++canonical;
        if(3*d+14+d%2<=36){covered+=139968;continue;}
        ++retained;
        std::array<int,21> board{};
        bool local_coarse=in_four_bins(y);
        auto visit=[&](auto&& self,int i,int parity)->void {
            if(i==7){
                if(parity)return;
                ++tested;
                if(!covered_sharp_board(board.data(),36)){
                    if(!local_coarse)throw std::runtime_error("Uncovered seven-bin board");
                    ++local;
                }
                return;
            }
            for(int j=0;j<6;++j){
                for(int k=0;k<3;++k)board[3*y[i]+shapes[j][k]]=3*i+k;
                self(self,i+1,parity^sign[j]);
            }
        };
        visit(visit,0,d%2);
        if(retained%20==0)std::cerr<<"Processed "<<retained<<" retained representatives tests "<<tested<<" four-bin certificates "<<local<<std::endl;
    }
    std::cout<<"Seven aligned representatives "<<canonical<<" charged analytically "<<covered<<" retained "<<retained
             <<" tested "<<tested<<" four-bin certificates "<<local<<std::endl;
}
