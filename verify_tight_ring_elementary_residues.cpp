// Finite neutral-gap reduction for three-block joins with four through eight excess rights.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int max_blocks=136, missing=100;
int prices[13][531441];
using Counts=std::array<std::uint64_t,5>;
std::array<Counts,9> ledger{};
std::array<int,8> weight{},residue{},gap{};
int marks=0,excess=0;
bool canonical_residues() {
    for(int shift=1;shift<marks;++shift){
        for(int j=0;j<marks;++j){
            int t=(j+shift)%marks;
            int a=100*weight[j]+residue[j];
            int b=100*weight[t]+residue[t];
            if(a!=b){if(b<a)return false;break;}
        }
    }
    return true;
}
int best_charge(const std::array<int,max_blocks>& v,int n,int target) {
    std::array<std::array<int,3>,max_blocks> charge;
    for(int i=0;i<n;++i){
        int code=0;
        for(int k=1;k<=12;++k){
            code=3*code+v[(i+k-1)%n];
            if(k==3||k==6||k==12)charge[i][k==3?0:k==6?1:2]=prices[k][code];
        }
    }
    int best=missing;
    // A tile has at most twelve blocks. Every cyclic tiling has a boundary among these origins.
    for(int origin=0;origin<std::min(n,12);++origin){
        std::array<int,max_blocks+1> dp;
        dp.fill(missing);dp[0]=0;
        for(int j=0;j<n;j+=3){
            const auto &c=charge[(origin+j)%n];
            for(int i=0;i<3;++i){
                int step=3<<i;
                if(j+step<=n && c[i]<missing)dp[j+step]=std::min(dp[j+step],dp[j]+c[i]);
            }
        }
        best=std::min(best,dp[n]);
        if(best<=target)break;
    }
    return best;
}
void lengths(int j) {
    if(j<marks){
        int first=residue[j]?residue[j]:6;
        for(int g=first;g<=17;g+=6){
            gap[j]=g;lengths(j+1);
        }
        return;
    }
    auto &counts=ledger[excess];++counts[1];
    // Canonicalize jointly. A full lexicographic rotation may change the residue
    // representative, so only compare rotations preserving the marked skeleton.
    for(int sh=1;sh<marks;++sh){
        bool same=true;
        for(int i=0;i<marks;++i)if(weight[i]!=weight[(i+sh)%marks]||residue[i]!=residue[(i+sh)%marks]){same=false;break;}
        if(!same)continue;
        for(int i=0;i<marks;++i){int b=gap[(i+sh)%marks];if(b!=gap[i]){if(b<gap[i])return;break;}}
    }
    ++counts[2];
    std::array<int,max_blocks> word{};int n=0;
    for(int i=0;i<marks;++i){word[n]=weight[i];n+=gap[i];}
    if(n%6!=3||n>max_blocks)throw std::logic_error("Invalid reduced circle");
    for(int i=0;i<n;++i)if(word[i]+word[(i+1)%n]+word[(i+2)%n]>2)return;
    ++counts[3];
    int target=(excess*excess/4+4)/3;
    int got=best_charge(word,n,target);
    if(got>target){
        ++counts[4];std::cout<<"Open "<<excess<<' '<<n<<' '<<got<<' ';
        for(int i=0;i<marks;++i)std::cout<<weight[i]<<','<<gap[i]<<' ';
        std::cout<<'\n';
    }
}
void residues(int j,int needed,int sum) {
    if(j==marks){
        if(!needed && sum%6==3 && canonical_residues()){++ledger[excess][0];lengths(0);}
        return;
    }
    for(int r=0;r<6;++r){
        int d=std::min(r,6-r);
        if(d<=needed){residue[j]=r;residues(j+1,needed-d,sum+r);}
    }
}
void weights(int depth,int left) {
    if(!left){marks=depth;residues(0,3,0);return;}
    for(int x=1;x<=std::min(2,left);++x){weight[depth]=x;weights(depth+1,left-x);}
}
}
int main(){
    for(auto& row:prices)std::fill(std::begin(row),std::end(row),missing);
    std::string s;int price;
    while(std::cin>>s>>price){
        if(s.size()!=3 && s.size()!=6 && s.size()!=12)throw std::runtime_error("Invalid tile size");
        int code=0;
        for(char c:s){if(c<'1'||c>'3')throw std::runtime_error("Invalid width");code=3*code+c-'1';}
        if(prices[s.size()][code]!=missing)throw std::runtime_error("Repeated tile");
        prices[s.size()][code]=price;
    }
    for(excess=4;excess<=8;++excess){
        weights(0,excess);
        std::cerr<<"Excess "<<excess;
        for(auto v:ledger[excess])std::cerr<<' '<<v;
        std::cerr<<std::endl;
    }
}
