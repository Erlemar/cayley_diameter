// Price all bijections between prescribed triple grids on 21 labeled sites.
#include "twentyone_signed_window_screen.hpp"
#include <numeric>
bool covered_sharp_board(const int*,int);
namespace {
constexpr int size=21,bins=7;
using Board=std::array<int,size>;
using Coarse=std::array<int,bins>;
struct Search {
    const SignedWindowScreen& even;
    const SignedWindowScreen& odd;
    int s;
    std::array<std::array<int,3>,6> shapes;
    int at[7][6][3]{},edges[7][6][6]{},u[7]{};
    Coarse y;
    std::array<std::array<int,3>,7> target{};
    int target_sign=0;
    void set_target(int distance,int mask){
        for(int i=0;i<bins;++i)for(int j=0;j<3;++j)target[i][j]=3*i+j;
        if(distance){
            std::array<int,6> old{0,1,2,3*distance,3*distance+1,3*distance+2};
            int a=0,b=0;
            for(int i=0;i<6;++i)if(mask&(1<<i))target[0][a++]=old[i];else target[distance][b++]=old[i];
            if(a!=3 || b!=3)throw std::runtime_error("invalid triple pair");
        }
        target_sign=0;
        for(int i=0;i<21;++i)for(int j=0;j<i;++j)target_sign^=target[j/3][j%3]>target[i/3][i%3];
    }
    using Count=std::uint64_t;
    Count reps=0,boards=0,paired=0,forward=0,both=0,tests=0,open=0;
    const std::array<int,6> parity{0,1,1,0,0,1};
    Search(const SignedWindowScreen& e,const SignedWindowScreen& o,int offset):even(e),odd(o),s(offset){
        std::array<int,3> p{0,1,2};
        int i=0;do {shapes[i++]=p;} while(std::next_permutation(p.begin(),p.end()));
    }
    int canonical()const {
        int orbit=1;
        for(int d=1;d<7;++d){
            Coarse image;
            for(int i=0;i<7;++i)image[i]=(y[(i+d)%7]+7-d)%7;
            if(image<y)return 0;
            if(image!=y)orbit=7;
        }
        return orbit;
    }
    void visit(int depth,int viable,int sign){
        if(depth==7){
            int last=(3*6)%7;
            if(!(edges[last][u[last]][u[0]]&viable&(1<<sign)))return;
            ++paired;Board pos{},inverse{};
            for(int i=0;i<bins;++i)for(int j=0;j<3;++j){int site=at[i][u[i]][j];pos[3*i+j]=site;inverse[site]=3*i+j;}
            auto& test=sign?odd:even;
            if(!test.all(pos))return;
            ++forward;if(!test.all(inverse))return;
            ++both;
            int travel=0;
            for(int r=0;r<size;++r){int v=std::abs(pos[r]-r);travel+=std::min(v,size-v);}
            if(travel<(sign?124:135) || travel>(sign?183:179))return;
            ++tests;
            if(!covered_sharp_board(inverse.data(),sign?37:38)){
                ++open;std::cout<<"Open "<<s<<" "<<sign<<" ";
                for(int x:y)std::cout<<x;std::cout<<' ';for(int x:u)std::cout<<x;
                for(int x:inverse)std::cout<<' '<<x;
                std::cout<<std::endl;
            }
            return;
        }
        int i=(3*depth)%7,prev=(i+4)%7;
        for(int t=0;t<6;++t){
            int flags=viable;
            if(depth)flags&=edges[prev][u[prev]][t];
            if(flags){u[i]=t;visit(depth+1,flags,sign^parity[t]);}
        }
    }
    void price(int orbit){
        ++reps;boards+=orbit*279936ULL;
        int base_sign=target_sign;
        for(int i=0;i<7;++i) {
            for(int j=0;j<i;++j)base_sign^=y[j]>y[i];
            for(int t=0;t<6;++t)for(int k=0;k<3;++k)at[i][t][k]=(target[y[i]][shapes[t][k]]+s)%size;
        }
        for(int i=0;i<7;++i) {
            int o=3*i+1,j=(i+3)%7,mask=0;
            for(int d=1;d<=2;++d)for(int k=0;k<3;++k)mask|=1<<at[(i+d)%7][0][k];
            for(int a=0;a<6;++a)for(int b=0;b<6;++b) {
                int m=mask|(1<<at[i][a][1])|(1<<at[i][a][2])|(1<<at[j][b][0])|(1<<at[j][b][1]);
                int A=at[i][a][1],B=at[j][b][1],C=at[j][b][2],Z=at[i][a][0];
                edges[i][a][b]=int(even.pass(o,m,A,B,C,Z))+2*int(odd.pass(o,m,A,B,C,Z));
            }
        }
        visit(0,3,base_sign);
    }
};
}
int main(int argc,char** argv) {
    if(argc!=6)return 2;
    int s=std::stoi(argv[2]),distance=std::stoi(argv[3]),parts=std::stoi(argv[4]),shard=std::stoi(argv[5]);
    if(s<0 || s>2 || distance<0 || distance>3 || parts<1 || shard<0 || shard>=parts)return 2;
    SignedWindowScreen even(argv[1],38),odd(argv[1],37);
    Search test(even,odd,s);
    int ordinal=0;
    for(int mask=1;mask<64;++mask){
        if(!(mask&1) || pop(mask)!=3 || (distance==0)!=(mask==7))continue;
        test.set_target(distance,mask);
        std::iota(test.y.begin(),test.y.end(),0);
        do {
            int orbit=distance?1:test.canonical();
            if(orbit && ordinal++%parts==shard){
                test.price(orbit);
                if(test.reps%500==0)std::cerr<<"Through "<<test.reps<<" terminal tests "<<test.tests<<" open "<<test.open<<std::endl;
            }
        }while(std::next_permutation(test.y.begin(),test.y.end()));
    }
    std::cout<<"Phase "<<s<<" separation "<<distance<<" shard "<<shard<<" representatives "<<test.reps<<" boards "<<test.boards
             <<" after pair edges "<<test.paired<<" forward "<<test.forward<<" both "<<test.both
             <<" tests "<<test.tests<<" open "<<test.open<<std::endl;
}
