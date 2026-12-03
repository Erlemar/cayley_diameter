// Count compatible forward and inverse ten-rank windows around a fixed run.
#include "twentyone_signed_window_screen.hpp"
#include <map>
#include <numeric>
#include <unordered_map>

namespace {
using MarkList=std::array<int,5>;
using Counts=std::array<std::uint64_t,21>;
using Matrix=std::array<Counts,21>;
using Table=std::unordered_map<unsigned,Counts>;
int mod21(int x){return (x+42)%21;}
MarkList marks(int half,int endpoint){return {half-1,half,half-2,half+1,endpoint};}

struct Key {
    int overlap=0,inside=0,low_images=0;
    unsigned pairs=0;
    unsigned pack()const{return overlap | (inside<<4) | (low_images<<9) | (pairs<<14);}
    static Key read(unsigned u){return {int(u&15),int((u>>4)&31),int((u>>9)&31),u>>14};}
};

// Exterior indices 0..7 form the first half. u lists the images of that half.
// The same signature, transposed, is used on the inverse projection.
unsigned signature(int target_half,int count,const MarkList& targets,
                   int u,const MarkList& images,bool inverse){
    Key key;
    key.overlap=pop(u&((1<<target_half)-1));
    for(int j=0;j<count;++j){
        if(u&(1<<targets[j]))key.inside|=1<<j;
        if(images[j]<target_half)key.low_images|=1<<j;
        for(int k=0;k<count;++k)if(images[j]==targets[k]){
            int row=inverse?k:j,column=inverse?j:k;
            key.pairs|=unsigned(column+1)<<(3*row);
        }
    }
    if(inverse)std::swap(key.inside,key.low_images);
    return key.pack();
}

std::uint64_t completions(unsigned code,int length,int src_half,int dst_half,int count,
                          const MarkList& src,const MarkList& dst){
    Key k=Key::read(code);
    int a=k.overlap,remaining[]={a,src_half-a,dst_half-a,length-src_half-dst_half+a},fixed_columns=0;
    for(int j=0;j<count;++j){
        int column=(k.pairs>>(3*j))&7;
        if(column)fixed_columns|=1<<(column-1);
        --remaining[2*(src[j]>=src_half)+!(k.low_images&(1<<j))];
    }
    for(int j=0;j<count;++j)if(!(fixed_columns&(1<<j)))
        --remaining[2*!(k.inside&(1<<j))+(dst[j]>=dst_half)];
    std::uint64_t ways=1;
    for(int size:remaining){
        if(size<0 || size>length)throw std::logic_error("Inconsistent marked cell");
        for(int j=2;j<=size;++j)ways*=j;
    }
    return ways;
}

struct Enumerator {
    const SignedWindowScreen& graph;
    int start,dest,d,width,length,full,center,half,target_half;bool inverse,eight;
    MarkList sources,targets;
    std::array<int,16> locations{},actual_site{};
    std::vector<int> expanded;
    Table rows;
    std::uint64_t central_marks=0;
    Enumerator(const SignedWindowScreen& g,int shift,int run,bool reverse,bool eight_windows):graph(g),start(reverse?shift:0),
        dest(reverse?0:shift),d(shift),width(run),length(21-run),full((1<<length)-1),
        center(reverse?run-3:2),half(11-run+center),target_half(length-half),inverse(reverse),eight(eight_windows),
        sources(marks(half,reverse?length-1:0)),targets(marks(target_half,reverse?0:length-1)),expanded(1<<length){
        if(eight){
            sources[4]=inverse?half-3:half+2;
            targets[4]=inverse?target_half+2:target_half-3;
        }
        for(int j=0;j<length;++j)actual_site[j]=mod21(dest+width+j);
        for(int s=1;s<=full;++s)expanded[s]=expanded[s&(s-1)]|(1<<actual_site[__builtin_ctz(unsigned(s))]);
    }
    int image(int relative_rank)const{
        return relative_rank<width?mod21(dest+relative_rank):actual_site[locations[relative_rank-width]];
    }
    bool windows(int i,int inside)const{
        int u=expanded[inside],v=expanded[full^inside];
        for(int j=0;j<width;++j){
            if(j>i)u|=1<<image(j);
            if(j<i)v|=1<<image(j);
        }
        int a=i+1,b=i+11;
        return graph.pass(mod21(start+a),u,image(a),image(a+9),image(a+10),image(i)) &&
               graph.pass(mod21(start+b),v,image(b),image((b+9)%21),image(i),image(b-1));
    }
    void visit(int depth,int u,int free){
        if(depth==2 && !windows(center,u))return;
        if(depth==3 && !windows(center-1,u^(1<<locations[half-1])))return;
        if(depth==4){
            if(!windows(center+1,u|(1<<locations[half])))return;
            ++central_marks;
        }
        if(depth==5){
            if(eight){
                int delta=inverse?-2:2;
                int strip=inverse?((1<<locations[half-1])|(1<<locations[half-2])):
                                  ((1<<locations[half])|(1<<locations[half+1]));
                if(!windows(center+delta,u^strip))return;
            }
            MarkList images;
            for(int j=0;j<5;++j)images[j]=locations[sources[j]];
            int endpoint=mod21(d+(inverse?-1:1)*(images[4]-sources[4]));
            unsigned key=signature(target_half,5,targets,u,images,inverse);
            ++rows[key][endpoint];
            return;
        }
        int r=sources[depth],available=free&(r<half?u:full^u);
        for(int bits=available;bits;bits&=bits-1){
            int x=__builtin_ctz(unsigned(bits));
            locations[r]=x;
            visit(depth+1,u,free^(1<<x));
        }
    }
    void run(){for(int u=0;u<=full;++u)if(pop(u)==half)visit(0,u,full);}
};

// Literal unsigned control. The two sets of distinguished exterior indices
// differ as they do on 21 sites. Each side discards some local assignments.
void check_small(int left=4,int right=4){
    const MarkList src{0,2,4},dst{1,3,6};
    Table forward,backward;
    std::uint64_t literal=0;
    std::array<int,8> p;std::iota(p.begin(),p.end(),0);
    std::array<std::map<std::pair<int,MarkList>,bool>,2> emitted;
    do{
        std::array<int,8> inv{};
        for(int i=0;i<8;i++)inv[p[i]]=i;
        bool passes=true;
        for(int side:{0,1}){
            const auto& v=side?inv:p;
            const auto& source=side?dst:src;
            const auto& target=side?src:dst;
            int u=0;for(int i=0;i<(side?right:left);++i)u|=1<<v[i];
            MarkList images{};
            for(int j=0;j<3;++j)images[j]=v[source[j]];
            bool keep=(u+3*images[0]+images[1]+side)%5!=0;
            passes=passes && keep;
            if(keep && emitted[side].emplace(std::make_pair(u,images),true).second)
                ++(side?backward:forward)[signature(side?left:right,3,target,u,images,side)][0];
        }
        literal+=passes;
    }while(std::next_permutation(p.begin(),p.end()));
    std::uint64_t grouped=0;
    for(auto const& [key,f]:forward)if(auto it=backward.find(key);it!=backward.end())
        grouped+=f[0]*it->second[0]*completions(key,8,left,right,3,src,dst);
    if(grouped!=literal)throw std::logic_error("Eight-label projection control failed");
    std::cout<<(left==right?"Eight-label joint control ":"Unequal halves joint control ")<<literal<<" of 40320"<<std::endl;
}
}
#ifndef WRAPPED4_FIVE_WINDOW_LIBRARY
int main(int argc,char** argv){
    bool eight=argc==3 && std::string(argv[2])=="--odd-six-eight";
    bool odd_five=argc==3 && std::string(argv[2])=="--odd-five";
    if(argc!=2 && !(argc==3 && (std::string(argv[2])=="--odd-six" || eight || odd_five)))return 2;
    int width=argc==3 && !odd_five?6:5;
    check_small();
    if(width==6)check_small(3,5);
    int cap=argc==2?38:37;
    SignedWindowScreen graph(argv[1],cap);
    for(int d=odd_five?8:9;d<=10;++d){
        Enumerator f(graph,d,width,false,eight),b(graph,d,width,true,eight);
        f.run();b.run();
        Matrix cells{};
        for(auto const& [key,left]:f.rows){
            auto hit=b.rows.find(key);
            if(hit==b.rows.end())continue;
            auto ways=completions(key,f.length,f.half,b.half,5,f.sources,b.sources);
            if(ways%2)throw std::logic_error("Expected a free sign-reversing transposition");
            for(int i=0;i<21;++i)if(left[i])
                for(int j=0;j<21;++j)cells[i][j]+=left[i]*hit->second[j]*(ways/2);
        }
        std::uint64_t total=0,nonextending=0;
        for(int i=0;i<21;++i)for(int j=0;j<21;++j)if(cells[i][j]){
            if(cells[i][j]!=cells[j][i])throw std::logic_error("Reflection-inverse symmetry failed");
            std::cout<<"Cell "<<d<<' '<<i<<' '<<j<<' '<<cells[i][j]<<'\n';
            total+=cells[i][j];
            if(i!=d && j!=d)nonextending+=cells[i][j];
        }
        std::uint64_t expected=d==9?659483666112ULL:1221823968800ULL;
        if(f.central_marks!=b.central_marks || (cap==38 &&
           (total!=expected || f.central_marks!=(d==9?3605801:5976685))))throw std::logic_error("Window total failed");
        if(odd_five && d==8 && (total!=1809199280440ULL || nonextending!=1504946993530ULL))
            throw std::logic_error("AGY-11 shift-eight window control failed");
        std::cout<<"Displacement "<<d<<(cap==38?" even":" odd")<<" window survivors "<<total<<std::endl;
        if(odd_five)std::cout<<"Unique five candidate window count "<<d<<' '<<nonextending<<std::endl;
    }
}
#endif
