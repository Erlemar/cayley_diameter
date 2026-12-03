// Condition the sixteen-window census on additional arrows outside the central five.
#define WRAPPED4_CENTRAL_WINDOW_LIBRARY
#include "verify_twentyone_central_five_windows.cpp"

namespace {
using central_windows::Projection;
using Prescription = std::vector<std::pair<int,int>>;
using Exterior = std::array<int,16>;

bool keep_cell(int u,int v) {
    if (u>v) std::swap(u,v);
    if (u==15 || v==15) return false;
    return !((u==0 && (v==0 || v==8)) || (u==7 && (v==7 || v==8)) || (u==8 && v==8));
}

std::int64_t count(const SignedWindowScreen& graph,const Prescription& arrows) {
    Projection f(graph,10,6,false,true,arrows), b(graph,10,6,true,true,arrows);
    f.run();
    b.run();
    auto j=central_windows::merge(f,b);
    std::int64_t twice=0;
    for (int x=0;x<16;++x) for (int y=0;y<16;++y)
        if (keep_cell((15+x)%21,(30-y)%21))
            twice+=std::int64_t(j.all[x][y])-j.difference[x][y];
    twice-=std::int64_t(j.corner_count)-j.corner_difference;
    if (twice<0 || twice%2) throw std::logic_error("Invalid conditioned sign count");
    return twice/2;
}

bool direct_side(const SignedWindowScreen& graph,const Exterior& p,bool inverse) {
    int begin=inverse?5:6;
    for (int i=begin;i<begin+3;++i) if (p[i]+1==p[i+1] && p[i+1]+1==p[i+2]) return false;
    const int src=inverse?10:0, dst=inverse?0:10;
    auto value=[&](int i){i%=21;return (dst+(i<5?i:5+p[i-5]))%21;};
    // Read both ten-site source intervals literally at each of the four anchors.
    for (int i=(inverse?0:1);i<=(inverse?3:4);++i) for(int a:{i+1,i+11}) {
        int mask=0;
        for(int k=0;k<10;++k) mask|=1<<value(a+k);
        if(!graph.pass((src+a)%21,mask,value(a),value(a+9),value(a+10),value(a+20))) return false;
    }
    return true;
}

std::int64_t literal(const SignedWindowScreen& graph,const Prescription& arrows,const Prescription& excluded={}) {
    Exterior p{},inv{};
    p.fill(-1);
    int used=0;
    for(auto [x,y]:arrows){p[x]=y;used|=1<<y;}
    std::vector<int> xs,ys;
    for(int i=0;i<16;++i){
        if(p[i]<0)xs.push_back(i);
        if(!(used&(1<<i)))ys.push_back(i);
    }
    std::int64_t result=0;
    do {
        for(unsigned k=0;k<xs.size();++k)p[xs[k]]=ys[k];
        if(std::any_of(excluded.begin(),excluded.end(),[&](auto edge){return p[edge.first]==edge.second;}))continue;
        int sign=0;
        for(int i=0;i<16;++i){
            inv[p[i]]=i;
            for(int j=0;j<i;++j)sign^=p[j]>p[i];
        }
        if(sign && keep_cell((15+p[0])%21,(30-inv[15])%21) && !(p[0]==15 && p[15]==6)
           && direct_side(graph,p,false) && direct_side(graph,inv,true)) ++result;
    } while(std::next_permutation(ys.begin(),ys.end()));
    return result;
}

// Count boards on which every indicated strip is the beginning of a maximal run.
std::int64_t maximal(const SignedWindowScreen& graph,const Prescription& starts) {
    Prescription fixed,forbidden;
    Exterior p{},inv{};p.fill(-1);inv.fill(-1);
    for(auto [x,y]:starts){
        if(x<0 || x>13 || y<0 || y>13)throw std::invalid_argument("Invalid triple");
        for(int j=0;j<3;++j){
            if(p[x+j]>=0 || inv[y+j]>=0)throw std::invalid_argument("Overlapping prescribed triples");
            fixed.emplace_back(x+j,y+j);p[x+j]=y+j;inv[y+j]=x+j;
        }
    }
    for(auto [x,y]:starts)if(x && y){
        if(p[x-1]==y-1)return 0;
        if(p[x-1]<0 && inv[y-1]<0)forbidden.emplace_back(x-1,y-1);
    }
    if(starts.size()>=3)return literal(graph,fixed,forbidden);
    std::int64_t total=0;
    for(unsigned mask=0;mask<(1u<<forbidden.size());++mask){
        auto arrows=fixed;
        for(unsigned j=0;j<forbidden.size();++j)if(mask&(1u<<j))arrows.push_back(forbidden[j]);
        total+=(__builtin_popcount(mask)%2?-1:1)*count(graph,arrows);
    }
    if(total<0)throw std::logic_error("Invalid maximal run count");
    return total;
}
}

int main(int argc,char** argv) {
    if(argc!=3) return 2;
    SignedWindowScreen graph(argv[1],37);
    std::string mode=argv[2];
    if(mode=="--control"){
        std::mt19937 rng(211613);
        Exterior p{},source{};
        std::iota(p.begin(),p.end(),0);
        std::iota(source.begin(),source.end(),0);
        int positive=0;
        for(int t=0;t<24;++t){
            std::shuffle(p.begin(),p.end(),rng);
            std::shuffle(source.begin(),source.end(),rng);
            Prescription arrows;
            for(int i=0;i<8;++i)arrows.emplace_back(source[i],p[source[i]]);
            auto expected=literal(graph,arrows);
            if(count(graph,arrows)!=expected)throw std::logic_error("Literal eight-site control failed");
            positive+=expected>0;
        }
        if(positive<10)throw std::logic_error("Insufficient positive controls");
        std::cout<<"Literal controls 24, positive "<<positive<<'\n';
        return 0;
    }
    if(mode=="--input" || mode=="--maximal"){
        int size;
        while(std::cin>>size){
            if(size<0 || size>16)return 2;
            Prescription arrows(size);
            for(auto& [x,y]:arrows)if(!(std::cin>>x>>y))return 2;
            std::cout<<(mode=="--input"?count(graph,arrows):maximal(graph,arrows))<<std::endl;
        }
        return std::cin.eof()?0:2;
    }
    int x=std::stoi(mode);
    if(x<0 || x>13)return 2;
    for(int y=0;y<=13;++y) {
        if((x>=6 && x<=8) || (y>=5 && y<=7))continue;
        std::cout<<"Triple "<<x<<' '<<y<<' '<<count(graph,{{x,y},{x+1,y+1},{x+2,y+2}})<<std::endl;
    }
}
