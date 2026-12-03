// Count intersections of the five-intact-triple requirements across grid phases.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
using Grid=std::vector<unsigned>;
using Boards=std::uint64_t;
using Signed=std::array<Boards,2>;
int pop(unsigned mask){return __builtin_popcount(mask);}
int first(unsigned mask){return __builtin_ctz(mask);}

Grid grid(int n,int phase) {
    Grid out;
    for(int i=0;i<n;i+=3){
        unsigned mask=0;
        for(int j=0;j<3;++j)mask|=1u<<((phase+i+j)%n);
        out.push_back(mask);
    }
    return out;
}
std::vector<Grid> options(const Grid& original) {
    Grid sorted=original;std::sort(sorted.begin(),sorted.end());
    std::set<Grid> result{sorted};
    for(int i=0;i<int(sorted.size());++i)for(int j=0;j<i;++j){
        unsigned both=sorted[i]|sorted[j],smallest=both&-both;
        for(unsigned left=both;left;left=(left-1)&both){
            if(!(left&smallest) || pop(left)!=3)continue;
            Grid p=sorted;p[i]=left;p[j]=both^left;
            std::sort(p.begin(),p.end());result.insert(p);
        }
    }
    return {result.begin(),result.end()};
}

// Follow double and single intersections in their alternating order.
bool cycle(const Grid& a,const Grid& b,std::vector<std::array<int,3>>& cells) {
    cells.clear();unsigned current=a.front();
    do{
        auto next=std::find_if(b.begin(),b.end(),[&](unsigned y){return pop(current&y)==2;});
        if(next==b.end() || cells.size()==a.size())return false;
        unsigned pair=current&*next,single=*next^pair;
        cells.push_back({first(pair),first(pair&(pair-1)),first(single)});
        current=*std::find_if(a.begin(),a.end(),[&](unsigned x){return x&single;});
    }while(current!=a.front());
    return cells.size()==a.size();
}
int sign(const std::vector<int>& map) {
    int result=0;
    for(int i=0;i<int(map.size());++i)for(int j=0;j<i;++j)result^=map[j]>map[i];
    return result;
}
bool qualifies(const Grid& source,const std::vector<unsigned char>& regular,const std::vector<int>& map) {
    int defects=0;
    for(unsigned cell:source){
        unsigned image=0;
        for(unsigned bits=cell;bits;bits&=bits-1)image|=1u<<map[first(bits)];
        if(!regular[image] && ++defects>2)return false;
    }
    return true;
}
struct Counts{Signed one{},two{},three{};};
Counts intersections(int n) {
    int m=n/3;
    Grid a=grid(n,0),b=grid(n,1),c=grid(n,2);
    auto first_grid=options(a),second_grid=options(b);
    std::vector<unsigned char> regular(1<<n);
    for(unsigned u:c)regular[u]=1;
    std::vector<std::array<int,3>> source,target;
    if(!cycle(a,b,source))throw std::logic_error("source incidence cycle");
    Boards k=1;
    for(int i=1;i<=m;++i)k*=6*i;
    Counts count;
    count.one.fill(k*first_grid.size()/2);
    for(const auto& x:first_grid)for(const auto& y:second_grid){
        if(!cycle(x,y,target))continue;
        for(auto& v:count.two)v+=m*(1<<(m-1));
        for(int offset=0;offset<m;++offset){
            std::vector<int> map(n);
            for(int i=0;i<m;++i)for(int j=0;j<3;++j)
                map[source[i][j]]=target[(i+offset)%m][j];
            int parity=sign(map);
            for(int step=0;step<(1<<m);++step){
                if(step){
                    const auto& cell=source[first(step)];
                    std::swap(map[cell[0]],map[cell[1]]);
                    parity^=1;
                }
                if(qualifies(c,regular,map))++count.three[parity];
            }
        }
    }
    return count;
}
void nine_control(const Counts& expected) {
    std::array<Grid,3> grids{grid(9,0),grid(9,1),grid(9,2)};
    std::array<std::vector<unsigned char>,3> regular;
    for(int i=0;i<3;++i){
        regular[i].resize(1<<9);
        for(unsigned cell:grids[i])regular[i][cell]=1;
    }
    std::vector<int> map(9);std::iota(map.begin(),map.end(),0);
    Counts literal;
    do{
        if(!qualifies(grids[0],regular[0],map))continue;
        int parity=sign(map);++literal.one[parity];
        if(!qualifies(grids[1],regular[1],map))continue;
        ++literal.two[parity];
        if(qualifies(grids[2],regular[2],map))++literal.three[parity];
    }while(std::next_permutation(map.begin(),map.end()));
    if(literal.one!=expected.one || literal.two!=expected.two || literal.three!=expected.three)
        throw std::logic_error("nine-site intersection census");
}

Grid image_grid(const Grid& source,const std::vector<int>& map) {
    Grid out;
    for(unsigned cell:source){
        unsigned image=0;
        for(unsigned bits=cell;bits;bits&=bits-1)image|=1u<<map[first(bits)];
        out.push_back(image);
    }
    std::sort(out.begin(),out.end());
    return out;
}

Counts same_phase_neighborhoods(int n,bool one_turn) {
    int m=n/3;
    std::vector<int> identity(n);std::iota(identity.begin(),identity.end(),0);
    std::array<Grid,3> grids;
    std::array<std::set<Grid>,3> images;
    for(int a=0;a<3;++a){
        grids[a]=image_grid(grid(n,a),identity);
        images[a].insert(grids[a]);
        if(one_turn)for(int i=0;i<n;++i)for(int direction:{1,3}){
            auto move=identity;
            for(int j=0;j<4;++j)move[(i+j)%n]=(i+(j+direction)%4)%n;
            images[a].insert(image_grid(grids[a],move));
        }
        if(images[a].size()!=unsigned(one_turn?5*m+1:1))throw std::logic_error("distinct one-turn grids");
    }
    Boards size=1;
    for(int i=1;i<=m;++i)size*=6*i;
    Counts result;
    result.one.fill(images[0].size()*(size/2));
    std::vector<std::array<int,3>> source,target;
    if(!cycle(grids[0],grids[1],source))throw std::logic_error("regular pair incidence");
    for(const auto& x:images[0])for(const auto& y:images[1]){
        if(!cycle(x,y,target))continue;
        for(auto& v:result.two)v+=m*(1<<(m-1));
        for(int s=0;s<m;++s){
            std::vector<int> map(n);
            for(int i=0;i<m;++i)for(int j=0;j<3;++j)
                map[source[i][j]]=target[(i+s)%m][j];
            int parity=sign(map);
            for(int step=0;step<(1<<m);++step){
                if(step){
                    const auto& pair=source[first(step)];
                    std::swap(map[pair[0]],map[pair[1]]);
                    parity^=1;
                }
                if(images[2].count(image_grid(grids[2],map)))++result.three[parity];
            }
        }
    }
    if(n==9){
        Counts direct;
        auto map=identity;
        do{
            int parity=sign(map);
            if(!images[0].count(image_grid(grids[0],map)))continue;
            ++direct.one[parity];
            if(!images[1].count(image_grid(grids[1],map)))continue;
            ++direct.two[parity];
            if(images[2].count(image_grid(grids[2],map)))++direct.three[parity];
        }while(std::next_permutation(map.begin(),map.end()));
        if(result.one!=direct.one||result.two!=direct.two||result.three!=direct.three)
            throw std::logic_error("direct same-phase enumeration");
    }
    return result;
}

Grid transform(const Grid& p,const std::array<int,21>& map) {
    Grid out;
    for(unsigned cell:p){
        unsigned result=0;
        for(unsigned bits=cell;bits;bits&=bits-1)result|=1u<<map[first(bits)];
        out.push_back(result);
    }
    std::sort(out.begin(),out.end());
    return out;
}
struct Lookup {
    std::vector<Boards> weights=std::vector<Boards>(1<<21);
    std::unordered_map<Boards,std::vector<Grid>> buckets;
    Lookup(const std::set<Grid>& family) {
        for(const Grid& p:family){
            Boards key=0;
            for(unsigned cell:p){
                // Hash only selects the bucket. Compare the literal triples on every hit.
                Boards x=cell+0x9e3779b97f4a7c15ULL;
                x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
                x=(x^(x>>27))*0x94d049bb133111ebULL;
                weights[cell]=x^(x>>31);
                if(!weights[cell])throw std::logic_error("zero triple hash");
                key+=weights[cell];
            }
            buckets[key].push_back(p);
        }
    }
    bool contains(const Grid& source,const std::vector<int>& map)const {
        std::array<unsigned,7> actual{};
        Boards key=0;int k=0;
        for(unsigned cell:source){
            unsigned image=0;
            for(unsigned bits=cell;bits;bits&=bits-1)image|=1u<<map[first(bits)];
            if(!weights[image])return false;
            key+=weights[image];actual[k++]=image;
        }
        auto it=buckets.find(key);
        if(it==buckets.end())return false;
        std::sort(actual.begin(),actual.end());
        for(const Grid& p:it->second)if(std::equal(p.begin(),p.end(),actual.begin()))return true;
        return false;
    }
};

void even_neighbors(){
    const Grid a=grid(21,0),b=grid(21,1),c=grid(21,2);
    std::set<Grid> seed;
    for(const Grid& g:{a,b,c})for(auto& p:options(g))seed.insert(p);
    std::set<Grid> family=seed;
    for(int j=0;j<21;++j)for(int direction:{1,3}){
        std::array<int,21> move;std::iota(move.begin(),move.end(),0);
        for(int k=0;k<4;++k)move[(j+k)%21]=(j+(k+direction)%4)%21;
        for(auto& p:seed)family.insert(transform(p,move));
    }
    std::array<int,8> shell{};
    for(auto& p:family)if(!seed.count(p)){
        int best=0;
        for(auto& g:{a,b,c}){
            int hits=0;
            for(unsigned cell:g)hits+=std::binary_search(p.begin(),p.end(),cell);
            best=std::max(best,hits);
        }
        ++shell[best];
    }
    if(seed.size()!=570 || family.size()!=17748 || shell[3]!=8400 || shell[4]!=8778)
        throw std::logic_error("one-turn partition shell");
    Lookup lookup(family);
    std::set<Grid> visited;
    std::vector<std::array<int,3>> source,target;
    if(!cycle(a,b,source))throw std::logic_error("source cycle");
    Boards single=family.size()*705438720ULL,doubled=0,tripled=0,orbits=0;
    for(const auto& x:family){
        if(visited.count(x))continue;
        ++orbits;
        auto before=visited.size();
        for(int t=0;t<21;++t)for(int dir:{1,-1}){
            std::array<int,21> map;
            for(int j=0;j<21;++j)map[j]=(21+t+dir*j)%21;
            Grid image=transform(x,map);
            if(!family.count(image))throw std::logic_error("target symmetry");
            visited.insert(image);
        }
        Boards weight=visited.size()-before;
        for(const auto& y:family){
            if(!cycle(x,y,target))continue;
            doubled+=448*weight;
            for(int offset=0;offset<7;++offset){
                std::vector<int> map(21);
                for(int i=0;i<7;++i)for(int j=0;j<3;++j)map[source[i][j]]=target[(i+offset)%7][j];
                int parity=sign(map);
                for(int step=0;step<128;++step){
                    if(step){const auto& pair=source[first(step)];std::swap(map[pair[0]],map[pair[1]]);parity^=1;}
                    if(!parity && lookup.contains(c,map))tripled+=weight;
                }
            }
        }
    }
    if(visited!=family)throw std::logic_error("incomplete orbit count");
    std::cout<<"Even one-turn neighborhoods partitions "<<family.size()<<" orbits "<<orbits
             <<" single "<<single<<" double "<<doubled<<" triple "<<tripled
             <<" union "<<3*single-3*doubled+tripled<<std::endl;
}
}
int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--thirty"){
        for(bool step:{false,true}){
            same_phase_neighborhoods(9,step);
            auto c=same_phase_neighborhoods(30,step);
            for(int p=0;p<2;++p)std::cout<<"One turn "<<step<<" sign "<<p<<" one "<<c.one[p]
                <<" two "<<c.two[p]<<" three "<<c.three[p]<<" union "
                <<3*c.one[p]-3*c.two[p]+c.three[p]<<std::endl;
        }
        return 0;
    }
    bool neighbors=argc==2 && std::string(argv[1])=="--neighbors";
    if(argc!=1 && !neighbors)return 2;
    nine_control(intersections(9));
    auto c=intersections(21);
    for(int p=0;p<2;++p){
        auto total=9*c.one[p]-18*c.two[p]+6*c.three[p];
        std::cout<<"Sign "<<p<<" one "<<c.one[p]<<" two "<<c.two[p]<<" three "
                 <<c.three[p]<<" union "<<total<<std::endl;
    }
    if(neighbors)even_neighbors();
}
