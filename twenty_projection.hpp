#pragma once
#include "packet_layers.hpp"
#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <map>

namespace twenty {
constexpr int n=20, k=8, m=12, orders=2520, layouts=317444400;
using Byte=std::uint8_t;
using Eight=std::array<Byte,k>;
using Circle=std::array<Byte,n>;
constexpr int all=(1<<n)-1;
inline int mod(int x,int size=n){x%=size;return x<0?x+size:x;}
inline int relative(int x,int a){return x<a?x-a+n:x-a;}
inline int moved(int site,int letter){
    int i=std::abs(letter)-1, t=relative(site,i);
    return t<4 ? mod(i+((t+(letter>0?3:1))&3)) : site;
}
inline void turn(Circle& p,int letter){
    const int i=std::abs(letter)-1;
    Byte a[4];for(int j=0;j<4;++j)a[j]=p[mod(i+j)];
    for(int j=0;j<4;++j)p[mod(i+j)]=a[(j+(letter>0?1:3))&3];
}
inline int translate(int letter,int displacement){
    return (letter>0?1:-1)*(mod(std::abs(letter)-1+displacement)+1);
}
inline int rank8(const Eight& p){
    static constexpr int fac[]={1,1,2,6,24,120,720,5040};
    int rank=0, seen=0;
    for(int j=k-1;j>=0;--j){int x=p[j];rank+=fac[k-1-j]*__builtin_popcount(unsigned(seen&((1<<x)-1)));seen|=1<<x;}
    return rank;
}
inline int color_code(const Eight& p){
    int code=0;for(int x:p)code=4*code+x;return code;
}
inline std::string file(const std::string& directory,int b,const std::string& part){
    return directory+"/w4_twenty_"+part+"_"+std::to_string(b)+".bin";
}
template<class T>void save(const std::string& path,const std::vector<T>& v){
    std::ofstream out(path,std::ios::binary);
    out.write(reinterpret_cast<const char*>(v.data()),std::streamsize(v.size()*sizeof(T)));
    out.close();if(!out)throw std::runtime_error("Writing "+path+" failed");
}
struct Map {
    std::array<std::uint16_t,orders> to,from;
    std::array<Byte,orders> flips;
};
struct Edge {int other;std::uint16_t product;std::int8_t move;};
struct Geometry {
    std::vector<int> masks,mask_id=std::vector<int>(1<<n,-1);
    std::vector<Eight> sites,patterns;
    std::array<int,65536> color_id;
    std::vector<Map> maps;
    std::vector<Eight> reorder;
    std::vector<std::vector<Edge>> edges;
    Geometry(){
        color_id.fill(-1);
        Eight p{0,0,1,1,2,2,3,3};
        do{color_id[color_code(p)]=int(patterns.size());patterns.push_back(p);}
        while(std::next_permutation(p.begin(),p.end()));
        for(int v=0;v<=all;++v)if(__builtin_popcount(unsigned(v))==k){
            Eight t;int j=0;for(int i=0;i<n;++i)if(v&(1<<i))t[j++]=i;
            mask_id[v]=int(masks.size());masks.push_back(v);sites.push_back(t);
        }
        if(int(patterns.size())!=orders||masks.size()*orders!=layouts)throw std::logic_error("Wrong quotient size");
    }
    // In t, entries 2i and 2i+1 carry color i. Return the mask,
    // color order, and which second member precedes its first member.
    std::pair<int,int> identify(const Eight& t)const{
        int bits=0,flip=0;Eight colors;
        for(int x:t)bits|=1<<x;
        for(int j=0;j<k;++j){
            int pos=__builtin_popcount(unsigned(bits&((1<<t[j])-1)));
            colors[pos]=j/2;
            if((j&1)&&t[j]<t[j-1])flip|=1<<(j/2);
        }
        return {mask_id[bits]*orders+color_id[color_code(colors)],flip};
    }
    void transitions(){
        edges.resize(masks.size());std::map<Eight,int> known;
        for(int h=0;h<int(masks.size());++h){
            auto& row=edges[h];const auto& old=sites[h];
            for(int i=0;i<n;++i)for(int sg:{1,-1}){
                int letter=sg*(i+1),bits=0;Eight pos,seq;
                for(int j=0;j<k;++j){pos[j]=moved(old[j],letter);bits|=1<<pos[j];seq[j]=j;}
                std::sort(seq.begin(),seq.end(),[&](int a,int b){return pos[a]<pos[b];});
                if(bits==masks[h]&&std::is_sorted(seq.begin(),seq.end()))continue;
                auto [it,fresh]=known.emplace(seq,int(maps.size()));
                if(fresh){
                    reorder.push_back(seq);
                    maps.emplace_back();auto& map=maps.back();
                    for(int r=0;r<orders;++r){
                        Eight q;int first[4]={8,8,8,8},flip=0;
                        for(int j=0;j<k;++j){
                            int a=seq[j],color=patterns[r][a];q[j]=color;
                            if(first[color]==8)first[color]=a;else if(a<first[color])flip|=1<<color;
                        }
                        int s=color_id[color_code(q)];map.to[r]=s;map.from[s]=r;map.flips[r]=flip;
                    }
                }
                row.push_back({mask_id[bits],std::uint16_t(it->second),std::int8_t(letter)});
            }
        }
    }
};
struct Part {int d,pad,order;};
struct Plan {
    int cost=100;
    Part first{},second{};
    bool paired=false;
};
struct Transfers {
    std::vector<Eight> perm;
    std::array<std::vector<Plan>,13> plan;
    static Order action(int d,const Eight& p,int pad){
        Order a(m);std::iota(a.begin(),a.end(),0);
        if(d>=0){
            for(int j=0;j<d;++j)a[pad+j]=pad+k+j;
            for(int j=0;j<k;++j)a[pad+d+j]=pad+p[j];
        }else{
            for(int j=0;j<k;++j)a[pad+j]=pad-d+p[j];
            for(int j=0;j<-d;++j)a[pad+k+j]=pad+j;
        }
        return a;
    }
    Transfers(const Census& graph,const Byte* line){
        Eight p;std::iota(p.begin(),p.end(),0);
        do{perm.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
        for(auto& row:plan)row.resize(perm.size());
        for(int d=-4;d<=4;++d)for(int r=0;r<int(perm.size());++r){
            auto& target=plan[6+d][r];
            for(int pad=0;pad+k+std::abs(d)<=m;++pad){
                int cost=line[graph.encode(action(d,perm[r],pad))];
                if(cost<target.cost)target={cost,{d,pad,r},{},false};
            }
        }
    }
    void extend(int d){
        if(std::abs(d)<5)return;
        // Keep the cheapest choices for either constituent. Each recorded
        // bound has two actual linear words; no optimality is assumed.
        int sign=d>0?1:-1;
        for(int j=1;j<std::abs(d);++j){
            int a=sign*j,b=d-a;if(std::abs(a)>4||std::abs(b)>4)continue;
            for(int side:{0,1}){
                auto& limited=plan[6+(side?b:a)];
                std::vector<int> use(perm.size());std::iota(use.begin(),use.end(),0);
                std::stable_sort(use.begin(),use.end(),[&](int x,int y){return limited[x].cost<limited[y].cost;});
                use.resize(64);
                for(int t:use)for(int u=0;u<int(perm.size());++u){
                    int i=side?u:t,h=side?t:u;
                    auto& left=plan[6+a][i];auto& right=plan[6+b][h];Eight out;
                    for(int z=0;z<k;++z)out[z]=perm[i][perm[h][z]];
                    auto& target=plan[6+d][rank8(out)];
                    if(left.cost+right.cost<target.cost)
                        target={left.cost+right.cost,left.first,right.first,true};
                }
            }
        }
    }
    std::vector<PacketRoot> roots(const Geometry& g,int b)const{
        std::vector<PacketRoot> result;
        for(int sign:{1,-1}){
            if(!b&&sign<0)continue;
            int d=sign*b;std::map<int,int> worst;
            for(int r=0;r<int(perm.size());++r){
                Eight positions;for(int j=0;j<k;++j)positions[perm[r][j]]=mod(d+j);
                int id=g.identify(positions).first;
                worst[id]=std::max(worst[id],plan[6+d][r].cost);
            }
            for(auto [id,cost]:worst)result.push_back({std::size_t(id),cost});
        }
        return result;
    }
};
}
