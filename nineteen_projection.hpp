#pragma once
#include "two_cut_census.hpp"
#include "packet_layers.hpp"
#include "packet_tail_tree.hpp"
#include <array>
#include <atomic>
#include <fstream>
#include <map>
#include <thread>

namespace nineteen {
constexpr int n=19, k=7, m=12, orders=5040, layouts=253955520;
constexpr int all=(1<<n)-1;
constexpr std::array<int,7> maxima{23,20,18,16,14,13,13};
using Byte=std::uint8_t;
using Seven=std::array<Byte,k>;
using Circle=std::array<Byte,n>;
using Twelve=std::array<Byte,m>;
inline int mod(int v,int base=n){v%=base;return v<0?v+base:v;}
inline int relative(int v,int s){return v>=s?v-s:v+n-s;}
inline int translate(int g,int s){return (g>0?1:-1)*(mod(std::abs(g)-1+s)+1);}
inline int moved(int site,int g){
    int start=std::abs(g)-1, d=relative(site,start);
    return d>=4 ? site : mod(start+((d+(g>0?3:1))&3));
}
inline void turn(Circle& p,int g){
    int a=std::abs(g)-1,b=mod(a+1),c=mod(a+2),d=mod(a+3);
    if(g>0){Byte z=p[a];p[a]=p[b];p[b]=p[c];p[c]=p[d];p[d]=z;}
    else{Byte z=p[d];p[d]=p[c];p[c]=p[b];p[b]=p[a];p[a]=z;}
}
inline Circle inverse(const Circle& p){Circle q;for(int i=0;i<n;++i)q[p[i]]=i;return q;}
inline Circle reflected(const Circle& p){Circle q;for(int i=0;i<n;i++)q[i]=mod(-int(p[mod(-i)]));return q;}
inline int reflected_move(int g){return (g>0?-1:1)*(mod(-std::abs(g)-2)+1);}
inline std::string filename(const std::string& dir,int b,const std::string& kind){
    return dir+"/w4_nineteen_"+kind+"_"+std::to_string(b)+".bin";
}
inline std::string child_file(const std::string& dir,int b){
    return dir+"/w4_packet_radius_"+std::to_string(b)+".bin";
}
template<class T> void save(const std::string& path,const std::vector<T>& v){
    std::ofstream f(path,std::ios::binary);
    f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T));f.close();
    if(!f)throw std::runtime_error("Could not write "+path);
}
struct Map {
    std::array<std::uint16_t,orders> to,from;
};
struct Edge {
    int other;
    short product;
    std::int8_t move;
};
struct Geometry {
    std::vector<int> masks,mask_id=std::vector<int>(1<<n,-1);
    std::vector<Seven> sites;
    std::array<Seven,orders> permutations;
    std::array<std::uint16_t,orders> inverse_order;
    std::vector<Map> maps;
    std::vector<std::vector<Edge>> edges;
    static constexpr std::array<int,8> fac{1,1,2,6,24,120,720,5040};

    static int order_rank(const Seven& p){
        int mask=0,r=0;
        for(int j=k-1;j>=0;--j){int x=p[j];r+=fac[k-1-j]*__builtin_popcount(unsigned(mask&((1<<x)-1)));mask|=1<<x;}
        return r;
    }
    Geometry(){
        Seven p{};std::iota(p.begin(),p.end(),0);
        int i=0;do{permutations[i++]=p;}while(std::next_permutation(p.begin(),p.end()));
        for(i=0;i<orders;++i){Seven inv{};for(int j=0;j<k;j++)inv[permutations[i][j]]=j;inverse_order[i]=order_rank(inv);}
        for(int v=0;v<=all;++v)if(__builtin_popcount(unsigned(v))==k){
            Seven pos;int j=0;for(int s=0;s<n;++s)if(v&(1<<s))pos[j++]=s;
            mask_id[v]=int(masks.size());masks.push_back(v);sites.push_back(pos);
        }
        if(masks.size()*orders!=layouts)throw std::logic_error("Geometry cardinality");
    }
    int index(const Seven& t)const{
        int bits=0,r=0;
        for(int j=k-1;j>=0;--j){int x=t[j];r+=fac[k-1-j]*__builtin_popcount(unsigned(bits&((1<<x)-1)));bits|=1<<x;}
        return mask_id[bits]*orders+inverse_order[r];
    }
    Seven positions(int id)const{
        Seven t;const auto& seq=permutations[id%orders];const auto& pos=sites[id/orders];
        for(int j=0;j<k;++j)t[seq[j]]=pos[j];return t;
    }
    int window(const Circle& p,int seam)const{
        Seven t;for(int j=0;j<k;++j)t[j]=relative(p[mod(seam+j)],seam);return index(t);
    }
    void transitions(){
        edges.resize(masks.size());std::map<Seven,int> known;
        for(int h=0;h<int(masks.size());++h){
            auto& row=edges[h];const auto& old=sites[h];
            for(int i=0;i<n;++i)for(int sg:{1,-1}){
                int move=sg*(i+1), bits=0;Seven next,seq;
                for(int j=0;j<k;++j){next[j]=moved(old[j],move);bits|=1<<next[j];seq[j]=j;}
                std::sort(seq.begin(),seq.end(),[&](int a,int b){return next[a]<next[b];});
                if(bits==masks[h]&&std::is_sorted(seq.begin(),seq.end()))continue;
                auto [it,fresh]=known.emplace(seq,int(maps.size()));
                if(fresh){
                    maps.emplace_back();auto& map=maps.back();
                    for(int r=0;r<orders;++r){Seven a;for(int j=0;j<k;++j)a[j]=permutations[r][seq[j]];
                        int s=order_rank(a);map.to[r]=s;map.from[s]=r;}
                }
                row.push_back({mask_id[bits],short(it->second),std::int8_t(move)});
            }
        }
    }
};

struct Transfer {
    int signed_step, pad, cost;
    Seven order;
};
inline Order action(int d,const Seven& order,int pad){
    Order a(m);std::iota(a.begin(),a.end(),0);
    if(d>=0){for(int j=0;j<d;++j)a[pad+j]=pad+k+j;
        for(int j=0;j<k;++j)a[pad+d+j]=pad+order[j];}
    else{for(int j=0;j<k;++j)a[pad+j]=pad-d+order[j];
        for(int j=0;j<-d;++j)a[pad+k+j]=pad+j;}
    return a;
}
struct Seeds {
    const Geometry& geom;
    std::array<std::vector<Transfer>,11> small;
    std::array<std::vector<int>,2> first_part,second_part;
    std::array<std::vector<Byte>,2> first_size;
    Seeds(const Geometry& g,const Census& census,const Byte* linear):geom(g){
        for(int d=-5;d<=5;++d){
            auto& row=small[d+5];row.reserve(orders);
            for(const auto& p:g.permutations){
                Transfer best{d,0,100,p};
                for(int pad=0;pad+k+std::abs(d)<=m;++pad){
                    int len=linear[census.encode(action(d,p,pad))];
                    if(len<best.cost){best.cost=len;best.pad=pad;}
                }
                row.push_back(best);
            }
        }
    }
    void six(){
        // Compose two transfers in their consecutive packet charts. The first
        // local permutation acts on the labels supplied to the second.
        std::array<std::vector<int>,2> cost;
        for(int t=0;t<2;t++){cost[t].assign(orders,100);first_part[t].resize(orders);second_part[t].resize(orders);first_size[t].resize(orders);}
        for(int i=0;i<orders;++i)for(int j=0;j<orders;++j){
            Seven p;for(int u=0;u<k;++u)p[u]=geom.permutations[i][geom.permutations[j][u]];
            int r=Geometry::order_rank(p);
            for(int t=0;t<=1;++t){int sg=t?1:-1;
                for(int a=1;a<=5;++a){int v=small[5+sg*a][i].cost+small[5+sg*(6-a)][j].cost;
                    if(v<cost[t][r]){cost[t][r]=v;first_part[t][r]=i;second_part[t][r]=j;first_size[t][r]=a;}
                }
            }
        }
    }
    std::vector<Transfer> recipe(int d,int r)const{
        if(std::abs(d)<6)return {small[d+5][r]};
        int t=d>0,sg=t?1:-1,a=first_size[t].at(r);
        return {small[5+sg*a][first_part[t][r]],small[5+sg*(6-a)][second_part[t][r]]};
    }
    int cost(int d,int r)const{
        if(std::abs(d)<6)return small[d+5][r].cost;
        int t=d>0,sg=t?1:-1,a=first_size[t].at(r);
        return small[5+sg*a][first_part[t][r]].cost+small[5+sg*(6-a)][second_part[t][r]].cost;
    }
};
inline void build(const Geometry& g,const Seeds& roots,int b,int threads,const std::string& dir){
    std::vector<PacketRoot> roots_to_visit;
    for(int sg:{-1,1}){
        if(!b&&sg<0)continue;int d=b*sg;
        for(int r=0;r<orders;++r){
            Seven t;for(int i=0;i<k;i++)t[g.permutations[r][i]]=mod(d+i);
            int id=g.index(t),c=roots.cost(d,r);
            roots_to_visit.push_back({std::size_t(id),c});
        }
    }
    auto routes=search_packet_layers(g,orders,roots_to_visit,threads);
    save(filename(dir,b,"cost"),routes.cost);
    save(filename(dir,b,"back"),routes.back);
}
}
