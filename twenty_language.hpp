// A node records the ordered images of seven consecutive sites relative to the
// first site. One bit per possible eighth image describes the pending windows.
#pragma once
#include <mutex>
namespace twenty {
using Seven=std::array<Byte,7>;
constexpr int seven_orders=5040, nodes=390700800;
inline int rank7(const Seven& p){
    static constexpr int fac[]={1,1,2,6,24,120,720};
    int rank=0,seen=0;
    for(int j=6;j>=0;--j){int x=p[j];rank+=fac[6-j]*__builtin_popcount(unsigned(seen&((1<<x)-1)));seen|=1<<x;}
    return rank;
}
struct Prefixes {
    std::vector<int> masks,mask_id=std::vector<int>(1<<n,-1);
    std::vector<Seven> sites,permutations;
    std::array<std::array<std::uint16_t,seven_orders>,k> insert_rank;
    Prefixes(){
        Seven p;std::iota(p.begin(),p.end(),0);
        do{
            int r=permutations.size();permutations.push_back(p);
            for(int last=0;last<k;++last){
                Eight row;row[last]=7;
                for(int j=0;j<7;++j)row[p[j]+int(p[j]>=last)]=j;
                insert_rank[last][r]=rank8(row);
            }
        }while(std::next_permutation(p.begin(),p.end()));
        for(int mask=0;mask<=all;++mask)if(__builtin_popcount(unsigned(mask))==7){
            Seven a;int j=0;for(int i=0;i<n;++i)if(mask&(1<<i))a[j++]=i;
            mask_id[mask]=int(masks.size());masks.push_back(mask);sites.push_back(a);
        }
        if(masks.size()*seven_orders!=nodes)throw std::logic_error("Wrong seven-prefix size");
    }
    int index(const Seven& t)const{
        int mask=0;for(int v:t)mask|=1<<v;
        return mask_id[mask]*seven_orders+rank7(t);
    }
    Seven entries(int id)const{
        const auto& s=sites[id/seven_orders];const auto& p=permutations[id%seven_orders];
        Seven a;for(int j=0;j<7;++j)a[j]=s[p[j]];return a;
    }
};
template<class Fn>void worker_chunks(std::size_t size,int threads,int chunk,Fn fn){
    std::atomic<std::size_t> pos{0};std::vector<std::thread> jobs;
    for(int t=0;t<threads;++t)jobs.emplace_back([&,t]{
        for(;;){auto l=pos.fetch_add(chunk);if(l>=size)break;
            fn(t,l,std::min(size,l+chunk));}
    });
    for(auto& w:jobs)w.join();
}
inline void raw_file(const std::string& dir){
    std::array<Mapping<Byte>,7> cost;
    for(int b=0;b<=6;++b)cost[b].open(file(dir,b,"ordered"),full_layouts);
    auto path=file(dir,0,"raw");std::ofstream out(path,std::ios::binary);
    constexpr std::size_t chunk=std::size_t(1)<<20;std::vector<Byte> row(chunk);
    std::array<std::uint64_t,64> counts{};
    for(std::size_t start=0;start<full_layouts;start+=chunk){
        std::size_t span=std::min(chunk,full_layouts-start);
        for(std::size_t j=0;j<span;++j)row[j]=cost[0][start+j]+radii[0];
        for(int b=1;b<=6;++b)for(std::size_t j=0;j<span;++j)
            row[j]=std::min<int>(row[j],cost[b][start+j]+radii[b]);
        for(std::size_t j=0;j<span;++j)++counts[row[j]];
        out.write(reinterpret_cast<const char*>(row.data()),span);
    }
    out.close();if(!out)throw std::runtime_error("Writing "+path+" failed");
    for(int j=0;j<64;++j)if(counts[j])std::cout<<"Guaranteed "<<j<<" ordered windows "<<counts[j]<<'\n';
}
struct Language {
    const Prefixes& prefix;
    std::vector<unsigned> bad;
    explicit Language(const Prefixes& p):prefix(p),bad(nodes,0){}
    void from_file(const std::string& path){
        Mapping<unsigned> f;f.open(path,nodes);std::copy_n(f.data,nodes,bad.data());
    }
    std::uint64_t count()const{
        std::uint64_t c=0;for(auto v:bad)c+=__builtin_popcount(v);return c;
    }
    void initialize(const std::string& dir,int cap,const Geometry& g,int threads){
        Mapping<Byte> raw;raw.open(file(dir,0,"raw"),full_layouts);
        worker_chunks(prefix.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
            for(std::size_t h=lo;h<hi;++h){
                int mask=prefix.masks[h];auto dest=bad.data()+h*seven_orders;
                for(int v=0;v<n;++v)if(!(mask&(1<<v))){
                    auto source=raw.data+std::size_t(g.mask_id[mask|(1<<v)])*full_orders;
                    const auto& rank=prefix.insert_rank[__builtin_popcount(unsigned(mask&((1<<v)-1)))];
                    for(int r=0;r<seven_orders;++r)if(source[rank[r]]>cap)dest[r]|=1u<<v;
                }
            }
        });
    }
    bool pending(const Eight& t)const{
        Seven a;std::copy_n(t.begin(),7,a.begin());return (bad[prefix.index(a)]>>t[7])&1u;
    }
    static Eight reflected(const Eight& t){
        Eight v;for(int j=0;j<k;++j)v[j]=mod(k-1-t[k-1-j]);return v;
    }
    // Remove any edges with a missing reflection or no possible successor.
    // Each pass reads its immutable input, so the result is a valid
    // implication independently of the order in which threads finish.
    std::uint64_t trim(int threads){
        std::vector<unsigned> next(nodes,0);std::vector<std::uint64_t> removed(threads);
        worker_chunks(prefix.masks.size(),threads,16,[&](int th,std::size_t lo,std::size_t hi){
            for(std::size_t h=lo;h<hi;++h)for(int r=0;r<seven_orders;++r){
                int id=h*seven_orders+r;unsigned choices=bad[id];if(!choices)continue;
                auto a=prefix.entries(id);Eight t;std::copy_n(a.begin(),7,t.begin());
                Seven successor;for(int j=0;j<6;++j)successor[j]=mod(a[j+1]-1);
                unsigned keep=0;
                while(choices){
                    int v=__builtin_ctz(choices);choices&=choices-1;t[7]=v;successor[6]=mod(v-1);
                    if(bad[prefix.index(successor)]&&pending(reflected(t)))keep|=1u<<v;
                }
                next[id]=keep;removed[th]+=__builtin_popcount(bad[id]^keep);
            }
        });
        next.swap(bad);return std::accumulate(removed.begin(),removed.end(),std::uint64_t(0));
    }
};
}
