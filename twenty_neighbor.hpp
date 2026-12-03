// A counterexample at cap c+1 has no neighbor certified at cap c. On a fixed
// eight-window, all target-side moves and ten internal source moves are known
// without assigning a single one of the other twelve symbols.
#pragma once
namespace twenty {
struct OrderedBits {
    static constexpr int words=full_orders/64;
    std::vector<std::uint64_t> bits=std::vector<std::uint64_t>(full_layouts/64,0);
    OrderedBits(const Language& language,const ExactEight& ex,int threads){
        static_assert(full_orders%64==0);
        const auto& pr=language.prefix;
        worker_chunks(ex.masks.size(),threads,16,[&](int,std::size_t lo,std::size_t hi){
            for(auto h=lo;h<hi;++h){
                int mask=ex.masks[h];auto* out=bits.data()+h*words;
                for(int j=0;j<k;++j){
                    int v=ex.geom.sites[h][j],base=pr.mask_id[mask^(1<<v)]*seven_orders;
                    const auto& extend=pr.insert_rank[j];
                    for(int r=0;r<seven_orders;++r)if(language.bad[base+r]&(1u<<v)){
                        int next=extend[r];out[next/64]|=std::uint64_t(1)<<(next%64);
                    }
                }
            }
        });
    }
    static bool has(const std::uint64_t* row,int r){return (row[r/64]>>(r%64))&1;}
};

inline void neighbor_step(Language& current,const Language& lower,const ExactEight& ex,int threads){
    const auto& pr=current.prefix;OrderedBits source(lower,ex,threads);
    std::vector<std::array<std::uint16_t,full_orders>> internal;
    for(int i=0;i+4<=k;++i)for(int sg:{1,-1}){
        internal.emplace_back();auto& action=internal.back();
        for(int r=0;r<full_orders;++r){
            auto row=ex.permutations[r];for(auto& v:row)v=moved(v,sg*(i+1));
            action[r]=rank8(row);
        }
    }
    worker_chunks(pr.masks.size(),threads,12,[&](int,std::size_t lo,std::size_t hi){
        for(auto h=lo;h<hi;++h){
            int mask=pr.masks[h];auto* row=current.bad.data()+h*seven_orders;
            for(int v=0;v<n;++v)if(!(mask&(1<<v))){
                int h8=ex.geom.mask_id[mask|(1<<v)];
                const auto& extend=pr.insert_rank[__builtin_popcount(unsigned(mask&((1<<v)-1)))];
                auto local=source.bits.data()+std::size_t(h8)*OrderedBits::words;
                std::vector<std::pair<const std::uint64_t*,const std::uint16_t*>> moves;
                for(const auto& action:internal)moves.emplace_back(local,action.data());
                for(const auto& e:ex.edges[h8])moves.emplace_back(
                    source.bits.data()+std::size_t(e.other)*OrderedBits::words,ex.maps[e.product].to.data());
                for(int r=0;r<seven_orders;++r)if(row[r]&(1u<<v)){
                    int pos=extend[r];bool pending=OrderedBits::has(local,pos);
                    if(pending)for(auto [next,action]:moves)if(!OrderedBits::has(next,action[pos])){
                        pending=false;break;
                    }
                    if(!pending)row[r]&=~(1u<<v);
                }
            }
        }
    });
}

// Extend a window by a ninth, initially unknown, label. For every physical
// source turn whose resulting window reads seven known labels followed by
// the ninth, intersect the allowed images of that shared ninth site.
inline void neighbor_extensions(Language& current,const Language& lower,int threads){
    struct Pattern { int seam; Seven take; };
    std::vector<Pattern> patterns;
    for(int s=0;s<n;++s)for(int i=0;i<n;++i)for(int sg:{1,-1}){
        int inverse_move=-sg*(i+1);
        if(moved(mod(s+7),inverse_move)!=8)continue;
        Seven take;bool good=true;
        for(int j=0;j<7;++j){take[j]=moved(mod(s+j),inverse_move);good&=take[j]<k;}
        if(!good)continue;
        bool duplicate=false;for(const auto& p:patterns)duplicate|=p.seam==s&&p.take==take;
        if(!duplicate)patterns.push_back({s,take});
    }
    std::vector<unsigned> next(nodes,0);const auto& pr=current.prefix;
    auto rotate=[](unsigned a,int s){return ((a<<s)|(a>>(n-s)))&all;};
    worker_chunks(pr.masks.size(),threads,12,[&](int,std::size_t lo,std::size_t hi){
        for(auto h=lo;h<hi;++h)for(int r=0;r<seven_orders;++r){
            int id=int(h)*seven_orders+r;unsigned choices=current.bad[id];if(!choices)continue;
            Eight t;auto first=pr.entries(id);std::copy_n(first.begin(),7,t.begin());
            Seven child;for(int j=0;j<6;++j)child[j]=mod(t[j+1]-1);
            while(choices){
                int v=__builtin_ctz(choices);choices&=choices-1;t[7]=v;child[6]=mod(v-1);
                unsigned allowed=rotate(current.bad[pr.index(child)],1)&~(pr.masks[h]|(1u<<v));
                for(const auto& pattern:patterns){
                    if(!allowed)break;
                    Seven source;for(int j=0;j<7;++j)source[j]=relative(t[pattern.take[j]],pattern.seam);
                    allowed&=rotate(lower.bad[pr.index(source)],pattern.seam);
                }
                if(allowed)next[id]|=1u<<v;
            }
        }
    });
    current.bad.swap(next);
}
}
