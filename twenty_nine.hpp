// Extend a pending eight-window by one site. A neighbor can have a known
// eight-window even when the preimage of its sites spans nine or ten places.
#pragma once
namespace twenty {
struct NeighborPattern {
    int seam;
    Eight take;
    bool operator==(const NeighborPattern& p)const{return seam==p.seam && take==p.take;}
};
struct NeighborWindows {
    std::array<std::vector<NeighborPattern>,12> patterns;
    NeighborWindows(){
        for(int s=0;s<n;++s)for(int i=0;i<n;++i)for(int sign:{1,-1}){
            Eight take;
            for(int j=0;j<k;++j)take[j]=moved(mod(s+j),-sign*(i+1));
            auto bounds=std::minmax_element(take.begin(),take.end());
            int span=*bounds.second+1;
            if(*bounds.first || span<9 || span>11)continue;
            NeighborPattern p{s,take};auto& out=patterns[span];
            if(std::find(out.begin(),out.end(),p)==out.end())out.push_back(p);
        }
        if(patterns[9].size()!=8||patterns[10].size()!=2||patterns[11].size()!=2)
            throw std::logic_error("Incomplete one-turn window projections");
    }
    bool survives(const Circle& p,int width,const FastBits& lower)const{
        for(const auto& t:patterns[width]){
            int c=0;
            for(int j=0;j<7;++j)c=c*n+relative(p[t.take[j]],mod(t.seam+j));
            int d=relative(p[t.take[7]],mod(t.seam+7));
            if(!(lower.get(c)&(1u<<d)))return false;
        }
        return true;
    }
    void audit(int samples)const{
        Circle p;std::iota(p.begin(),p.end(),0);std::mt19937 gen(271828);
        for(int i=0;i<samples;++i){
            std::shuffle(p.begin(),p.end(),gen);
            for(int width=9;width<=11;++width)for(const auto& t:patterns[width]){
                Eight projected;
                for(int j=0;j<8;++j)projected[j]=relative(p[t.take[j]],t.seam);
                bool found=false;
                for(int s=1;s<=n && !found;++s)for(int d:{s,-s}){
                    auto q=p;turn(q,d);if(window(q,t.seam)==projected){found=true;break;}
                }
                if(!found)throw std::logic_error("Projection is not a physical neighbor");
            }
        }
    }
};
// Rank eight decimal digits with no repeated nonzero column. Splitting
// into two four-row halves keeps the hot lookup table below eleven MB.
struct NinePartialRank {
    static constexpr int halves=10000, masks=512, total=4596553;
    std::array<unsigned,halves> used{},start{};
    std::vector<std::uint16_t> high=std::vector<std::uint16_t>(masks*halves);
    NinePartialRank(){
        for(int code=0;code<halves;++code){
            int v=code;
            for(int i=0;i<4;++i,v/=10){
                int digit=v%10;
                if(!digit)continue;
                unsigned bit=1u<<(digit-1);
                if(used[code]&bit){used[code]=masks;break;}
                used[code]|=bit;
            }
        }
        std::array<int,masks> choices{};
        for(int mask=0;mask<masks;++mask)for(int hi=0;hi<halves;++hi)
            if(used[hi]<masks && !(used[hi]&mask))
                high[mask*halves+hi]=choices[mask]++;
        unsigned count=0;
        for(int lo=0;lo<halves;++lo)if(used[lo]<masks){
            start[lo]=count;count+=choices[used[lo]];
        }
        if(count!=total)throw std::logic_error("Incorrect nine-column partial count");
    }
    unsigned operator()(unsigned code)const{
        unsigned lo=code%halves;
        return start[lo]+high[used[lo]*halves+code/halves];
    }
};
struct NineStage {
    const Prefixes& pr;Language& current;const FastBits& lower;NeighborWindows projections;
    std::vector<unsigned> offset,extensions;
    NineStage(Language& lang,const FastBits& lower):
        pr(lang.prefix),current(lang),lower(lower),offset(nodes+1){
        std::uint64_t count=0;
        for(int id=0;id<nodes;++id){offset[id]=unsigned(count);count+=__builtin_popcount(current.bad[id]);}
        if(count>std::numeric_limits<unsigned>::max())throw std::logic_error("Too many compact eight-windows");
        offset.back()=unsigned(count);extensions.resize(count);
    }
    unsigned index(int id,int final)const{
        return offset[id]+__builtin_popcount(current.bad[id]&((1u<<final)-1));
    }
    static int next_id(const Prefixes& pr,const Circle& p){
        Seven s;for(int j=0;j<7;++j)s[j]=relative(p[j+1],1);return pr.index(s);
    }
    template<class Fn>void walk(int threads,Fn visit)const{
        worker_chunks(pr.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
            Circle p{};
            for(auto h=lo;h<hi;++h)for(int r=0;r<seven_orders;++r){
                int id=int(h)*seven_orders+r;unsigned choices=current.bad[id];if(!choices)continue;
                auto s=pr.entries(id);std::copy(s.begin(),s.end(),p.begin());
                unsigned ix=offset[id];
                while(choices){int v=__builtin_ctz(choices);choices&=choices-1;p[7]=v;
                    visit(p,ix++,next_id(pr,p));}
            }
        });
    }
    struct RectTable {
        static constexpr int words=100000000/64;
        std::vector<std::uint64_t> bits=std::vector<std::uint64_t>(std::size_t(n)*words);
        void add(int s,unsigned code){bits[std::size_t(s)*words+code/64]|=std::uint64_t(1)<<(code%64);}
        bool has(int s,unsigned code)const{return (bits[std::size_t(s)*words+code/64]>>(code%64))&1;}
    };
    template<class Fn>RectTable collect(int threads,Fn fn)const{
        std::vector<RectTable> pool(threads);
        worker_chunks(pr.masks.size(),threads,8,[&](int th,std::size_t lo,std::size_t hi){fn(pool[th],lo,hi);});
        auto& first=pool.front().bits;
        for(int t=1;t<threads;++t){
            for(std::size_t i=0;i<first.size();++i)first[i]|=pool[t].bits[i];
            std::vector<std::uint64_t>().swap(pool[t].bits);
        }
        return std::move(pool.front());
    }
    static constexpr std::array<unsigned,8> digit9{9,90,900,9000,90000,900000,9000000,90000000};
    static unsigned final_digits(unsigned choices,int shift){
        unsigned columns=rotate_bits(choices,neg(shift));
        return ((columns&511)<<1)+bool(columns&~511u);
    }
    static void audit_rectangle(int samples){
        Signatures rect(9,10);NinePartialRank rank;Circle p;std::iota(p.begin(),p.end(),0);std::mt19937 gen(332193);
        auto key=[](const Eight& r,int i){return ((r[i]*n+r[i+1])*n+r[i+2])*n+r[i+3];};
        for(int sample=0;sample<samples;++sample){
            std::shuffle(p.begin(),p.end(),gen);auto inv=inverse(p);auto a=window(p,0);
            const auto& f=rect.first[key(a,0)];const auto& g=rect.last[key(a,4)];
            for(int s=0;s<n;++s){
                auto q=window(inv,s);unsigned code=f.transpose[s]+g.transpose[s];
                int ninth=relative(p[8],s);if(ninth<8)code+=digit9[ninth];
                unsigned other=rect.first[key(q,0)].forward[neg(s)]+rect.last[key(q,4)].forward[neg(s)];
                unsigned direct=0,power=1;
                for(int i=0;i<k;++i){int x=inv[mod(s+i)];if(x<9)direct+=(1+x)*power;power*=10;}
                if(code!=direct||other!=direct)throw std::logic_error("Nine-slot transposition mismatch");
                int last=f.ninth[s]+g.ninth[s]+9*(ninth==8);
                int image=inv[mod(s+8)];
                if(last!=(image<9?image+1:0) || rank(code)!=rank(other))
                    throw std::logic_error("Nine-by-nine transposition mismatch");
                unsigned options=gen()&all,expected=0;
                for(int x=0;x<n;++x)if(options&(1u<<x)){
                    int d=relative(x,s);expected|=1u<<(d<9?1+d:0);
                }
                if(final_digits(options,s)!=expected)throw std::logic_error("Wrong ninth-row membership");
            }
        }
    }
    void transpose(int threads){
        Signatures rect(9,10);
        {
            auto table=collect(threads,[&](RectTable& seen,std::size_t lo,std::size_t hi){
                rect.each(current,lo,hi,[&](int,int,const auto& f,const auto& g){
                    for(int s=0;s<n;++s)seen.add(s,f.forward[s]+g.forward[s]);
                });
            });
            worker_chunks(pr.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
                rect.each(current,lo,hi,[&](int id,int v,const auto& f,const auto& g){
                    auto& choices=extensions[index(id,v)];
                    for(int s=0;s<n && choices;++s){
                        unsigned key=f.transpose[s]+g.transpose[s],window=rotate_bits(255,s);
                        if(!table.has(neg(s),key))choices&=window;
                        unsigned inside=choices&window;
                        while(inside){int x=__builtin_ctz(inside);inside&=inside-1;
                            if(!table.has(neg(s),key+digit9[relative(x,s)]))choices&=~(1u<<x);}
                    }
                });
            });
        }
        auto table=collect(threads,[&](RectTable& seen,std::size_t lo,std::size_t hi){
            rect.each(current,lo,hi,[&](int id,int v,const auto& f,const auto& g){
                unsigned choices=extensions[index(id,v)];if(!choices)return;
                for(int s=0;s<n;++s){
                    unsigned key=f.transpose[s]+g.transpose[s],window=rotate_bits(255,s);
                    if(choices&~window)seen.add(s,key);
                    unsigned inside=choices&window;
                    while(inside){int x=__builtin_ctz(inside);inside&=inside-1;
                        seen.add(s,key+digit9[relative(x,s)]);}
                }
            });
        });
        worker_chunks(pr.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
            rect.each(current,lo,hi,[&](int id,int v,const auto& f,const auto& g){
                auto& choices=extensions[index(id,v)];
                for(int s=0;s<n && choices;++s)
                    if(!table.has(neg(s),f.forward[s]+g.forward[s]))choices=0;
            });
        });
        std::cout<<"Compared the two orientations of every eight-by-nine intersection"<<std::endl;
    }
    void square(int threads){
        Signatures sig(9,10);NinePartialRank rank;
        using Flags=std::vector<std::uint16_t>;
        std::vector<Flags> pool(threads);
        for(auto& table:pool)table.resize(std::size_t(n)*rank.total);
        worker_chunks(pr.masks.size(),threads,8,[&](int th,std::size_t lo,std::size_t hi){
            auto& table=pool[th];
            sig.each(current,lo,hi,[&](int id,int v,const auto& f,const auto& g){
                unsigned opts=extensions[index(id,v)];if(!opts)return;
                for(int s=0;s<n;++s){
                    unsigned code=f.forward[s]+g.forward[s];
                    table[rank(code)*n+s]|=final_digits(opts,s);
                }
            });
        });
        auto& seen=pool.front();
        for(int t=1;t<threads;++t){
            for(std::size_t i=0;i<seen.size();++i)seen[i]|=pool[t][i];
            Flags().swap(pool[t]);
        }
        std::atomic<std::uint64_t> removed{0};
        worker_chunks(pr.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
            std::uint64_t count=0;
            sig.each(current,lo,hi,[&](int id,int v,const auto& f,const auto& g){
                auto& opts=extensions[index(id,v)];unsigned before=opts;
                for(int s=0;s<n && opts;++s){
                    unsigned code=f.transpose[s]+g.transpose[s],last=f.ninth[s]+g.ninth[s];
                    unsigned table=seen[rank(code)*n+neg(s)],inside=rotate_bits(255,s);
                    if(!(table&(1u<<last)))opts&=rotate_bits(511,s);
                    if(!(table&(1u<<9)))opts&=~(1u<<mod(s+8));
                    unsigned test=opts&inside;
                    while(test){
                        int x=__builtin_ctz(test);test&=test-1;
                        unsigned extended=code+digit9[relative(x,s)];
                        if(!(seen[rank(extended)*n+neg(s)]&(1u<<last)))opts&=~(1u<<x);
                    }
                }
                count+=__builtin_popcount(before^opts);
            });
            removed+=count;
        });
        std::cout<<"Absent nine-by-nine transposes "<<removed.load()<<std::endl;
    }
    void run(int passes,int threads,int transpose_size){
        walk(threads,[&](Circle& p,unsigned ix,int next){
            unsigned options=rotate_bits(current.bad[next],1)&~(1u<<p[0]);
            unsigned out=0;
            while(options){int v=__builtin_ctz(options);options&=options-1;p[8]=v;
                if(projections.survives(p,9,lower))out|=1u<<v;}
            extensions[ix]=out;
        });
        if(transpose_size)transpose(threads);
        if(transpose_size==9)square(threads);
        for(int pass=0;pass<passes;++pass){
            std::vector<unsigned> following(extensions.size());
            std::atomic<std::uint64_t> deleted{0};
            walk(threads,[&](Circle& p,unsigned ix,int next){
                unsigned options=extensions[ix],out=0;
                while(options){int v=__builtin_ctz(options);options&=options-1;p[8]=v;
                    unsigned future=rotate_bits(extensions[index(next,relative(v,1))],1)&~(1u<<p[0]);
                    while(future){int w=__builtin_ctz(future);future&=future-1;p[9]=w;
                        if(projections.survives(p,10,lower)){out|=1u<<v;break;}}
                }
                following[ix]=out;
                if(out!=extensions[ix])deleted+=__builtin_popcount(extensions[ix]^out);
            });
            extensions.swap(following);
            std::cout<<"Deleted nine-site continuations "<<deleted.load()<<std::endl;
            if(!deleted.load())break;
        }
        worker_chunks(nodes,threads,4096,[&](int,std::size_t lo,std::size_t hi){
            for(auto id=lo;id<hi;++id){
                unsigned choices=current.bad[id],ix=offset[id];
                while(choices){int v=__builtin_ctz(choices);choices&=choices-1;
                    if(!extensions[ix++])current.bad[id]&=~(1u<<v);}
            }
        });
    }
};
}
