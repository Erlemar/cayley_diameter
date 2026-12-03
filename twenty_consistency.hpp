// A pending counterexample and its inverse must agree, after transposition,
// on every intersection of two eight-site windows. Nine possible row digits
// suffice, including a zero for no column in the target interval.
#pragma once
namespace twenty {
struct Signatures {
    struct Part{
        std::array<std::uint32_t,n> forward{},transpose{};
        std::array<Byte,n> ninth{};
    };
    static constexpr int digits=160000, possible=43046721, words=(possible+63)/64;
    std::vector<Part> first=std::vector<Part>(digits),last=std::vector<Part>(digits);
    explicit Signatures(int columns=k,int radix=k+1){
        std::array<unsigned,k> power{};power[0]=1;
        for(int i=1;i<k;++i)power[i]=power[i-1]*radix;
        for(int start:{0,4}){
            auto& table=start?last:first;
            for(int key=0;key<digits;++key){
                int z=key;for(int i=start+3;i>=start;--i){
                    int val=z%n;z/=n;
                    for(int c=0;c<columns;++c){int s=mod(val-c);
                        table[key].forward[s]+=(c+1)*power[i];
                        if(c<k)table[key].transpose[s]+=(i+1)*power[c];
                        else if(c==k)table[key].ninth[s]=i+1;}
                }
            }
        }
    }
    template<class Fn>void each(const Language& p,std::size_t lo,std::size_t hi,Fn fn)const{
        for(std::size_t h=lo;h<hi;++h)for(int r=0;r<seven_orders;++r){
            int id=int(h)*seven_orders+r;unsigned bits=p.bad[id];if(!bits)continue;
            Seven t=p.prefix.entries(id);int a=((t[0]*n+t[1])*n+t[2])*n+t[3],b=((t[4]*n+t[5])*n+t[6])*n;
            while(bits){int v=__builtin_ctz(bits);bits&=bits-1;fn(id,v,first[a],last[b+v]);}
        }
    }
    std::uint64_t refine(Language& p,int threads)const{
        std::vector<std::vector<std::uint64_t>> local(threads,std::vector<std::uint64_t>(std::size_t(n)*words));
        auto size=p.prefix.masks.size();
        worker_chunks(size,threads,8,[&](int th,std::size_t lo,std::size_t hi){
            auto& data=local[th];
            each(p,lo,hi,[&](int,int,const Part& f,const Part& g){
                for(int s=0;s<n;++s){unsigned code=f.forward[s]+g.forward[s];
                    data[std::size_t(s)*words+code/64]|=std::uint64_t(1)<<(code%64);}
            });
        });
        auto& seen=local[0];
        for(int t=1;t<threads;++t){for(std::size_t i=0;i<seen.size();++i)seen[i]|=local[t][i];
            std::vector<std::uint64_t>().swap(local[t]);}
        std::vector<std::uint64_t> removed(threads);
        worker_chunks(size,threads,8,[&](int th,std::size_t lo,std::size_t hi){
            each(p,lo,hi,[&](int id,int v,const Part& f,const Part& g){
                for(int s=0;s<n;++s){unsigned code=f.transpose[s]+g.transpose[s];
                    if(!(seen[std::size_t(neg(s))*words+code/64]&(std::uint64_t(1)<<(code%64)))){
                        p.bad[id]&=~(1u<<v);++removed[th];break;
                    }
                }
            });
        });
        return std::accumulate(removed.begin(),removed.end(),std::uint64_t(0));
    }
};
}
