// Twelve ordinary labels retain the order obtained along the chosen gathering path.
// The low eleven nibbles determine the twelfth by xor. The remaining bits store
// the root color pattern, its four within-pair orientation bits, and the shift sign.
#pragma once
namespace twenty {
constexpr std::uint64_t low44=(std::uint64_t(1)<<44)-1;
inline std::uint64_t unpack_slots(std::uint64_t record){
    std::uint64_t tape=record&low44,fold=tape;
    fold^=fold>>32;fold^=fold>>16;fold^=fold>>8;fold^=fold>>4;
    return tape|((fold&15)<<44);
}
inline int signature(const Geometry& g,const Eight& p){
    Eight colors;int seen=0,flip=0;
    for(int j=0;j<k;++j){
        int v=p[j],c=v/2;colors[j]=c;
        if(!(seen&(1<<c))&&(v&1))flip|=1<<c;
        seen|=1<<c;
    }
    return 16*g.color_id[color_code(colors)]+flip;
}
struct SlotChange {
    std::array<std::uint64_t,16> mask{};
    std::array<Byte,16> shift{};
    int count=0;
    explicit SlotChange(const std::array<Byte,m>& source){
        std::array<std::uint64_t,16> parts{};
        for(int j=0;j<m;++j)parts[(j+16-source[j])%16]|=std::uint64_t(15)<<(4*j);
        for(int j=0;j<16;++j)if(parts[j]){mask[count]=parts[j];shift[count++]=4*j;}
    }
    std::uint64_t apply(std::uint64_t tape)const{
        std::uint64_t out=0;
        for(int j=0;j<count;++j){int s=shift[j];out|=((tape<<s)|(tape>>((-s)&63)))&mask[j];}
        return out;
    }
};
struct TraceEdge {int other=-1;std::uint16_t product=0,ordinary=0;};
struct Transport {
    const Geometry& geom;
    std::vector<std::array<TraceEdge,2*n>> edges;
    std::vector<SlotChange> slots;
    explicit Transport(const Geometry& g):geom(g),edges(g.masks.size()){
        std::map<std::array<Byte,m>,int> known;
        for(int h=0;h<int(g.masks.size());++h)for(const auto& e:g.edges[h]){
            int bits=g.masks[h],next=g.masks[e.other],j=0;std::array<Byte,m> a;
            for(int i=0;i<n;++i)if(!(bits&(1<<i))){
                int s=moved(i,e.move);
                a[j++]=__builtin_popcount(unsigned((~next)&((1<<s)-1)));
            }
            auto [it,fresh]=known.emplace(a,int(slots.size()));
            if(fresh)slots.emplace_back(a);
            edges[h][letter(e.move)]={e.other,e.product,std::uint16_t(it->second)};
        }
    }
    static int letter(int move){return 2*(std::abs(move)-1)+int(move<0);}
    std::uint64_t lift(std::uint64_t record,const TraceEdge& e,int flips)const{
        auto tape=slots[e.ordinary].apply(unpack_slots(record));
        return ((record&~low44)^(std::uint64_t(flips)<<44))|(tape&low44);
    }
    std::uint64_t root(int id,int b,const std::vector<int>& worst,int cost)const{
        const auto& g=geom;
        int h=id/orders,r=id%orders,bits=g.masks[h];Eight member;int seen=0;
        for(int j=0;j<k;++j){
            int color=g.patterns[r][j];member[j]=2*color+int((seen>>color)&1);seen|=1<<color;
        }
        for(int sg:{1,-1}){
            int d=sg*b,req=0;for(int j=0;j<k;++j)req|=1<<mod(d+j);
            if(req!=bits)continue;
            Eight order;
            for(int j=0;j<k;++j){int z=mod(d+j);order[j]=member[__builtin_popcount(unsigned(bits&((1<<z)-1)))];}
            int code=signature(g,order);
            if(worst[(d<0)*orders+code/16]!=cost)throw std::logic_error("Incorrect root allowance");
            std::uint64_t tape=0;int q=0;
            for(int z=0;z<n;++z)if(!(bits&(1<<z))){
                int v=mod(z-d-k);if(v>=m)throw std::logic_error("Incorrect root complement");
                tape|=std::uint64_t(v)<<(4*q++);
            }
            return (tape&low44)|(std::uint64_t(code)<<44)|(std::uint64_t(d<0)<<60);
        }
        throw std::logic_error("Incorrect root sites");
    }
    void run(const std::string& dir,int b,const Transfers& transfers,bool audit)const{
        Mapping<Byte> costs;Mapping<std::int8_t> back;Mapping<std::uint64_t> saved;
        costs.open(file(dir,b,"cost"),layouts);back.open(file(dir,b,"back"),layouts);
        std::vector<std::uint64_t> tapes;
        if(audit)saved.open(file(dir,b,"tape"),layouts);else tapes.assign(layouts,0);
        auto table=audit?saved.data:tapes.data();
        std::vector<int> worst(2*orders,0);
        for(int s:{0,1})for(int r=0;r<full_orders;++r){
            int code=signature(geom,transfers.perm[r]);
            int& w=worst[s*orders+code/16];w=std::max(w,transfers.plan[6+(s?-b:b)][r].cost);
        }
        for(int id=0;id<layouts;++id){
            if(!audit&&table[id])continue;
            int cur=id,depth=0;std::array<int,64> chain{};std::uint64_t value=0;
            while(true){
                int mv=back[cur];
                if(!mv){
                    value=root(cur,b,worst,costs[cur]);
                    if(audit){if(value!=table[cur])throw std::logic_error("Incorrect root data");}
                    else tapes[cur]=value;
                    break;
                }
                if(std::abs(mv)>n)throw std::logic_error("Invalid move");
                const auto& e=edges[cur/orders][letter(mv)];int r=cur%orders;
                if(e.other<0)throw std::logic_error("Stationary predecessor");
                const auto& map=geom.maps[e.product];int next=e.other*orders+map.to[r];
                if(costs[next]+1!=costs[cur])throw std::logic_error("Invalid path length");
                if(audit){
                    if(table[cur]!=lift(table[next],e,map.flips[r]))throw std::logic_error("Incorrect path transport");
                    break;
                }
                if(depth==int(chain.size()))throw std::logic_error("Path too long");
                chain[depth++]=cur;cur=next;
                if(table[cur]){value=table[cur];break;}
            }
            while(depth){
                cur=chain[--depth];const auto& e=edges[cur/orders][letter(back[cur])];
                value=lift(value,e,geom.maps[e.product].flips[cur%orders]);tapes[cur]=value;
            }
        }
        if(!audit)save(file(dir,b,"tape"),tapes);
        std::cout<<(audit?"Audited ":"Built ")<<layouts<<" quotient paths at offset "<<b<<std::endl;
    }
};
}
