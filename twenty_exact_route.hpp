// Reconstruct the ordinary ranks along the canonical ordered descent. Each
// step acts on the rank slots, so no physical circle or re-ranking is needed.
#pragma once
namespace twenty {
struct ExactRoute {
    const Solver& solver;
    Transport transport;
    struct Root { int mask; std::uint64_t tape; std::vector<Byte> price; };
    std::array<Root,13> roots;

    explicit ExactRoute(const Solver& s):solver(s),transport(s.geom){
        for(int d=-6;d<=6;++d){
            int bits=0;for(int j=0;j<k;++j)bits|=1<<mod(d+j);
            auto& a=roots[6+d];a.mask=s.geom.mask_id[bits];a.tape=0;
            int j=0;
            for(int v=0;v<n;++v)if(!(bits&(1<<v)))
                a.tape|=std::uint64_t(mod(v-d-k))<<(4*j++);
            a.price.resize(full_orders);Eight alpha;
            for(int r=0;r<full_orders;++r){
                for(int i=0;i<k;++i){
                    int pos=mod(d+i),at=__builtin_popcount(unsigned(bits&((1<<pos)-1)));
                    alpha[i]=s.exact.permutations[r][at];
                }
                a.price[r]=s.transfers->plan[6+d][rank8(alpha)].cost;
            }
        }
    }
    Solver::Route get(std::size_t id,int b)const{
        const auto& dist=solver.ordered[b];int price=dist[id],depth=0;
        std::array<std::uint16_t,64> changes;
        for(int level=price;level>=0;--level){
            int h=int(id/full_orders),r=int(id%full_orders);
            for(int d:{b,-b}){
                const auto& a=roots[6+d];
                if(a.mask!=h||a.price[r]!=level)continue;
                auto tape=a.tape;while(depth)tape=transport.slots[changes[--depth]].apply(tape);
                return {d,price,0,tape,{}};
            }
            bool found=false;
            for(const auto& e:solver.geom.edges[h]){
                auto next=std::size_t(e.other)*full_orders+solver.exact.maps[e.product].to[r];
                if(dist[next]+1!=level)continue;
                changes[depth++]=transport.edges[h][Transport::letter(e.move)].ordinary;
                id=next;found=true;break;
            }
            if(!found)throw std::logic_error("Ordered route lacks a physical predecessor");
        }
        throw std::logic_error("Ordered route failed to reach a transfer");
    }
};
}
