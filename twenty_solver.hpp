// Physical words for the two eight-label projections. Both reuse the seven
// exact two-part metrics on the remaining twelve sites.
#pragma once
namespace twenty {
inline Circle inverse(const Circle& p){Circle q;for(int i=0;i<n;++i)q[p[i]]=i;return q;}
inline Circle reflected(const Circle& p){
    Circle q;for(int i=0;i<n;++i)q[i]=mod(-p[mod(-i)]);return q;
}
inline int reflected_letter(int mv){
    return (mv>0?-1:1)*(1+mod(1-std::abs(mv)-3));
}
inline Circle relative_chart(const Circle& p,int seam){
    Circle q;for(int i=0;i<n;++i)q[i]=relative(p[mod(seam+i)],seam);return q;
}
inline Eight window(const Circle& p,int seam){
    Eight t;for(int j=0;j<k;++j)t[j]=relative(p[mod(seam+j)],seam);return t;
}
constexpr std::array<int,7> radii{23,20,18,16,14,13,13};
struct Solver {
    const Geometry& geom;
    const ExactEight& exact;
    Census graph{m};
    std::array<Mapping<Byte>,7> child,cost,ordered;
    std::array<Mapping<std::uint64_t>,7> tapes;
    std::array<Mapping<std::int8_t>,7> backs;
    std::unique_ptr<Transfers> transfers;
    std::vector<std::array<Byte,n>> ordinary;
    std::array<std::vector<Byte>,13> prices,worst;
    int rank_add[6][64]{};
    bool has_ordered;
    Solver(const std::string& directory,const Geometry& g,const ExactEight& e,bool ordered_data):
        geom(g),exact(e),ordinary(g.masks.size()),has_ordered(ordered_data){
        for(int b=0;b<=6;++b){
            child[b].open(directory+"/w4_packet_radius_"+std::to_string(b)+".bin",graph.total);
            cost[b].open(file(directory,b,"cost"),layouts);
            backs[b].open(file(directory,b,"back"),layouts);
            tapes[b].open(file(directory,b,"tape"),layouts);
            if(ordered_data)ordered[b].open(file(directory,b,"ordered"),full_layouts);
        }
        transfers=std::make_unique<Transfers>(graph,child[0].data);
        for(int d=-6;d<=6;++d){
            transfers->extend(d);prices[6+d].resize(full_orders);worst[6+d].assign(orders,0);
            for(int r=0;r<full_orders;++r){
                int tag=signature(g,transfers->perm[r]),price=transfers->plan[6+d][r].cost;
                prices[6+d][tag]=price;auto& w=worst[6+d][tag/16];w=std::max<int>(w,price);
            }
        }
        for(int h=0;h<int(g.masks.size());++h){
            int j=0;for(int i=0;i<n;++i)ordinary[h][i]=(g.masks[h]&(1<<i))?255:j++;
        }
        int fac[]={1,1,2,6,24,120,720};
        for(int v=0;v<6;++v)for(int mask=0;mask<64;++mask)
            rank_add[v][mask]=fac[__builtin_popcount(unsigned(mask))]*__builtin_popcount(unsigned(mask&((1<<v)-1)));
    }
    struct Route {int d,g,root;std::uint64_t tape;Order gather;};
    static bool inverse_child(int d){return d>=0||d==-6;}
    int route_cost(int id,int flip,int b)const{
        auto value=tapes[b][id];int d=(value>>60)?-b:b,tag=int((value>>44)&65535)^flip;
        return cost[b][id]-worst[6+d][tag/16]+prices[6+d][tag];
    }
    Route lookup(int id,int flip,int b)const{
        auto value=tapes[b][id];int d=(value>>60)?-b:b,tag=int((value>>44)&65535)^flip;
        int g=cost[b][id]-worst[6+d][tag/16]+prices[6+d][tag];
        return {d,g,0,unpack_slots(value),{}};
    }
    State child_id(const Circle& q,int seam,int mask,std::uint64_t tape)const{
        int usedlo=0,usedhi=0,mask12=0,lo=0,hi=0;
        for(int j=m-1;j>=0;--j){
            int val=relative(q[mod(seam+k+j)],seam);
            int v=(tape>>(4*ordinary[mask][val]))&15;
            if(v<6){lo+=rank_add[v][usedlo];usedlo|=1<<v;mask12|=1<<j;}
            else{v-=6;hi+=rank_add[v][usedhi];usedhi|=1<<v;}
        }
        return State(graph.mask_index[mask12])*graph.chunk+lo*720+hi;
    }
    int length(const Circle& p,int seam,int h,const Route& r)const{
        State child_state=child_id(p,seam,h,r.tape);
        return r.g+child[std::abs(r.d)][inverse_child(r.d)?graph.inverse(child_state):child_state];
    }
    Route trace(const Eight& start,int b,bool use_ordered)const{
        auto t=start;auto id=use_ordered?exact.identify(t):std::size_t(geom.identify(t).first);
        int per=use_ordered?full_orders:orders;
        Circle target;std::iota(target.begin(),target.end(),0);Order gather;
        for(;;){
            int h=int(id/per),mv=0;
            if(!use_ordered)mv=backs[b][id];
            else{
                int level=ordered[b][id],at=int(id%per),root_cost=100;
                for(int sg:{1,-1}){
                    int d=sg*b,mask=0;for(int j=0;j<k;++j)mask|=1<<mod(d+j);
                    if(geom.masks[h]!=mask)continue;
                    Eight order;for(int j=0;j<k;++j)order[mod(t[j]-d)]=j;
                    root_cost=std::min(root_cost,transfers->plan[6+d][rank8(order)].cost);
                }
                if(root_cost!=level){
                    for(const auto& e:geom.edges[h]){
                        auto next=std::size_t(e.other)*full_orders+exact.maps[e.product].to[at];
                        if(ordered[b][next]+1==level){mv=e.move;break;}
                    }
                    if(!mv)throw std::logic_error("Ordered distance lacks a predecessor");
                }
            }
            if(!mv)break;
            gather.push_back(mv);turn(target,mv);
            for(auto& v:t)v=moved(v,mv);
            id=use_ordered?exact.identify(t):std::size_t(geom.identify(t).first);
        }
        int h=int(id/per);int startmask=0;for(int v:start)startmask|=1<<v;
        for(int sg:{1,-1}){
            int d=sg*b,mask=0;for(int j=0;j<k;++j)mask|=1<<mod(d+j);
            if(geom.masks[h]!=mask)continue;
            Eight alpha;for(int j=0;j<k;++j)alpha[mod(t[j]-d)]=j;
            int root=rank8(alpha),g=int(gather.size())+transfers->plan[6+d][root].cost;
            std::array<int,n> ranks{};for(int j=0;j<m;++j)ranks[target[mod(d+k+j)]]=j;
            std::uint64_t tape=0;int at=0;
            for(int v=0;v<n;++v)if(!(startmask&(1<<v)))tape|=std::uint64_t(ranks[v])<<(4*at++);
            if(use_ordered&&g!=ordered[b][exact.identify(start)])throw std::logic_error("Incorrect ordered trace");
            return {d,g,root,tape,std::move(gather)};
        }
        throw std::logic_error("Trace ended outside a root");
    }
    Order word(const Circle& p,int seam,int b,bool use_ordered)const{
        auto t=window(p,seam);auto [id,flip]=geom.identify(t);auto r=trace(t,b,use_ordered);
        if(!use_ordered){auto found=lookup(id,flip,b);if(found.tape!=r.tape||found.d!=r.d||found.g!=r.g)
            throw std::logic_error("Quotient lookup differs from physical trace");}
        Order sigma(m),path;
        for(int j=0;j<m;++j)sigma[j]=(r.tape>>(4*ordinary[id/orders][relative(p[mod(seam+k+j)],seam)]))&15;
        auto [front,back]=graph.recover(sigma,[&](State i){return child[b][inverse_child(r.d)?i:graph.inverse(i)];});
        for(int mv:front)path.push_back(translate(mv,seam+k));
        const auto& plan=transfers->plan[6+r.d][r.root];int displacement=0;
        auto part=[&](const Part& t){
            auto action=Transfers::action(t.d,transfers->perm[t.order],t.pad);Order inv(m);
            for(int j=0;j<m;++j)inv[action[j]]=j;
            auto [u,v]=graph.recover(inv,[&](State i){return child[0][i];});
            u.insert(u.end(),v.begin(),v.end());
            for(int mv:u)path.push_back(translate(mv,seam+displacement+std::min(t.d,0)-t.pad));
            displacement+=t.d;
        };
        part(plan.first);if(plan.paired)part(plan.second);
        for(int mv:back)path.push_back(translate(mv,seam+r.d+k));
        for(auto it=r.gather.rbegin();it!=r.gather.rend();++it)path.push_back(translate(-*it,seam));
        Circle test=p;for(int mv:path)turn(test,mv);
        if(!std::is_sorted(test.begin(),test.end())||int(path.size())!=length(p,seam,id/orders,r))
            throw std::logic_error("Full sorting word failed replay");
        return path;
    }
    struct Witness {int seam=-1,b=0,initial=0;bool inv=false,fully_ordered=false;};
    bool direct(const Circle& p,int limit,Witness& w,bool full=false)const{
        constexpr std::array<int,7> try_b{3,2,4,1,5,0,6};
        for(int j=0;j<n;++j){
            int s=(7*j+4)%n;auto t=window(p,s);auto [id,flip]=geom.identify(t);
            auto fid=full?exact.identify(t):0;
            for(int b:try_b){
                if(full&&ordered[b][fid]>limit)continue;
                auto r=full?trace(t,b,true):lookup(id,flip,b);
                if(r.g+radii[b]<=limit||length(p,s,id/orders,r)<=limit){
                    w.seam=s;w.b=b;w.fully_ordered=full;return true;
                }
            }
        }
        return false;
    }
    Witness solve(const Circle& original,int limit)const{
        auto inv=inverse(original);Witness w;
        for(bool deep:{false,true}){
            if(deep&&!has_ordered)continue;
            for(bool i:{false,true}){
                w.inv=i;w.initial=0;if(direct(i?inv:original,limit,w,deep))return w;
            }
            for(bool i:{false,true})for(int start=1;start<=n;++start)for(int sign:{1,-1}){
                w.inv=i;w.initial=start*sign;auto p=i?inv:original;turn(p,w.initial);
                if(direct(p,limit-1,w,deep))return w;
            }
        }
        return w;
    }
    Order word(const Circle& original,const Witness& w)const{
        auto p=w.inv?inverse(original):original;if(w.initial)turn(p,w.initial);
        auto path=word(p,w.seam,w.b,w.fully_ordered);
        if(w.initial)path.insert(path.begin(),w.initial);
        if(w.inv){std::reverse(path.begin(),path.end());for(int& m:path)m=-m;}
        p=original;for(int m:path)turn(p,m);
        if(!std::is_sorted(p.begin(),p.end()))throw std::logic_error("Transformed word failed replay");
        return path;
    }
    bool symmetric_word(const Circle& original,int limit,Order& answer)const{
        for(bool mirror:{false,true}){
            auto p=mirror?reflected(original):original;
            auto w=solve(p,limit);if(w.seam<0)continue;
            answer=word(p,w);if(mirror)for(int& v:answer)v=reflected_letter(v);
            return true;
        }
        return false;
    }
    bool public_word(const Circle& original,int cap,Order& answer)const{
        if(!symmetric_word(original,cap,answer)){
            int parity=0;for(int i=0;i<n;++i)for(int j=0;j<i;++j)parity^=original[j]>original[i];
            if(parity!=(cap&1))return false;
            auto neighbor=original;turn(neighbor,1);
            if(!symmetric_word(neighbor,cap-1,answer))return false;
            answer.insert(answer.begin(),1);
        }
        auto check=original;for(int v:answer)turn(check,v);
        if(!std::is_sorted(check.begin(),check.end())||int(answer.size())>cap)
            throw std::logic_error("Public witness failed replay");
        return true;
    }
};
}
