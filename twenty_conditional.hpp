// Conditional upper bounds for a second physical gathering of the same packet.
#pragma once
namespace twenty {
struct ConditionalTable {
    static constexpr int depth=8;
    std::array<int,depth+2> start{};
    ConditionalTable(){
        int size=1;
        for(int d=0;d<=depth;++d){start[d+1]=start[d]+size;size*=m-d;}
    }
    static int append(int prefix,int used,int v,int d){
        return prefix*(m-d)+__builtin_popcount(unsigned(((1<<v)-1)&~used));
    }
    template<class P>int key(const P& p,int length)const{
        int used=0,r=0;
        for(int d=0;d<length;++d){
            int v=p[PacketTailTree<m>::site(d)];r=append(r,used,v,d);used|=1<<v;
        }
        return start[length]+r;
    }
    using Entry=std::array<Byte,4>;
    void make(const std::string& dir,int b)const{
        Census graph(m);Mapping<Byte> ds;
        ds.open(dir+"/w4_packet_radius_"+std::to_string(b)+".bin",graph.total);
        std::array<State,64> histogram{};
        for(State i=0;i<graph.total;++i)++histogram[ds[i]];
        int cutoff=radii[b];State top=0;
        while(cutoff>0 && top+histogram[cutoff]<=20000000u)top+=histogram[cutoff--];
        Entry base{};
        for(int j=0;j<4;++j)base[j]=Byte(cutoff-((cutoff^j)&1));
        std::vector<Entry> table(start.back(),base);
        for(State i=0;i<graph.total;++i){
            int distance=ds[i];if(distance<=cutoff)continue;
            auto p=graph.decode(i);std::array<int,m> inv;
            for(int j=0;j<m;++j)inv[p[j]]=j;
            auto& f=table[key(p,depth)][distance&1];
            auto& r=table[key(inv,depth)][2+(distance&1)];
            f=std::max<int>(f,distance);r=std::max<int>(r,distance);
        }
        for(int d=depth-1;d>=0;--d){
            int count=start[d+1]-start[d];
            for(int i=0;i<count;++i){
                auto& row=table[start[d]+i];
                for(int j=0;j<m-d;++j){
                    const auto& child=table[start[d+1]+(m-d)*i+j];
                    for(int h=0;h<4;++h)row[h]=std::max(row[h],child[h]);
                }
            }
        }
        // Check the definition on independently decoded full inputs in both charts.
        std::mt19937 gen(93901+b);
        for(int i=0;i<100000;++i){
            State id=gen()%graph.total;auto p=graph.decode(id);
            for(int dirn=0;dirn<2;++dirn){
                int cost=ds[dirn?graph.inverse(id):id];
                for(int d=0;d<=depth;++d)
                    if(table[key(p,d)][2*dirn+(cost&1)]<cost)
                        throw std::logic_error("Conditional child maximum failed");
            }
        }
        save(file(dir,b,"conditional"),table);
        std::cout<<"Conditional offset "<<b<<" cutoff "<<cutoff<<" high-distance entries "<<top
                 <<" partial rows "<<table.size()<<std::endl;
    }
};
struct ConditionalRoutes:ConditionalTable {
    std::array<Mapping<Entry>,7> data;
    explicit ConditionalRoutes(const std::string& dir){
        for(int b=0;b<=6;++b)data[b].open(file(dir,b,"conditional"),start.back());
    }
};
inline std::uint64_t mirror_slots(const Solver& solver,int mask){
    int reflected=0;
    for(int j=0;j<n;++j)if(mask&(1<<j))reflected|=1<<mod(k-1-j);
    int h=solver.geom.mask_id[reflected],slot=0;std::uint64_t values=0;
    for(int j=0;j<n;++j)if(!(mask&(1<<j)))
        values|=std::uint64_t(solver.ordinary[h][mod(k-1-j)])<<(4*slot++);
    return values;
}
struct SecondaryRoute {
    const ConditionalRoutes* bounds=nullptr;
    int offset=0,component=0,cap=0;
    bool mirrored=false;
    std::array<Byte,m> remap{};
    void set(const ConditionalRoutes& tables,std::uint64_t primary,const Solver::Route& alt,int budget,
             std::uint64_t slots=0){
        bounds=&tables;offset=std::abs(alt.d);cap=budget-alt.g;
        component=2*Solver::inverse_child(alt.d)+((cap+1)&1);
        mirrored=slots!=0;
        for(int j=0;j<m;++j){
            int dest=mirrored?int((slots>>(4*j))&15):j;
            remap[(primary>>(4*j))&15]=(alt.tape>>(4*dest))&15;
        }
    }
    bool advance(int rank,int d,int& prefix,int& used)const{
        if(!bounds||d>=ConditionalTable::depth)return true;
        int v=remap[rank];
        if(mirrored){
            // The alternate chart reads the two ends in the opposite order.
            if(!(d&1)){used|=v<<m;return true;}
            int queued=used>>m;used&=(1<<m)-1;
            prefix=ConditionalTable::append(prefix,used,v,d-1);used|=1<<v;v=queued;
        }
        prefix=ConditionalTable::append(prefix,used,v,d);used|=1<<v;
        if(d<3)return true;
        return bounds->data[offset][bounds->start[d+1]+prefix][component]>cap;
    }
};
inline void audit_conditional(const Solver& solver,const ConditionalRoutes& tables,int samples){
    std::mt19937 gen(470211);Circle p;std::iota(p.begin(),p.end(),0);
    for(int sample=0;sample<samples;++sample){
        std::shuffle(p.begin(),p.end(),gen);auto [id,flip]=solver.geom.identify(window(p,0));
        auto primary=solver.lookup(id,flip,gen()%7);int h=id/orders;Circle q;
        for(bool mirror:{false,true}){
            for(int i=0;i<n;++i)q[i]=mirror?mod(k-1-p[mod(k-1-i)]):p[i];
            auto [oid,oflip]=solver.geom.identify(window(q,0));int oh=oid/orders;
            auto alt=solver.lookup(oid,oflip,gen()%7);
            int budget=solver.length(q,0,oh,alt)-1;
            SecondaryRoute check;
            check.set(tables,primary.tape,alt,budget,mirror?mirror_slots(solver,solver.geom.masks[h]):0);
            int key=0,used=0;
            for(int d=0;d<m;++d){
                int j=PacketTailTree<m>::site(d),src=solver.ordinary[h][p[k+j]];
                int dst=solver.ordinary[oh][q[k+(mirror?m-1-j:j)]];
                int v=(primary.tape>>(4*src))&15;
                if(check.remap[v]!=((alt.tape>>(4*dst))&15)||!check.advance(v,d,key,used))
                    throw std::logic_error("Conditional route contradicts exact child length");
            }
        }
    }
    std::cout<<"Compared "<<2*samples<<" direct or mirrored conditional routes against full costs"<<std::endl;
}
}
