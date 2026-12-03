// Exact table constraints on both permutations. When two entries of a window
// remain, condition on either entry and consult the one-hole table for the other.
#pragma once
namespace twenty {
struct HoleTable {
    std::vector<unsigned> keys,choices;
    unsigned shift=0,mask=0;
    void allocate(std::uint64_t size){
        std::size_t slots=2;unsigned bits=1;
        while(slots<size+size/2+1){slots*=2;++bits;}
        if(bits>31)throw std::logic_error("Sparse hole table too large");
        shift=32-bits;mask=unsigned(slots-1);keys.assign(slots,0);choices.assign(slots,0);
    }
    unsigned home(unsigned key)const{return (key*2654435761u)>>shift;}
    void add(unsigned key,int value){
        unsigned i=home(key);while(keys[i]&&keys[i]!=key+1)i=(i+1)&mask;
        keys[i]=key+1;choices[i]|=1u<<value;
    }
    unsigned get(unsigned key)const{
        unsigned i=home(key);while(keys[i]&&keys[i]!=key+1)i=(i+1)&mask;return choices[i];
    }
};
struct WindowSupport {
    std::array<HoleTable,4> holes;
    std::vector<unsigned> negated=std::vector<unsigned>(1<<n,0);
    std::array<unsigned,n> windows{};
    explicit WindowSupport(const Language& lang){
        auto count=lang.count();
        for(auto& t:holes)t.allocate(count);
        for(int i=0;i<n;++i)windows[i]=rotate_bits(255,i);
        for(int u=1;u<=all;++u)negated[u]=negated[u&(u-1)]|(1u<<neg(__builtin_ctz(unsigned(u))));
        for(int id=0;id<nodes;++id){
            unsigned choices=lang.bad[id];if(!choices)continue;
            auto t=lang.prefix.entries(id);std::array<int,4> key{};std::array<int,7> d{};
            for(int i=0;i<7;++i)d[i]=relative(t[i],i);
            for(int z=0;z<4;++z){int hole=z==0?7:z;
                for(int i=0;i<7;++i)if(i!=hole)key[z]=n*key[z]+d[i];}
            while(choices){
                int v=__builtin_ctz(choices);choices&=choices-1;int last=relative(v,7);
                holes[0].add(key[0],last);
                for(int z=1;z<4;++z)holes[z].add(n*key[z]+last,d[z]);
            }
        }
    }
    // Missing slot 0 is reflected to 7, and 4,5,6 to 3,2,1. Any possible
    // counterexample must satisfy the reflected windows as well.
    unsigned choices(const Circle& p,int start,int missing)const{
        int pos=relative(missing,start);bool mirror=pos==0||(pos>=4&&pos<=6);
        int hole=mirror?7-pos:pos,code=0;
        for(int j=0;j<8;++j)if(j!=hole){
            int i=mod(start+(mirror?7-j:j));int d=relative(p[i],i);
            code=n*code+(mirror?neg(d):d);
        }
        unsigned a=holes[hole==7?0:hole].get(code);
        return rotate_bits(mirror?negated[a]:a,missing);
    }
    bool full(const Circle& p,int start)const{
        int i=mod(start+7);
        return choices(p,start,i)&(1u<<p[i]);
    }
};
struct CSPState {
    Circle p,inv;
    std::array<unsigned,n> forward,backward;
    unsigned free_pos=all,free_val=all;
    CSPState(){p.fill(255);inv.fill(255);}
    bool restrict(bool inverted,int i,unsigned allowed,bool& changed){
        auto& a=inverted?backward:forward;auto& b=inverted?forward:backward;
        unsigned lost=a[i]&~allowed;if(!lost)return a[i]!=0;
        changed=true;a[i]&=allowed;
        while(lost){int j=__builtin_ctz(lost);lost&=lost-1;b[j]&=~(1u<<i);if(!b[j])return false;}
        return a[i]!=0;
    }
    bool set(int i,int v,bool& changed){
        if(!(forward[i]&(1u<<v)))return false;
        if(p[i]!=255)return p[i]==v;
        if(!restrict(false,i,1u<<v,changed)||!restrict(true,v,1u<<i,changed))return false;
        p[i]=v;inv[v]=i;free_pos^=1u<<i;free_val^=1u<<v;changed=true;return true;
    }
};
struct ConstraintSearch {
    const Language& language;const Solver& solver;WindowSupport support;
    int cap,max_holes;
    std::mutex output;std::vector<Circle> missing;
    ConstraintSearch(const Language& l,const Solver& s,int c,int h):language(l),solver(s),support(l),cap(c),max_holes(h){}
    bool window(CSPState& state,bool inv,int start,unsigned unknown,bool& changed)const{
        Circle& p=inv?state.inv:state.p;auto& dom=inv?state.backward:state.forward;
        if(!unknown)return support.full(p,start);
        int a=__builtin_ctz(unknown);unknown&=unknown-1;
        if(!unknown)return state.restrict(inv,a,support.choices(p,start,a),changed);
        int b=__builtin_ctz(unknown);unknown&=unknown-1;
        if(unknown){
            if(max_holes<3||(unknown&(unknown-1)))return true;
            int c=__builtin_ctz(unknown);
            // Restrict only when at most two possibilities need be conditioned
            // on for the third site. Singletons will be assigned immediately.
            if(__builtin_popcount(dom[a])<__builtin_popcount(dom[c]))std::swap(a,c);
            if(__builtin_popcount(dom[b])<__builtin_popcount(dom[c]))std::swap(b,c);
            if(__builtin_popcount(dom[c])>2)return true;
            unsigned ac=0,bc=0,cc=0,z=dom[c];
            while(z){int v=__builtin_ctz(z);z&=z-1;p[c]=v;unsigned options=dom[a]&~(1u<<v);
                while(options){int u=__builtin_ctz(options);options&=options-1;p[a]=u;
                    unsigned ok=support.choices(p,start,b)&dom[b];
                    if(ok){ac|=1u<<u;bc|=ok;cc|=1u<<v;}
                }
                p[a]=255;
            }
            p[c]=255;
            return state.restrict(inv,a,ac,changed)&&state.restrict(inv,b,bc,changed)&&state.restrict(inv,c,cc,changed);
        }
        if(__builtin_popcount(dom[a])>__builtin_popcount(dom[b]))std::swap(a,b);
        unsigned ac=0,bc=0,options=dom[a];
        while(options){int u=__builtin_ctz(options);options&=options-1;p[a]=u;
            unsigned ok=support.choices(p,start,b)&dom[b];if(ok){ac|=1u<<u;bc|=ok;}}
        p[a]=255;return state.restrict(inv,a,ac,changed)&&state.restrict(inv,b,bc,changed);
    }
    static bool prefix_minimal(const CSPState& st,const std::array<int,8>& seed){
        for(const Circle* q:{&st.p,&st.inv})for(int s=0;s<n;++s)if((*q)[s]!=255){
            int d=relative((*q)[s],s);
            for(int sign:{1,-1}){
                int a=sign>0?d:neg(d);if(a<seed[0])return false;if(a>seed[0])continue;
                int j=s;
                for(int i=1;i<8;++i){j=mod(j+sign);if((*q)[j]==255)break;
                    int v=sign>0?relative((*q)[j],j):relative(j,(*q)[j]);
                    if(v<seed[i])return false;if(v>seed[i])break;}
            }
        }
        return true;
    }
    bool propagate(CSPState& st,const std::array<int,8>& seed)const{
        bool changed=true;
        while(changed){
            changed=false;
            for(bool inv:{false,true}){
                unsigned free=inv?st.free_val:st.free_pos;auto& dom=inv?st.backward:st.forward;
                while(free){
                    int i=__builtin_ctz(free);free&=free-1;unsigned a=dom[i];
                    if(!a)return false;if(!(a&(a-1))){int j=__builtin_ctz(a);
                        if(!st.set(inv?j:i,inv?i:j,changed))return false;}
                }
            }
            if(!prefix_minimal(st,seed))return false;
            for(bool inv:{false,true}){
                unsigned free=inv?st.free_val:st.free_pos;
                for(int s=0;s<n;++s){unsigned unknown=free&support.windows[s];
                    if(__builtin_popcount(unknown)<=max_holes&&!window(st,inv,s,unknown,changed))return false;}
            }
        }
        return true;
    }
    void walk(CSPState& st,const std::array<int,8>& seed,Count& count){
        ++count.nodes;if(!propagate(st,seed))return;
        if(!st.free_pos){
            int size=Completion::orbit(st.p,st.inv);if(!size)return;
            ++count.reps;count.perms+=size;
            if(solver.solve(st.p,cap).seam<0){++count.unknown;std::lock_guard<std::mutex> lock(output);missing.push_back(st.p);}
            return;
        }
        int best=21,i=-1;bool iv=false;
        for(bool inv:{false,true}){
            unsigned free=inv?st.free_val:st.free_pos;auto& dom=inv?st.backward:st.forward;
            while(free){int j=__builtin_ctz(free);free&=free-1;int t=__builtin_popcount(dom[j]);
                if(t<best){best=t;i=j;iv=inv;}}
        }
        unsigned options=(iv?st.backward:st.forward)[i];while(options){int v=__builtin_ctz(options);options&=options-1;
            auto next=st;bool changed=false;if(next.set(iv?v:i,iv?i:v,changed))walk(next,seed,count);}
    }
    Count run(int threads,int mask_end=-1){
        std::vector<Count> counts(threads);
        const auto& pr=language.prefix;auto size=pr.masks.size();if(mask_end>=0)size=std::min(size,std::size_t(mask_end));
        worker_chunks(size,threads,4,[&](int th,std::size_t lo,std::size_t hi){
            for(std::size_t h=lo;h<hi;++h)for(int r=0;r<seven_orders;++r){
                int id=h*seven_orders+r;unsigned options=language.bad[id];if(!options)continue;
                auto t=pr.entries(id);std::array<int,8> seed{};int a=t[0];if(a>n/2)continue;
                bool good=true;for(int i=0;i<7;++i){seed[i]=relative(t[i],i);if(std::min(seed[i],neg(seed[i]))<a)good=false;}
                if(!good)continue;
                while(options){int v=__builtin_ctz(options);options&=options-1;seed[7]=relative(v,7);
                    if(std::min(seed[7],neg(seed[7]))<a)continue;
                    CSPState st;for(int i=0;i<n;++i){unsigned allow=0;
                        for(int j=0;j<n;++j)if(std::min(relative(i,j),relative(j,i))>=a)allow|=1u<<j;
                        st.forward[i]=st.backward[i]=allow;}
                    bool changed=false;good=true;
                    for(int i=0;i<8&&good;++i)good=st.set(i,i==7?v:t[i],changed);
                    if(good)walk(st,seed,counts[th]);
                }
            }
        });
        Count c;for(auto z:counts){c.nodes+=z.nodes;c.reps+=z.reps;c.perms+=z.perms;c.unknown+=z.unknown;}return c;
    }
};
}
