// Exhaust completions of the surviving cyclic windows, also checking the inverse.
// Orbit comparisons use only simultaneous rotations, reflections and inversion.
#pragma once
namespace twenty {
inline unsigned rotate_bits(unsigned a,int s){return ((a<<s)|(a>>(n-s)))&all;}
inline int neg(int d){return d?n-d:0;}
struct Count {std::uint64_t nodes=0,reps=0,perms=0,unknown=0;};
struct Completion {
    const Language& lang;
    const Solver& solver;
    int cap;
    std::array<unsigned,n> windows{};
    std::vector<unsigned> negated=std::vector<unsigned>(1<<n,0);
    using Domains=std::array<unsigned,n>;
    std::array<std::array<Domains,n>,11> pairs{};
    std::mutex output;
    std::vector<Circle> missing;
    Completion(const Language& l,const Solver& s,int budget):lang(l),solver(s),cap(budget){
        for(int i=0;i<n;++i)windows[i]=rotate_bits((1u<<k)-1,i);
        for(int a=1;a<=all;++a){int v=__builtin_ctz(unsigned(a));negated[a]=negated[a&(a-1)]|(1u<<neg(v));}
        for(int first=0;first<=n/2;++first)for(int second=0;second<n;++second)
            for(int i=0;i<n;++i)for(int j=0;j<n;++j){
                if(std::min(i,neg(i))<first||std::min(j,neg(j))<first)continue;
                if((i==first&&j<second)||(neg(j)==first&&neg(i)<second))continue;
                pairs[first][second][i]|=1u<<j;
            }
    }
    bool inverse_constraint(Circle& inv,int s,unsigned unknown,unsigned vacant,Domains& domains)const{
        unsigned miss=windows[s]&unknown;
        if(!miss)return lang.pending(window(inv,s));
        if(miss&(miss-1))return true;
        int v=__builtin_ctz(miss);unsigned possible=vacant&domains[v],keep=0;
        while(possible){
            int pos=__builtin_ctz(possible);possible&=possible-1;inv[v]=pos;
            if(lang.pending(window(inv,s)))keep|=1u<<pos;
        }
        inv[v]=255;domains[v]=keep;
        return keep!=0;
    }
    static int orbit(const Circle& p,const Circle& inv){
        int stabilizer=0;
        for(auto q:{&p,&inv})for(int s=0;s<n;++s)for(int sign:{1,-1}){
            int i=0,j=s;for(;i<n;++i){
                int a=relative(p[i],i),b=sign>0?relative((*q)[j],j):relative(j,(*q)[j]);
                if(b<a)return 0;if(b>a)break;j=mod(j+sign);
            }
            stabilizer+=i==n;
        }
        return 4*n/stabilizer;
    }
    unsigned extensions(const Circle& p,int s,bool left)const{
        Seven q;
        if(left){
            for(int j=0;j<7;++j)q[j]=mod(s+7-p[mod(s+7-j)]);
            return rotate_bits(negated[lang.bad[lang.prefix.index(q)]],mod(s+7));
        }
        for(int j=0;j<7;++j)q[j]=relative(p[mod(s+j)],s);
        return rotate_bits(lang.bad[lang.prefix.index(q)],s);
    }
    void search(Circle& p,Circle& inv,const Domains& domains,const Domains& paired,int left,int right,
                unsigned unknown,unsigned vacant,Count& count){
        ++count.nodes;
        if(!vacant){
            for(int s=0;s<n;++s)if(!lang.pending(window(p,s)))return;
            int size=orbit(p,inv);if(!size)return;
            ++count.reps;count.perms+=size;
            if(solver.solve(p,cap).seam<0){
                ++count.unknown;std::lock_guard<std::mutex> lock(output);missing.push_back(p);
            }
            return;
        }
        int l=mod(left-1),r=right;
        unsigned a=extensions(p,l,true)&unknown,b=extensions(p,mod(r-7),false)&unknown;
        if(!a||!b)return;bool useleft=__builtin_popcount(a)<__builtin_popcount(b);
        int pos=useleft?l:r;unsigned allowed=useleft?a:b;
        unsigned next_vacant=vacant^(1u<<pos);
        while(allowed){
            int v=__builtin_ctz(allowed);allowed&=allowed-1;
            if(!(domains[v]&(1u<<pos)))continue;
            int d=relative(v,pos);
            if((useleft&&!(paired[d]&(1u<<relative(p[left],left))))||
                    (!useleft&&!(paired[relative(p[mod(r-1)],mod(r-1))]&(1u<<d))))continue;
            int before=mod(v-1),after=mod(v+1);
            if((inv[before]!=255&&!(paired[relative(inv[before],before)]&(1u<<neg(d))))||
                    (inv[after]!=255&&!(paired[neg(d)]&(1u<<relative(inv[after],after)))))continue;
            p[pos]=v;inv[v]=pos;unsigned next_unknown=unknown^(1u<<v);Domains next_domains=domains;
            bool good=true;
            for(int j=0;j<k&&good;++j)
                good=inverse_constraint(inv,mod(v-j),next_unknown,next_vacant,next_domains);
            if(good)search(p,inv,next_domains,paired,useleft?l:left,useleft?r:mod(r+1),next_unknown,next_vacant,count);
            p[pos]=255;inv[v]=255;
        }
    }
    Count run(int threads,int mask_end=-1){
        std::vector<Count> parts(threads);
        auto size=lang.prefix.masks.size();if(mask_end>=0)size=std::min(size,std::size_t(mask_end));
        worker_chunks(size,threads,2,[&](int th,std::size_t lo,std::size_t hi){
            auto& count=parts[th];
            for(std::size_t h=lo;h<hi;++h)for(int row=0;row<seven_orders;++row){
                int id=int(h)*seven_orders+row;unsigned choices=lang.bad[id];if(!choices)continue;
                Seven t=lang.prefix.entries(id);int first=t[0],second=relative(t[1],1);
                if(first>n/2)continue;const auto& paired=pairs[first][second];int prior=first;
                bool good=true;for(int j=1;j<7;++j){int d=relative(t[j],j);good&=bool(paired[prior]&(1u<<d));prior=d;}
                if(!good)continue;
                while(choices){
                    int v=__builtin_ctz(choices);choices&=choices-1;
                    if(!(paired[prior]&(1u<<relative(v,7))))continue;
                    Circle p,inv;p.fill(255);inv.fill(255);
                    std::copy_n(t.begin(),7,p.begin());p[7]=v;
                    for(int j=0;j<8;++j)inv[p[j]]=j;
                    unsigned unknown=all^(lang.prefix.masks[h]|(1u<<v)),vacant=all^255;
                    Domains domains;domains.fill(all);good=true;
                    for(int j=0;j<n&&good;++j)good=inverse_constraint(inv,j,unknown,vacant,domains);
                    if(good)search(p,inv,domains,paired,0,8,unknown,vacant,count);
                }
            }
        });
        Count allcounts;for(const auto& a:parts){allcounts.nodes+=a.nodes;allcounts.reps+=a.reps;
            allcounts.perms+=a.perms;allcounts.unknown+=a.unknown;}
        return allcounts;
    }
};
}
