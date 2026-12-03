// Intersect the exceptional twelve-site completions of two physical routes.
// Sampling only chooses which intersections to build. Every stored row list
// is obtained by testing the complete primary list against the second route.
#pragma once
#include <unordered_map>

namespace twenty {
struct JoinKey {
    std::uint64_t letters;
    int first,second;
    bool reversed;
    bool operator==(const JoinKey& k)const {
        return letters==k.letters && first==k.first && second==k.second && reversed==k.reversed;
    }
};
struct JoinHash {
    std::size_t operator()(const JoinKey& k)const {
        auto z=k.letters^((std::uint64_t(k.first)*1009+k.second)*741103597u+k.reversed);
        z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
        return (z^(z>>27))*UINT64_C(0x94d049bb133111eb);
    }
};
struct JoinOption {
    Solver::Route route;
    State tail;
    bool mirrored;
    int tag()const{return (route.d+6)*64+route.g;}
};
inline JoinKey join_key(const JoinOption& primary,const JoinOption& secondary,std::uint64_t slots){
    std::uint64_t letters=0;
    for(int j=0;j<m;++j){
        int from=(primary.route.tape>>(4*j))&15;
        int slot=secondary.mirrored?(slots>>(4*j))&15:j;
        letters|=((secondary.route.tape>>(4*slot))&15)<<(4*from);
    }
    return {letters,primary.tag(),secondary.tag(),secondary.mirrored};
}
using JoinRow=std::array<Byte,m>;
inline JoinRow decode_join_row(std::uint64_t row){
    JoinRow p{};
    for(int d=0;d<m;++d)p[TailTree::site(d)]=TailTree::digit(row,d);
    return p;
}

struct JoinCatalog {
    const Solver& solver;
    const Tails& tails;
    int cap;
    std::unordered_map<JoinKey,std::unique_ptr<TailTree>,JoinHash> trees;
    JoinCatalog(const Solver& s,const Tails& t,int c):solver(s),tails(t),cap(c){}
    const TailTree& primary_tree(int code)const{
        int d=code/64-6;
        const auto& both=*tails.trees[std::abs(d)][code%64];
        return Solver::inverse_child(d)?both.inverse:both.direct;
    }
    int exact_cost(const JoinRow& p,const JoinKey& key)const{
        int lo=0,hi=0,usedlo=0,usedhi=0,mask=0;
        for(int j=m-1;j>=0;--j){
            int source=p[key.reversed?m-1-j:j];
            int v=(key.letters>>(4*source))&15;
            if(v<6){lo+=solver.rank_add[v][usedlo];usedlo|=1<<v;mask|=1<<j;}
            else{v-=6;hi+=solver.rank_add[v][usedhi];usedhi|=1<<v;}
        }
        State id=State(solver.graph.mask_index[mask])*solver.graph.chunk+lo*720+hi;
        int d=key.second/64-6;
        return key.second%64+solver.child[std::abs(d)][Solver::inverse_child(d)?solver.graph.inverse(id):id];
    }
    template<class Visitor>
    void routes(const Eight& fixed,State upper,Visitor visit)const{
        auto [id,flip]=solver.geom.identify(fixed);
        auto [other,opposite]=solver.geom.identify(Language::reflected(fixed));
        std::array<JoinOption,14> choices;
        int best=0;
        for(int side=0;side<2;++side)for(int b=0;b<=6;++b){
            auto route=solver.lookup(side?other:id,side?opposite:flip,b);
            int j=7*side+b;
            choices[j]={route,tails.exceptions[b][route.g],bool(side)};
            if(!side&&choices[j].tail<choices[best].tail)best=j;
        }
        const auto& primary=choices[best];
        if(!primary.tail||primary.tail>upper)return;
        auto slots=mirror_slots(solver,solver.geom.masks[id/orders]);
        for(int j=0;j<14;++j)if(j!=best)
            visit(primary,choices[j],join_key(primary,choices[j],slots));
    }
    void audit(const Circle& p,const Eight& fixed,State upper)const{
        auto [id,flip]=solver.geom.identify(fixed);
        auto mirror=p;for(int j=0;j<n;++j)mirror[j]=mod(k-1-p[mod(k-1-j)]);
        auto [other,oflip]=solver.geom.identify(window(mirror,0));
        routes(fixed,upper,[&](const JoinOption& primary,const JoinOption& second,const JoinKey& key){
            JoinRow row;
            for(int j=0;j<m;++j){
                int slot=solver.ordinary[id/orders][p[k+j]];
                row[j]=(primary.route.tape>>(4*slot))&15;
            }
            int want=solver.length(second.mirrored?mirror:p,0,(second.mirrored?other:id)/orders,second.route);
            if(want!=exact_cost(row,key))throw std::logic_error("joined route differs from physical chart");
        });
    }
    void build(const Language& language,State upper,State row_limit,int samples,int key_limit,int threads){
        std::unordered_map<JoinKey,int,JoinHash> frequency;
        std::mt19937 rng(2344051);int eligible=0;
        const std::uint64_t limit=10000+std::uint64_t(samples)*500;
        for(std::uint64_t tries=0;eligible<samples && tries<limit;++tries){
            int id=rng()%nodes;unsigned opts=language.bad[id];if(!opts)continue;
            for(int j=rng()%__builtin_popcount(opts);j>0;--j)opts&=opts-1;
            Eight fixed;auto prefix=language.prefix.entries(id);
            std::copy_n(prefix.begin(),7,fixed.begin());fixed[7]=__builtin_ctz(opts);
            bool used=false;
            routes(fixed,upper,[&](const auto&,const auto& alt,const JoinKey& key){
                if(alt.tail<solver.graph.total/3)++frequency[key];used=true;
            });
            if(!used)continue;
            if(eligible<500){
                Circle p{};std::copy(fixed.begin(),fixed.end(),p.begin());
                int i=k;for(int v=0;v<n;++v)if(std::find(fixed.begin(),fixed.end(),v)==fixed.end())p[i++]=v;
                std::shuffle(p.begin()+k,p.end(),rng);audit(p,fixed,upper);
            }
            ++eligible;
        }
        constexpr int draws=192;
        std::map<int,std::array<JoinRow,draws>> trials;
        std::vector<std::pair<double,JoinKey>> scored;
        for(const auto& v:frequency){
            if(v.second<3)continue;
            const auto& key=v.first;const auto& tree=primary_tree(key.first);
            auto [it,fresh]=trials.try_emplace(key.first);
            if(fresh)for(auto& p:it->second)p=decode_join_row(tree.rows[rng()%tree.rows.size()]);
            int hit=0;
            for(const auto& p:it->second)hit+=exact_cost(p,key)>cap;
            if((hit+1)*tree.rows.size()>std::uint64_t(2)*draws*row_limit)continue;
            double estimate=double(hit+1)*tree.rows.size()/draws;
            scored.push_back({v.second/(1+estimate/row_limit),key});
        }
        std::sort(scored.begin(),scored.end(),[](const auto& a,const auto& b){
            if(a.first!=b.first)return a.first>b.first;
            return std::tie(a.second.first,a.second.second,a.second.letters,a.second.reversed)<
                   std::tie(b.second.first,b.second.second,b.second.letters,b.second.reversed);
        });
        if(int(scored.size())>key_limit)scored.resize(key_limit);
        std::vector<std::unique_ptr<TailTree>> built(scored.size());
        worker_chunks(scored.size(),threads,1,[&](int,std::size_t lo,std::size_t hi){
            for(auto j=lo;j<hi;++j){
                const auto& key=scored[j].second;auto joined=std::make_unique<TailTree>();
                const auto& primary=primary_tree(key.first);
                for(auto row:primary.rows){
                    int cost=exact_cost(decode_join_row(row),key);
                    if((cost-cap)%2==0)throw std::logic_error("joined child parity disagrees");
                    if(cost>cap)joined->rows.push_back(row);
                    if(joined->rows.size()>row_limit)break;
                }
                if(joined->rows.size()>row_limit)continue;
                // The primary rows were sorted, and filtration preserves that order.
                joined->nodes.resize(1);joined->build(0,0,int(joined->rows.size()),0);
                built[j]=std::move(joined);
            }
        });
        std::uint64_t rows=0,old_rows=0;
        for(std::size_t j=0;j<built.size();++j)if(built[j]){
            rows+=built[j]->rows.size();old_rows+=primary_tree(scored[j].second.first).rows.size();
            trees.emplace(scored[j].second,std::move(built[j]));
        }
        std::cout<<"Joined route pairs "<<trees.size()<<" retained "<<rows<<" of "<<old_rows
                 <<" exceptional rows; sampled "<<eligible<<" windows"<<std::endl;
    }
};

inline void joined_classes(const Solver& solver,Language& language,int cap,State upper,State limit,
                           int samples,int keys,int threads){
    Tails tails(solver,cap,upper);JoinCatalog catalog(solver,tails,cap);
    catalog.build(language,upper,limit,samples,keys,threads);
    if(catalog.trees.empty())return;
    FastBits active(language,threads);const auto& pr=language.prefix;
    std::vector<InspectionCount> counts(threads);
    for(std::size_t start=0;start<pr.masks.size();start+=128){
        auto end=std::min(pr.masks.size(),start+128);
        std::vector<std::vector<Eight>> found(threads);
        worker_chunks(end-start,threads,1,[&](int th,std::size_t lo,std::size_t hi){
            for(auto h=start+lo;h<start+hi;++h)for(int r=0;r<seven_orders;++r){
                int id=int(h)*seven_orders+r;unsigned opts=language.bad[id];if(!opts)continue;
                auto prefix=pr.entries(id);Eight fixed;std::copy_n(prefix.begin(),7,fixed.begin());
                while(opts){
                    int v=__builtin_ctz(opts);opts&=opts-1;fixed[7]=v;
                    const TailTree* best=nullptr;std::uint64_t tape=0;
                    catalog.routes(fixed,upper,[&](const auto& primary,const auto&,const JoinKey& key){
                        auto it=catalog.trees.find(key);
                        if(it==catalog.trees.end())return;
                        const auto* t=it->second.get();
                        if(!best||t->rows.size()<best->rows.size()){best=t;tape=primary.route.tape;}
                    });
                    if(!best)continue;
                    auto& count=counts[th];++count.attempted;
                    TailInspection inspection(solver,active,*best,count,cap,fixed,pr.masks[h]|(1<<v),tape);
                    if(inspection.run()){++count.proved;found[th].push_back(fixed);}
                }
            }
        });
        for(const auto& group:found)for(const auto& t:group){
            active.remove(t,language);active.remove(Language::reflected(t),language);
        }
        if(start%8192==0)std::cout<<"Processed joined prefix masks "<<end<<std::endl;
    }
    InspectionCount sum;
    for(const auto& c:counts){sum.attempted+=c.attempted;sum.proved+=c.proved;sum.leaves+=c.leaves;sum.individual+=c.individual;}
    std::cout<<"Joined classes "<<sum.attempted<<" proved "<<sum.proved<<" full leaves "<<sum.leaves
             <<" physical tests "<<sum.individual<<std::endl;
}
}
