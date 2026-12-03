// A primary route leaves a finite list of twelve-site exceptions. Decode only
// those exceptions and use previously certified cyclic windows as premises.
#pragma once
namespace twenty {
constexpr int pow6=64000000;
struct FastBits {
    const Prefixes& prefix;
    std::vector<int> base=std::vector<int>(pow6,-1);
    std::vector<unsigned> data=std::vector<unsigned>(27907200u*20,0);
    // Prepared only for the early inverse-window test. A bit in seven_starts[A]
    // marks a run of seven consecutive assigned inverse rows in A.
    std::vector<unsigned> seven_starts, reflected_bits;
    std::array<unsigned,m> vacant_after{};

    void enable_inverse_prefixes(){
        seven_starts.resize(all+1);
        reflected_bits.resize(all+1);
        for(unsigned assigned=1;assigned<=all;++assigned){
            unsigned starts=assigned;
            for(int j=1;j<7;++j)starts&=rotate_bits(assigned,n-j);
            seven_starts[assigned]=starts;
            int first=__builtin_ctz(assigned);
            reflected_bits[assigned]=reflected_bits[assigned&(assigned-1)] | (1u<<neg(first));
        }
        unsigned vacant=all^((1u<<k)-1);
        for(int step=0;step<m;++step){
            vacant&=~(1u<<(k+PacketTailTree<m>::site(step)));
            vacant_after[step]=vacant;
        }
    }

    static int code(const Seven& t){
        int u=0;for(int j=0;j<7;++j)u=n*u+relative(t[j],j);return u;
    }
    explicit FastBits(const Language& lang,int threads):prefix(lang.prefix){
        std::vector<int> masks;for(int h=0;h<=all;++h)if(__builtin_popcount(unsigned(h))==6)masks.push_back(h);
        worker_chunks(masks.size(),threads,32,[&](int,std::size_t lo,std::size_t hi){
            for(std::size_t h=lo;h<hi;++h){
                std::array<int,6> p;int j=0;for(int v=0;v<n;++v)if(masks[h]&(1<<v))p[j++]=v;
                int r=0;do{int u=0;for(int i=0;i<6;++i)u=n*u+relative(p[i],i);
                    base[u]=20*(720*int(h)+r++);}while(std::next_permutation(p.begin(),p.end()));
            }
        });
        worker_chunks(nodes,threads,8192,[&](int,std::size_t lo,std::size_t hi){
            for(auto i=lo;i<hi;++i)if(lang.bad[i]){
                int c=code(prefix.entries(int(i)));data[base[c/n]+c%n]=rotate_bits(lang.bad[i],n-7);
            }
        });
    }
    unsigned get(int code)const{int b=base[code/n];return b<0?0:data[b+code%n];}
    static int append(int code,int d){return (code%pow6)*n+d;}
    static std::pair<int,int> edge(const Eight& t){
        int c=0;for(int j=0;j<7;++j)c=n*c+relative(t[j],j);return {c,relative(t[7],7)};
    }
    bool pending(const Eight& t)const{auto [c,d]=edge(t);return get(c)&(1u<<d);}
    void remove(const Eight& t,Language& lang){
        auto [c,d]=edge(t);data[base[c/n]+c%n]&=~(1u<<d);
        Seven s;std::copy_n(t.begin(),7,s.begin());lang.bad[prefix.index(s)]&=~(1u<<t[7]);
    }
    bool covered(const Circle& p)const{
        int c=0;for(int j=0;j<7;++j)c=n*c+relative(p[j],j);
        for(int j=0;j<n;++j){int s=mod(7+j),d=relative(p[s],s);if(!(get(c)&(1u<<d)))return true;c=append(c,d);}
        return false;
    }
};
using TailTree=PacketTailTree<m>;
struct Tails {
    std::array<std::array<State,64>,7> exceptions{};
    struct Both {TailTree direct,inverse;};
    std::array<std::array<std::unique_ptr<Both>,64>,7> trees;
    Tails(const Solver& solver,int cap,State upper){
        for(int b=0;b<=6;++b){
            const auto& ds=solver.child[b];std::array<State,64> hist{};
            for(State i=0;i<solver.graph.total;++i){
                int depth=ds[i];if(depth>radii[b])throw std::logic_error("Bad child distance");++hist[depth];
            }
            if(hist[0]!=1||!hist[radii[b]])throw std::logic_error("Incorrect child radius");
            int min_depth=64;
            for(int g=0;g<64;++g){
                State count=0;
                for(int j=0;j<=radii[b];++j)if(j+g>cap && (j+g-cap)%2==1)count+=hist[j];
                exceptions[b][g]=count;
                if(count && count<=upper){
                    trees[b][g]=std::make_unique<Both>();min_depth=std::min(min_depth,cap-g+1);
                }
            }
            for(State i=0;i<solver.graph.total&&min_depth<64;++i){
                int depth=ds[i];if(depth<min_depth)continue;
                Order p=solver.graph.decode(i),inv(m);for(int j=0;j<m;++j)inv[p[j]]=j;
                for(int g=0;g<64;++g)if(trees[b][g]&&depth+g>cap&&(depth+g-cap)%2==1){
                    trees[b][g]->direct.add(p);trees[b][g]->inverse.add(inv);
                }
            }
            for(int g=0;g<64;++g)if(trees[b][g]){
                auto& t=*trees[b][g];t.direct.finish();t.inverse.finish();
                if(t.direct.rows.size()!=exceptions[b][g]||t.inverse.rows.size()!=exceptions[b][g])
                    throw std::logic_error("Incorrect exceptional child count");
            }
        }
    }
};
struct InspectionCount {std::uint64_t attempted=0,proved=0,nodes=0,leaves=0,individual=0;};
struct TailInspection {
    const Solver& solver;const FastBits& active;const TailTree& tree;InspectionCount& counts;
    int cap;
    unsigned initial_mask;
    std::array<int,2*n> inverse_digits{};
    Circle p{},inv{};
    std::array<Byte,m> remaining{};
    SecondaryRoute secondary;
    TailInspection(const Solver& s,const FastBits& a,const TailTree& t,InspectionCount& count,int budget,
                   const Eight& fixed,int mask,std::uint64_t tape):
        solver(s),active(a),tree(t),counts(count),cap(budget),initial_mask(mask){
        for(int j=0;j<k;++j){
            int v=fixed[j];p[j]=v;inv[v]=j;
            inverse_digits[v+n]=inverse_digits[v]=relative(j,v);
        }
        int j=0;for(int i=0;i<n;++i)if(!(mask&(1<<i))){remaining[(tape>>(4*j))&15]=i;++j;}
    }
    bool assign(int rank,int depth,int& right,int& left,unsigned& known){
        int pos=k+TailTree::site(depth),v=remaining[rank],delta=relative(v,pos);
        int& code=(depth&1)?left:right;int digit=(depth&1)?neg(delta):delta;
        if(!(active.get(code)&(1u<<digit)))return false;
        p[pos]=v;inv[v]=pos;code=FastBits::append(code,digit);
        if(active.seven_starts.empty())return true;
        inverse_digits[v+n]=inverse_digits[v]=neg(delta);
        unsigned before=known;
        known|=1u<<v;
        unsigned new_starts=active.seven_starts[known]&~active.seven_starts[before];
        unsigned vacant=active.vacant_after[depth];
        while(new_starts){
            int start=__builtin_ctz(new_starts);
            new_starts&=new_starts-1;
            int forward=0,reverse=0;
            for(int j=0;j<7;++j){
                forward=forward*n+inverse_digits[start+j];
                reverse=reverse*n+neg(inverse_digits[start+6-j]);
            }
            int next=mod(start+7),prev=mod(start-1);
            unsigned next_domain=(known&(1u<<next)) ? 1u<<inv[next] : vacant;
            if(!(rotate_bits(active.get(forward),next)&next_domain))return false;
            unsigned prev_domain=(known&(1u<<prev)) ? 1u<<inv[prev] : vacant;
            if(!(rotate_bits(active.reflected_bits[active.get(reverse)],prev)&prev_domain))return false;
        }
        return true;
    }
    template<bool dual>bool visit(int node,int depth,int right,int left,int prefix,int used,unsigned known){
        ++counts.nodes;const auto& v=tree.nodes[node];
        if(v.children<0){
            for(int j=v.first;j<v.last;++j){
                auto row=tree.rows[j];int d=depth,r=right,l=left,key=prefix,seen=used;unsigned kset=known;
                for(;d<m;++d){
                    int v=TailTree::digit(row,d);
                    if(!assign(v,d,r,l,kset))break;
                    if constexpr(dual){if(!secondary.advance(v,d,key,seen))break;}
                }
                if(d<m)continue;
                ++counts.leaves;if(active.covered(p)||active.covered(inv))continue;
                ++counts.individual;if(solver.solve(p,cap).seam<0)return false;
            }
            return true;
        }
        int child=v.children;unsigned choices=v.mask;
        while(choices){
            int letter=__builtin_ctz(choices);choices&=choices-1;int r=right,l=left,key=prefix,seen=used;unsigned kset=known;
            if(assign(letter,depth,r,l,kset)){
                bool pending=true;
                if constexpr(dual)pending=secondary.advance(letter,depth,key,seen);
                if(pending&&!visit<dual>(child,depth+1,r,l,key,seen,kset))return false;
            }
            ++child;
        }
        return true;
    }
    bool run(){
        int r=0,l=0;for(int j=1;j<k;++j)r=n*r+relative(p[j],j);
        for(int j=k-2;j>=0;--j)l=n*l+relative(j,p[j]);
        return secondary.bounds?visit<true>(0,0,r,l,0,0,initial_mask):visit<false>(0,0,r,l,0,0,initial_mask);
    }
};
struct ClassStage {
    const Solver& solver;Language& language;FastBits fast;Tails tails;int cap;
    std::array<int,full_orders> sig;
    ClassStage(const Solver& s,Language& lang,int bound,State upper,int threads):
        solver(s),language(lang),fast(lang,threads),tails(s,bound,upper),cap(bound){
        for(int r=0;r<full_orders;++r)sig[r]=signature(s.geom,s.exact.permutations[r]);
    }
    void run(State upper,int threads,bool allow_ordered,const ConditionalRoutes* bounds){
        std::vector<InspectionCount> counts(threads);
        std::unique_ptr<ExactRoute> rapid;
        if(allow_ordered)rapid=std::make_unique<ExactRoute>(solver);
        const auto& pr=language.prefix;
        // Conclusions become visible only after their batch has finished.
        for(std::size_t begin=0;begin<pr.masks.size();begin+=128){
            auto end=std::min(pr.masks.size(),begin+128);
            std::vector<std::vector<std::size_t>> proved(threads);
            worker_chunks(end-begin,threads,1,[&](int th,std::size_t lo,std::size_t hi){
                auto& cnt=counts[th];
                for(std::size_t h=begin+lo;h<begin+hi;++h){
                    int mask=pr.masks[h];const unsigned* row=language.bad.data()+h*seven_orders;
                    for(int v=0;v<n;++v)if(!(mask&(1<<v))){
                        int mask8=mask|(1<<v),h8=solver.geom.mask_id[mask8];
                        auto reflected_slots=bounds?mirror_slots(solver,mask8):0;
                        const auto& extend=pr.insert_rank[__builtin_popcount(unsigned(mask&((1<<v)-1)))];
                        for(int r=0;r<seven_orders;++r)if(row[r]&(1u<<v)){
                            int r8=extend[r],tag=sig[r8],id=h8*orders+tag/16;
                            auto full=std::size_t(h8)*full_orders+r8;
                            State best=upper+1;int which=-1;bool exact=false;
                            for(int b=0;b<=6;++b){
                                State e=tails.exceptions[b][solver.route_cost(id,tag%16,b)];
                                if(e<best){best=e;which=b;}
                            }
                            if(allow_ordered && best>upper){
                                for(int b=0;b<=6;++b){
                                    State e=tails.exceptions[b][solver.ordered[b][full]];
                                    if(e<best){best=e;which=b;exact=true;}
                                }
                            }
                            if(which<0)continue;
                            ++cnt.attempted;
                            if(!best){proved[th].push_back(full);++cnt.proved;continue;}
                            auto t=solver.exact.positions(full);
                            auto route=exact?rapid->get(full,which):solver.lookup(id,tag%16,which);
                            const auto& both=*tails.trees[which][route.g];
                            const auto& tree=Solver::inverse_child(route.d)?both.inverse:both.direct;
                            TailInspection inspect(solver,fast,tree,cnt,cap,t,mask8,route.tape);
                            if(bounds){
                                int other=-1,oid=id,oflip=tag%16;bool mirror=false;
                                State fewest=solver.graph.total;
                                for(int b=0;b<=6;++b)if(b!=which||exact){
                                    State e=tails.exceptions[b][solver.route_cost(id,tag%16,b)];
                                    if(e<fewest){fewest=e;other=b;}
                                }
                                auto [mid,mflip]=solver.geom.identify(Language::reflected(t));
                                for(int b=0;b<=6;++b){
                                    State e=tails.exceptions[b][solver.route_cost(mid,mflip,b)];
                                    if(e<fewest){fewest=e;other=b;oid=mid;oflip=mflip;mirror=true;}
                                }
                                if(other>=0)inspect.secondary.set(*bounds,route.tape,solver.lookup(oid,oflip,other),
                                                                  cap,mirror?reflected_slots:0);
                            }
                            if(inspect.run()){
                                proved[th].push_back(full);++cnt.proved;
                            }
                        }
                    }
                }
            });
            for(const auto& batch:proved)for(auto full:batch){
                auto t=solver.exact.positions(full);fast.remove(t,language);fast.remove(Language::reflected(t),language);
            }
            if(begin%8192==0)std::cout<<"Processed prefix masks "<<end<<std::endl;
        }
        InspectionCount allcounts;
        for(auto c:counts){allcounts.attempted+=c.attempted;allcounts.proved+=c.proved;allcounts.nodes+=c.nodes;
            allcounts.leaves+=c.leaves;allcounts.individual+=c.individual;}
        std::cout<<"Tail budget "<<upper<<" attempted "<<allcounts.attempted<<" passed "<<allcounts.proved
                 <<" trie nodes "<<allcounts.nodes<<" full leaves "<<allcounts.leaves
                 <<" physical tests "<<allcounts.individual<<std::endl;
    }
};
}
