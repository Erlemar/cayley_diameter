// Included in the verifier after the file-backed distance tables.
constexpr int base5=2476099, base6=47045881;
static_assert(base5==n*n*n*n*n && base6==base5*n);
inline int displacement_key(const Seven& t){
    int code=0;for(int j=0;j<k;j++)code=n*code+relative(t[j],j);return code;
}
inline int negate(int d){return d ? n-d : 0;}
inline int reverse_key(int v,int length){
    int u=0;for(int j=0;j<length;j++){u=u*n+negate(v%n);v/=n;}return u;
}
inline int append_key(int key,int d){return (key%base5)*n+d;}
inline bool use_inverse(int b,std::uint64_t tape){return b==6||!(tape>>48);}
struct Witness {int seam=-1,b=0,first=0;bool inv=false;};
struct Solver {
    const Geometry& geom;
    const Statistics& db;
    std::vector<std::array<Byte,n>> ordinary_slot;
    std::array<std::array<int,64>,6> rank_add{};
    Solver(const Geometry& g,const Statistics& p):geom(g),db(p),ordinary_slot(g.masks.size()){
        for(std::size_t h=0;h<g.masks.size();h++){
            int j=0;for(int v=0;v<n;v++)ordinary_slot[h][v]=g.masks[h]&(1<<v)?255:j++;
        }
        for(int v=0;v<6;v++)for(int mask=0;mask<64;mask++)
            rank_add[v][mask]=Geometry::fac[__builtin_popcount(unsigned(mask))]*__builtin_popcount(unsigned(mask&((1<<v)-1)));
    }
    State child_index(const Circle& p,int seam,int id,std::uint64_t tape)const{
        const auto& slots=ordinary_slot[id/orders];int low=0,high=0,mask=0,lo=0,hi=0;
        for(int j=m-1;j>=0;--j){
            int v=(tape>>(4*slots[relative(p[mod(seam+k+j)],seam)]))&15;
            if(v<6){lo+=rank_add[v][low];low|=1<<v;mask|=1<<j;}
            else{v-=6;hi+=rank_add[v][high];high|=1<<v;}
        }
        return State(db.graph.mask_index[mask])*db.graph.chunk+lo*720+hi;
    }
    bool fits(const Circle& p,int seam,int id,int b,int cap)const{
        int g=db.costs[b][id];if(g+maxima[b]<=cap)return true;
        auto tape=db.tapes[b][id];State s=child_index(p,seam,id,tape);
        return g+db.distances[b][use_inverse(b,tape)?db.graph.inverse(s):s]<=cap;
    }
    bool direct(const Circle& p,int cap,Witness& w)const{
        std::array<int,n> ids;
        for(int j=0;j<n;++j){
            int s=(7*j+8)%n,id=geom.window(p,s);ids[s]=id;
            int b=db.best[id];if(fits(p,s,id,b,cap)){w.seam=s;w.b=b;return true;}
        }
        for(int s=0;s<n;s++)for(int b=0;b<=6;b++)
            if(b!=db.best[ids[s]] && fits(p,s,ids[s],b,cap)){w.seam=s;w.b=b;return true;}
        return false;
    }
    Witness solve(const Circle& p,int cap)const{
        Witness w;const auto inv=inverse(p);
        for(bool reverse:{false,true}){w.inv=reverse;if(direct(reverse?inv:p,cap,w))return w;}
        for(bool reverse:{false,true})for(int i=0;i<n;i++)for(int sign:{1,-1}){
            w.inv=reverse;w.first=sign*(i+1);auto q=reverse?inv:p;turn(q,w.first);
            if(direct(q,cap-1,w))return w;
        }
        return w;
    }
    Order word(const Circle& original,const Witness& w,const Seeds& seeds,
               const std::array<Mapping<std::int8_t>,7>& backs)const{
        Circle p=w.inv?inverse(original):original;
        if(w.first)turn(p,w.first);
        int b=w.b,id=geom.window(p,w.seam);
        auto tape=db.tapes[b][id];int d=(tape>>48)?-b:b;
        const auto& slots=ordinary_slot[id/orders];
        Order sigma(m);
        for(int j=0;j<m;j++)sigma[j]=(tape>>(4*slots[relative(p[mod(w.seam+k+j)],w.seam)]))&15;
        auto child=child_index(p,w.seam,id,tape);
        if(child!=db.graph.encode(sigma))throw std::logic_error("Residual rank mismatch");
        int predicted=int(w.first!=0)+db.costs[b][id]+db.distances[b][use_inverse(b,tape)?db.graph.inverse(child):child];
        auto [front,back]=db.graph.recover(sigma,[&](State s){return db.distances[b][use_inverse(b,tape)?s:db.graph.inverse(s)];});
        Seven t=geom.positions(id);Order gather;
        while(int g=backs[b][id]){
            gather.push_back(g);
            for(auto& v:t)v=moved(v,g);id=geom.index(t);
        }
        Seven r;
        for(int j=0;j<k;j++){
            auto it=std::find(t.begin(),t.end(),mod(d+j));if(it==t.end())throw std::logic_error("Transfer ordering");
            r[j]=it-t.begin();
        }
        Order path;
        if(w.first)path.push_back(w.first);
        for(int g:front)path.push_back(translate(g,w.seam+k));
        int current=0;
        for(const auto& f:seeds.recipe(d,Geometry::order_rank(r))){
            auto a=action(f.signed_step,f.order,f.pad);Order inv(m);
            for(int i=0;i<m;i++)inv[a[i]]=i;
            auto [start,end]=db.graph.recover(inv,[&](State s){return db.distances[0][s];});
            start.insert(start.end(),end.begin(),end.end());
            if(int(start.size())!=f.cost)throw std::logic_error("Transfer replay cost");
            for(int g:start)path.push_back(translate(g,w.seam+current+std::min(0,f.signed_step)-f.pad));
            current+=f.signed_step;
        }
        if(current!=d)throw std::logic_error("Net packet shift");
        for(int g:back)path.push_back(translate(g,w.seam+d+k));
        for(auto it=gather.rbegin();it!=gather.rend();++it)path.push_back(translate(-*it,w.seam));
        if(w.inv){std::reverse(path.begin(),path.end());for(int& g:path)g=-g;}
        auto end=original;for(int g:path)turn(end,g);
        for(int j=0;j<n;j++)if(end[j]!=j)throw std::logic_error("Full physical replay failed");
        if(int(path.size())!=predicted)throw std::logic_error("Actual and predicted lengths differ");
        return path;
    }
};

struct Patterns {
    const Geometry& geom;
    const Statistics& db;
    // Displacement words conjugate identically under any rotation. A set bit
    // denotes an edge that still needs a certificate.
    std::vector<std::uint32_t> bad=std::vector<std::uint32_t>(base6);
    std::map<State,std::vector<int>> stages;
    Patterns(const Geometry& g,const Statistics& p):geom(g),db(p){}
    explicit Patterns(const Geometry& g,const Statistics& p,State upper,State prior=0,
                      const std::string& file="",bool assume=false):geom(g),db(p){
        if(!file.empty()){
            Mapping<std::uint32_t> saved;saved.open(file,base6);std::copy_n(saved.v,base6,bad.begin());
        }
        for(int h=0;h<int(g.masks.size());h++){
            int mirrored=0;for(int v:g.sites[h])mirrored|=1<<mod(k-1-v);
            bool lesser=h<g.mask_id[mirrored],tied=h==g.mask_id[mirrored];
            for(int r=0;r<orders;r++){
                int id=h*orders+r,b=p.best[id];State e=p.exceptions(b,p.costs[b][id]);
                if(!e || (!file.empty() && e<=prior) || (assume&&e<=upper))continue;
                auto t=g.positions(id);int code=displacement_key(t);
                if(file.empty())bad[code/n]|=std::uint32_t(1)<<(code%n);
                if(assume || e>upper)continue;
                if(lesser || (tied && code<=reverse_key(code,k)))stages[e].push_back(id);
            }
        }
    }
    bool pending(int code)const{return bad[code/n]&(1u<<(code%n));}
    void check_reflection()const{
        std::array<int,6859> rev3{};
        for(int j=0;j<6859;j++)rev3[j]=reverse_key(j,3);
        for(int v=0;v<base6;v++)if(bad[v]){
            int rv=rev3[v%6859]*6859+rev3[v/6859];
            auto bits=bad[v];while(bits){
                int a=__builtin_ctz(bits);bits&=bits-1;
                if(!pending(negate(a)*base6+rv))throw std::logic_error("Unpaired reflected pattern");
            }
        }
    }
    void remove(int code){bad[code/n]&=~(1u<<(code%n));}
    std::uint64_t count()const{
        std::uint64_t total=0;for(auto a:bad)total+=__builtin_popcount(a);return total;
    }
    std::uint64_t pending_below(State limit)const{
        std::uint64_t count=0;
        for(int v=0;v<base6;v++)if(bad[v]){
            Seven t;int z=v;
            for(int i=k-2;i>=0;i--){t[i]=mod(i+z%n);z/=n;}
            unsigned bits=bad[v];while(bits){int d=__builtin_ctz(bits);bits&=bits-1;
                t[k-1]=mod(k-1+d);int id=geom.index(t),b=db.best[id];
                if(db.exceptions(b,db.costs[b][id])<=limit)++count;
            }
        }
        return count;
    }
    std::uint64_t core(){
        std::vector<int> stack;
        std::array<int,6859> rev3{};for(int i=0;i<6859;i++)rev3[i]=reverse_key(i,3);
        auto mirror=[&](int v){return rev3[v%6859]*6859+rev3[v/6859];};
        // A physical input avoiding the certified edges is a closed walk.
        // Remove edges ending in a dead end, together with their reflections.
        for(int v=0;v<base6;v++)if(!bad[v] && bad[mirror(v)])stack.push_back(v);
        std::uint64_t removed=0;
        while(!stack.empty()){
            int v=stack.back();stack.pop_back();
            int rev=mirror(v);auto left=bad[rev];if(!left)continue;
            bad[rev]=0;removed+=__builtin_popcount(left);
            int last=v%n,prefix=v/n;
            while(left){int a=__builtin_ctz(left);left&=left-1;
                int p=negate(a)*base5+prefix;
                if(bad[p]&(1u<<last)){
                    bad[p]&=~(1u<<last);++removed;if(!bad[p])stack.push_back(p);
                }
            }
        }
        return removed;
    }
    bool covered(const Circle& p)const{
        std::array<Byte,n+k> d;
        for(int i=0;i<n;i++)d[i]=relative(p[i],i);
        for(int i=0;i<k;i++)d[n+i]=d[i];
        int v=0;for(int j=0;j<k-1;j++)v=n*v+d[j];
        for(int j=0;j<n;j++){
            int next=d[j+k-1];if(!(bad[v]&(1u<<next)))return true;v=append_key(v,next);
        }
        return false;
    }
};
using TailTree=PacketTailTree<m>;
struct StageTails {
    std::array<std::array<std::unique_ptr<TailTree>,2>,7> tree;
    StageTails(const Statistics& db,State e,const std::vector<int>& ids){
        std::array<int,7> minimum{};minimum.fill(100);
        for(int id:ids){int b=db.best[id];minimum[b]=db.budget-db.costs[b][id]+1;}
        for(int b=0;b<=6;b++)if(minimum[b]<64){
            for(auto& t:tree[b])t=std::make_unique<TailTree>();
            for(State i=0;i<db.graph.total;i++)if(db.distances[b][i]>=minimum[b]){
                auto p=db.graph.decode(i);Order inv(m);for(int j=0;j<m;j++)inv[p[j]]=j;
                tree[b][0]->add(p);tree[b][1]->add(inv);
            }
            for(auto& t:tree[b]){if(t->rows.size()!=e)throw std::logic_error("Wrong tail cardinality");t->finish();}
        }
    }
};
struct ClassCount {
    std::uint64_t nodes=0,decoded=0,individual=0,missing=0,skipped=0;
    std::vector<Circle> examples;
    void add(const ClassCount& q){
        nodes+=q.nodes;decoded+=q.decoded;individual+=q.individual;missing+=q.missing;skipped+=q.skipped;
        for(const auto& x:q.examples)if(examples.size()<12)examples.push_back(x);
    }
};
struct ClassTest {
    const Solver& solver;
    const Patterns& patterns;
    const TailTree& tree;
    ClassCount& counts;
    Circle x{};
    Circle delta{};
    std::array<Byte,2*n> inverse_delta{};
    Twelve rem{};
    int id,b,min_depth;
    std::uint64_t tape;
    ClassTest(const Solver& s,const Patterns& p,const TailTree& list,ClassCount& c,int i)
        :solver(s),patterns(p),tree(list),counts(c),id(i),b(s.db.best[i]),
         min_depth(s.db.budget-s.db.costs[b][i]+1),tape(s.db.tapes[b][i]){
        auto t=s.geom.positions(id);std::copy(t.begin(),t.end(),x.begin());int j=0;
        for(int i=0;i<k;i++){
            delta[i]=relative(x[i],i);inverse_delta[x[i]]=inverse_delta[n+x[i]]=negate(delta[i]);
        }
        for(int v=0;v<n;v++)if(!(s.geom.masks[id/orders]&(1<<v))){
            rem[(tape>>(4*j))&15]=v;++j;
        }
    }
    bool inspect(int right){
        ++counts.decoded;
        if(counts.decoded%200003==29){
            State v=solver.child_index(x,0,id,tape);
            if(solver.db.distances[b][use_inverse(b,tape)?solver.db.graph.inverse(v):v]<min_depth)
                throw std::logic_error("Incorrect exceptional child");
        }
        // All windows traversed by either growing end have already passed.
        // The six remaining forward windows start in slots 7 through 12.
        for(int i=k+m/2;i<n;i++){
            int d=delta[i];if(!(patterns.bad[right]&(1u<<d)))return true;right=append_key(right,d);
        }
        int v=0;for(int i=0;i<k-1;i++)v=n*v+inverse_delta[i];
        for(int i=k-1;i<n+k-1;i++){
            int d=inverse_delta[i];if(!(patterns.bad[v]&(1u<<d)))return true;v=append_key(v,d);
        }
        ++counts.individual;if(solver.solve(x,solver.db.budget).seam>=0)return true;
        ++counts.missing;if(counts.examples.size()<12)counts.examples.push_back(x);return false;
    }
    bool assign(int rank,int d,int& right,int& left){
        int pos=k+TailTree::site(d),label=rem[rank],delta=relative(label,pos);
        int& v=(d&1)?left:right;int letter=(d&1)?negate(delta):delta;
        if(!(patterns.bad[v]&(1u<<letter)))return false;
        x[pos]=label;this->delta[pos]=delta;
        inverse_delta[label]=inverse_delta[n+label]=negate(delta);
        v=append_key(v,letter);return true;
    }
    bool visit(int node,int depth,int right,int left){
        ++counts.nodes;const auto& entry=tree.nodes[node];
        if(entry.children<0){
            for(int i=entry.first;i<entry.last;i++){
                auto row=tree.rows[i];int d=depth,r=right,l=left;
                for(;d<m;d++)if(!assign(TailTree::digit(row,d),d,r,l))break;
                if(d==m && !inspect(r))return false;
            }
            return true;
        }
        int child=entry.children;unsigned choices=entry.mask;
        while(choices){int v=__builtin_ctz(choices);choices&=choices-1;int r=right,l=left;
            if(assign(v,depth,r,l) && !visit(child,depth+1,r,l))return false;
            ++child;
        }
        return true;
    }
    bool check(){
        int r=0,l=0;
        for(int j=1;j<k;j++)r=n*r+relative(x[j],j);
        for(int j=k-2;j>=0;j--)l=n*l+relative(j,x[j]);
        return visit(0,0,r,l);
    }
};
inline void class_stage(Patterns& pat,const Solver& solver,State e,const std::vector<int>& ids,int threads){
    StageTails lists(solver.db,e,ids);
    std::vector<int> order=ids;std::mt19937 rng(114139);std::shuffle(order.begin(),order.end(),rng);
    std::vector<Byte> passed(ids.size());std::vector<ClassCount> worker(threads);std::uint64_t dead=0;
    // Each batch reads an immutable set of premises. Only after all its
    // workers join do its conclusions become available to the next batch.
    for(std::size_t start=0;start<ids.size();start+=300000){
        std::size_t end=std::min(start+300000,ids.size());
        std::vector<std::thread> jobs;std::atomic<std::size_t> cursor{start};
        for(int h=0;h<threads;h++)jobs.emplace_back([&,h]{
            for(;;){auto lo=cursor.fetch_add(128);if(lo>=end)break;
                for(auto j=lo;j<std::min(lo+128,end);j++){
                    int i=order[j];auto t=solver.geom.positions(i);
                    if(!pat.pending(displacement_key(t))){++worker[h].skipped;continue;}
                    int b=solver.db.best[i];auto tape=solver.db.tapes[b][i];
                    passed[j]=ClassTest(solver,pat,*lists.tree[b][use_inverse(b,tape)],worker[h],i).check();
                }
            }
        });
        for(auto& job:jobs)job.join();
        for(std::size_t j=start;j<end;j++)if(passed[j]){
            int code=displacement_key(solver.geom.positions(order[j]));pat.remove(code);pat.remove(reverse_key(code,k));
        }
        dead+=pat.core();
    }
    ClassCount total;for(auto& w:worker)total.add(w);
    std::cout<<"Verified tail "<<e<<" representatives "<<ids.size()<<" already covered "<<total.skipped
             <<" trie nodes "<<total.nodes<<" full decodes "<<total.decoded<<" individual "<<total.individual
             <<" failed classes "<<total.missing<<" dead-end edges "<<dead<<std::endl;
    for(const auto& p:total.examples){std::cout<<"Class exception";for(int v:p)std::cout<<' '<<v;std::cout<<'\n';}
}
