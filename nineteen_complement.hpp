// Enumerate possible exceptions to the proved seven-window implications.
// Each recursive step extends the known interval at exactly one of its ends.
inline unsigned rotate_bits(unsigned bits,int shift){
    return ((bits<<shift)|(bits>>(n-shift)))&all;
}
struct RestCount {
    std::uint64_t roots=0,nodes=0,orbits=0,represented=0,missing=0;
    std::vector<Circle> examples;
    void add(const RestCount& q){
        roots+=q.roots;nodes+=q.nodes;orbits+=q.orbits;represented+=q.represented;missing+=q.missing;
        for(auto& p:q.examples)if(examples.size()<20000)examples.push_back(p);
    }
};
struct RestSearch {
    using Domains=std::array<unsigned,n>;
    const Patterns& pat;
    const Solver& solver;
    std::array<std::vector<unsigned>,k> holes;
    std::array<unsigned,n> window{};
    std::array<std::array<Domains,n>,n> pairs{};
    std::vector<unsigned> negated=std::vector<unsigned>(all+1);
    std::set<Circle> literal;
    explicit RestSearch(const Patterns& a,const Solver& s):pat(a),solver(s){
        for(int mask=1;mask<=all;mask++){
            int d=__builtin_ctz(unsigned(mask));negated[mask]=negated[mask&(mask-1)]|(1u<<negate(d));
        }
        for(int s0=0;s0<n;s0++)window[s0]=rotate_bits((1u<<k)-1,s0);
        for(int a0=0;a0<=n/2;a0++)for(int second=0;second<n;second++)
            for(int left=0;left<n;left++)for(int right=0;right<n;right++){
                if(std::min(left,negate(left))<a0 || std::min(right,negate(right))<a0)continue;
                if(left==a0 && right<second)continue;
                if(negate(right)==a0 && negate(left)<second)continue;
                pairs[a0][second][left]|=1u<<right;
            }
        // Keep the two end holes as the original table and its reflection.
        // For an internal hole index the six displacements in natural order.
        for(int j=1;j<=3;j++)holes[j].resize(base6);
        for(int v=0;v<base6;v++)if(pat.bad[v]){
            std::array<int,4> stripped{};
            static constexpr int factor[]{base5,130321,6859,361,19,1};
            for(int z=1;z<=3;z++)stripped[z]=(v/(factor[z]*n))*factor[z]+v%factor[z];
            unsigned bits=pat.bad[v];
            while(bits){int d=__builtin_ctz(bits);bits&=bits-1;
                for(int z=1;z<=3;z++)holes[z][stripped[z]*n+d]|=1u<<((v/factor[z])%n);
            }
        }
    }
    void load(const std::string& path){
        std::ifstream f(path);if(!f)throw std::runtime_error("Cannot read literal words");
        int length;
        while(f>>length){
            if(length<0||length>solver.db.budget)throw std::logic_error("Bad literal length");
            Circle p;unsigned used=0;
            for(auto& x:p){int v;if(!(f>>v)||v<0||v>=n||(used&(1u<<v)))throw std::logic_error("Bad literal input");x=v;used|=1u<<v;}
            auto q=p;for(int j=0;j<length;j++){
                int g;if(!(f>>g)||!g||std::abs(g)>n)throw std::logic_error("Bad literal move");turn(q,g);
            }
            for(int j=0;j<n;j++)if(q[j]!=j)throw std::logic_error("Bad literal endpoint");
            literal.insert(p);
        }
        if(!f.eof())throw std::logic_error("Bad literal file");
    }
    unsigned hole_choices(const Circle& inv,int s,int at)const{
        // For hole 0, 4 or 5 reflect to hole 6, 2 or 1.
        bool reflect=at==0 || at==4 || at==5;
        int hole=reflect?k-1-at:at,z=0;
        for(int j=0;j<k;j++)if(j!=hole){
            int place=mod(s+(reflect?k-1-j:j));
            int d=relative(inv[place],place);z=z*n+(reflect?negate(d):d);
        }
        unsigned a=hole==k-1?pat.bad[z]:holes[hole][z];
        return rotate_bits(reflect?negated[a]:a,mod(s+at));
    }
    bool full_window(const Circle& q,int s)const{
        int z=0;for(int j=0;j<k;j++){int i=mod(s+j);z=n*z+relative(q[i],i);}
        return pat.pending(z);
    }
    static int orbit(const Circle& p,const Circle& inv){
        int stabilizer=0;
        for(const Circle* q:{&p,&inv})for(int sign:{1,-1})for(int s=0;s<n;s++){
            int j=s,i=0;for(;i<n;i++){
                int other=sign==1?relative((*q)[j],j):relative(j,(*q)[j]);
                int own=relative(p[i],i);if(other<own)return 0;if(other>own)break;j=mod(j+sign);
            }
            stabilizer+=i==n;
        }
        return 4*n/stabilizer;
    }
    using Change=std::pair<int,unsigned>;
    bool inverse_window(Circle& inv,int s,unsigned unused,unsigned vacant,Domains& dom,
                        std::array<Change,k>* undo,int& changes)const{
        unsigned miss=window[s]&unused;
        if(!miss)return full_window(inv,s);
        if(miss&(miss-1))return true;
        int v=__builtin_ctz(miss);
        if(undo)(*undo)[changes++]={v,dom[v]};
        dom[v]&=hole_choices(inv,s,relative(v,s));return (dom[v]&vacant)!=0;
    }
    void walk(Circle& p,Circle& inv,Domains& dom,const Domains& pair,int right,int left,
              int rv,int lv,unsigned unused,unsigned vacant,RestCount& out)const{
        ++out.nodes;
        if(!unused){
            if(pat.covered(p))return;
            int mult=orbit(p,inv);if(!mult)return;
            ++out.orbits;out.represented+=mult;
            if(solver.solve(p,solver.db.budget).seam<0 && !literal.count(p)){
                ++out.missing;if(out.examples.size()<20000)out.examples.push_back(p);
            }
            return;
        }
        unsigned f=rotate_bits(pat.bad[rv]&pair[rv%n],right)&unused;
        unsigned b=rotate_bits(negated[pat.bad[lv]&pair[lv%n]],left)&unused;
        if(!f||!b)return;
        bool backwards=__builtin_popcount(b)<__builtin_popcount(f);
        unsigned choices=backwards?b:f;int i=backwards?left:right;
        auto future=vacant^(1u<<i);
        while(choices){
            int v=__builtin_ctz(choices);choices&=choices-1;if(!(dom[v]&(1u<<i)))continue;
            int prev=mod(v-1),next=mod(v+1),e=relative(i,v);
            if(!(unused&(1u<<prev)) && !(pair[relative(inv[prev],prev)]&(1u<<e)))continue;
            if(!(unused&(1u<<next)) && !(pair[e]&(1u<<relative(inv[next],next))))continue;
            p[i]=v;inv[v]=i;auto rem=unused^(1u<<v);
            std::array<Change,k> undo;int changes=0;bool keep=true;
            for(int j=0;j<k && keep;j++)keep=inverse_window(inv,mod(v-j),rem,future,dom,&undo,changes);
            if(keep){
                if(backwards)walk(p,inv,dom,pair,right,mod(left-1),rv,append_key(lv,e),rem,future,out);
                else walk(p,inv,dom,pair,mod(right+1),left,append_key(rv,negate(e)),lv,rem,future,out);
            }
            while(changes){auto [v0,old]=undo[--changes];dom[v0]=old;}
        }
    }
    void root(int prefix,int last,RestCount& out)const{
        Circle p{},inv{};Seven ds;ds[k-1]=last;int v=prefix;
        for(int j=k-2;j>=0;j--){ds[j]=v%n;v/=n;}
        if(ds[0]>n/2)return;
        const auto& pair=pairs[ds[0]][ds[1]];
        unsigned used=0;for(int j=0;j<k;j++){
            if(j && !(pair[ds[j-1]]&(1u<<ds[j])))return;
            int x=mod(j+ds[j]);p[j]=x;inv[x]=j;used|=1u<<x;
        }
        auto vacant=unsigned(all)^((1u<<k)-1),unused=unsigned(all)^used;Domains dom{};
        auto min=ds[0];unsigned gap=0;for(int d=0;d<n;d++)if(std::min(d,negate(d))>=min)gap|=1u<<d;
        for(int j=0;j<n;j++){
            dom[j]=rotate_bits(gap,j);int next=mod(j+1);
            if(!(unused&(1u<<j)) && !(unused&(1u<<next))
                && !(pair[relative(inv[j],j)]&(1u<<relative(inv[next],next))))return;
        }
        int changes=0;
        for(int j=0;j<n;j++)if(!inverse_window(inv,j,unused,vacant,dom,nullptr,changes))return;
        ++out.roots;
        walk(p,inv,dom,pair,k,n-1,append_key(prefix,last),reverse_key(prefix,k-1),unused,vacant,out);
    }
    RestCount check(int threads){
        std::atomic<int> cursor{0};std::vector<RestCount> local(threads);std::vector<std::thread> jobs;
        for(int h=0;h<threads;h++)jobs.emplace_back([&,h]{
            for(;;){int lo=cursor.fetch_add(256);if(lo>=base6)break;
                for(int v=lo;v<std::min(lo+256,base6);v++){
                    auto bits=pat.bad[v];while(bits){int d=__builtin_ctz(bits);bits&=bits-1;root(v,d,local[h]);}
                }
            }
        });
        for(auto& j:jobs)j.join();RestCount out;for(auto& w:local)out.add(w);return out;
    }
};

inline void crosscheck_small_language(const Geometry& g,const Solver& solver,int threads){
    // Generate a closed test family, including every cyclic adjacent matching
    // on nineteen sites. A plain forward traversal supplies independent totals.
    Patterns pat(g,solver.db);
    auto record=[&](const Circle& p){
        Circle inv=inverse(p);
        for(const Circle* q:std::initializer_list<const Circle*>{&p,&inv})for(int s=0;s<n;s++){
            Seven t;for(int j=0;j<k;j++)t[j]=relative((*q)[mod(s+j)],s);
            int code=displacement_key(t),mirror=reverse_key(code,k);
            for(int z:{code,mirror})pat.bad[z/n]|=1u<<(z%n);
        }
    };
    Circle p;for(int i=0;i<n;i++)p[i]=mod(i+7);
    for(int mask=0;mask<=all;mask++)if(!(unsigned(mask)&rotate_bits(mask,1))){
        auto q=p;for(int j=0;j<n;j++)if(mask&(1<<j))std::swap(q[j],q[mod(j+1)]);
        record(q);
    }
    std::mt19937 rng(113937);
    for(int round=0;round<25;round++){std::shuffle(p.begin(),p.end(),rng);record(p);}
    std::iota(p.begin(),p.end(),0);record(p);
    auto before=pat.count();pat.check_reflection();pat.core();IntersectionTables().close(pat,threads);
    if(pat.count()!=before)throw std::logic_error("A witnessed test edge was pruned");
    std::uint64_t represented=0,orbits=0;std::set<Circle> canonical;
    auto brute=[&](auto&& self,int i,int vertex,unsigned unused)->void{
        if(i==n){
            Circle inv=inverse(p);if(pat.covered(p)||pat.covered(inv))return;
            ++represented;Circle minimum=p;
            for(const Circle* q:{&p,&inv})for(int sign:{-1,1})for(int s=0;s<n;s++){
                Circle a;for(int h=0;h<n;h++){
                    int j=mod(s+sign*h);a[h]=mod(h+sign*relative((*q)[j],j));
                }
                minimum=std::min(minimum,a);
            }
            canonical.insert(minimum);return;
        }
        auto bits=rotate_bits(pat.bad[vertex],i)&unused;
        while(bits){int v=__builtin_ctz(bits);bits&=bits-1;p[i]=v;
            self(self,i+1,append_key(vertex,relative(v,i)),unused^(1u<<v));
        }
    };
    for(int v=0;v<base6;v++)if(pat.bad[v]){
        int z=v;unsigned used=0;
        for(int j=k-2;j>=0;j--){int label=mod(j+z%n);z/=n;p[j]=label;used|=1u<<label;}
        brute(brute,k-1,v,all^used);
    }
    orbits=canonical.size();auto result=RestSearch(pat,solver).check(threads);
    if(result.represented!=represented || result.orbits!=orbits)throw std::logic_error("Independent enumerations disagree");
    std::cout<<"Reference language "<<before<<" patterns "<<represented<<" permutations "<<orbits<<" orbits"<<std::endl;
}
