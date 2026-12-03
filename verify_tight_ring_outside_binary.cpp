// Check fixed-deficit outside necklaces that survive the universal binary bound.
#define WRAPPED4_SMALL_CYCLES_LIBRARY
#include "verify_tight_ring_small_deficits.cpp"
#define WRAPPED4_TIGHT_BINARY_LIBRARY
#include "verify_tight_ring_binary_returns.cpp"

namespace outside_binary {
using binary_returns::Machine;
constexpr int charge[]={-10,6,22,-25,-9,7};
struct Check {
    const SmallCycles& small;
    const Graph& g;
    std::vector<int> weight;
    std::array<Machine,3> machines;
    struct Step {int state, saving;};
    std::array<std::vector<std::array<Step,3>>,2> blocks;
    std::vector<std::array<int,3>> facets;
    static constexpr int P[3]={10,5,2},Q[3]={11,4,1};
    const std::array<int,3> K;
    Check(const SmallCycles& s,const char* potential,const std::string& dir):small(s),g(s.g),weight(g.vertices.size()),K(s.input.facet_limits){
        std::unordered_map<Key,int> h;
        std::ifstream in(potential);std::string word;int v;
        while(in>>word>>v)require(h.emplace(code(word,11),v).second,"Repeated binary potential");
        require(in.eof() && h.size()==small.input.binary_rows,"Incomplete binary potential");
        for(Id j=0;j<g.vertices.size();++j){
            auto i=h.find(g.vertices[j].word);
            if(i!=h.end()){weight[j]=i->second;h.erase(i);}
        }
        require(h.empty(),"Unrecognized binary potential vertex");
        for(Id u=0;u<g.vertices.size();++u)for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];
            if(v!=none)require(weight[v]-weight[u]>=charge[d],"Failed binary potential");
        }
        for(int i=0;i<3;++i)machines[i]=binary_returns::read_machine(dir+"/binary-auto"+std::to_string(i)+".txt",i==2?2840:1034);
        std::ifstream states(dir+"/binary-auto2.txt");
        std::vector<int> lengths;
        std::string line;
        while(std::getline(states,line))lengths.push_back(line[0]=='-'?0:int(line.find(' ')));
        for(int color=0;color<2;++color){
            blocks[color].resize(lengths.size());
            for(int j=0;j<int(lengths.size());++j)for(int gap=0;gap<=2;++gap){
                int u=j,cost=0;
                for(int i=0;i<=gap;++i){
                    int bit=i?1-color:color;auto& row=machines[2][u];cost+=row.excess[bit];u=row.target[bit];
                }
                int saved=lengths[j]+1+gap-lengths[u]-3*cost;
                require(saved>=0,"An unaffordable binary deletion was used");
                blocks[color][j][gap]={u,saved};
            }
        }
    }
    void load_facets(const std::string& file){
        std::ifstream in(file,std::ios::binary);
        require(bool(in),"Cannot open the three outside potentials");
        std::vector<std::pair<Key,std::array<int,3>>> sparse;
        std::array<unsigned char,14> bytes;
        while(in.read(reinterpret_cast<char*>(bytes.data()),bytes.size())){
            Key key=0;for(int j=7;j>=0;--j)key=key*256+bytes[j];
            std::array<int,3> h;
            for(int j=0;j<3;++j)h[j]=bytes[8+2*j]+256*bytes[9+2*j];
            require(sparse.empty() || sparse.back().first<key,"Unsorted outside potential");
            sparse.emplace_back(key,h);
        }
        require(in.eof() && in.gcount()==0 && sparse.size()==small.input.facet_rows,"Invalid outside potential length");
        facets.resize(g.vertices.size());std::size_t found=0;
        for(Id u=0;u<g.vertices.size();++u){
            Key key=g.vertices[u].word;
            auto it=std::lower_bound(sparse.begin(),sparse.end(),key,[](const auto& row,Key k){return row.first<k;});
            if(it!=sparse.end() && it->first==key){facets[u]=it->second;++found;}
        }
        require(found==sparse.size(),"Unknown outside-potential vertex");
        std::uint64_t edges=0;
        for(Id u=0;u<g.vertices.size();++u)if(g.phase[u]<0)for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];if(v==none || g.phase[v]>=0)continue;
            int s=2*(1+d%3)-3*(1+d/3);
            for(int i=0;i<3;++i)require(facets[v][i]-facets[u][i]>=P[i]+Q[i]*s-K[i]*(1-d%3),"Unverified outside facet");
            ++edges;
        }
        require(edges==small.input.outside_edges,"Wrong outside edge count");
    }
    using Costs=std::array<int,6>;
    std::vector<Costs> tail;
    // An a-letter necklace has eleven forced closing edges following its
    // last digit. Charge the minimum cost of any such outside path ending
    // at the initial vertex, separately for each nonnegative potential.
    void build_tail(){
        require(!facets.empty(),"Closing costs require the outside potentials");
        struct Arc {Id u,v; std::array<std::uint16_t,6> cost;};
        std::vector<Arc> edges;edges.reserve(small.input.outside_edges);
        for(Id u=0;u<g.vertices.size();++u)if(g.phase[u]<0)for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];if(v==none || g.phase[v]>=0)continue;
            int score=2*(1+d%3)-3*(1+d/3),balance=1-d%3;
            Costs c={g.slack(u,d),small.loss(u,v,d),weight[v]-weight[u]-charge[d],0,0,0};
            for(int i=0;i<3;++i)c[i+3]=facets[v][i]-facets[u][i]-P[i]-Q[i]*score+K[i]*balance;
            Arc arc{u,v,{}};
            for(int i=0;i<6;++i){require(c[i]>=0 && c[i]<65000,"Invalid closing charge");arc.cost[i]=c[i];}
            edges.push_back(arc);
        }
        constexpr int inf=1000000;Costs unreachable;unreachable.fill(inf);
        tail.assign(g.vertices.size(),Costs{});std::vector<Costs> next;
        for(int j=0;j<11;++j){
            next.assign(tail.size(),unreachable);
            for(const auto& e:edges)for(int i=0;i<6;++i)
                next[e.v][i]=std::min(next[e.v][i],tail[e.u][i]+e.cost[i]);
            tail.swap(next);
        }
    }
    std::array<std::array<std::array<int,3>,76>,76> profiles{};
    bool with_profiles=false;
    void read_profiles(const std::string& file){
        std::ifstream in(file);int a,b;
        for(int i=1;i<=75;++i)for(int j=1;j<=75;++j){
            auto& r=profiles[i][j];
            require(bool(in>>a>>b>>r[0]>>r[1]>>r[2]) && a==i && b==j,"Invalid binary profile");
        }
        std::string extra;require(!(in>>extra) && in.eof(),"Extra binary profile records");
        with_profiles=true;
    }
    int profile_excess(int a,int b,int area)const{
        if(!with_profiles)return 2*binary_returns::allowance(a,b);
        const auto& row=profiles.at(a).at(b);int best=-1000000;
        for(int r=0;r<3;++r)best=std::max(best,row[r]+row[(area-r+3)%3]);
        return best;
    }
    int evaluate(const std::string& w,int a,int b,int h)const{
        int n=a+b,area=a*b-h,limit=binary_returns::allowance(a,b);
        if(binary_returns::passes(area,profile_excess(a,b,area),n))return 0;
        std::string front(n,'0'),back(n,'1');std::vector<int> crossing(n);
        int pos=0;for(char c:w){
            int d=c-'0',k=1+d/3;
            front[pos]='1';back[(pos+n-k)%n]='0';
            for(int j=0;j<k;++j)++crossing[(pos+n-j)%n];
            pos+=1+d%3;
        }
        bool free=false;
        for(int i=0;i<n;++i)if(!crossing[i]){
            free=true;
            auto first=front.substr(i)+front.substr(0,i);
            int x=binary_returns::best(machines,first,limit);
            if(with_profiles)x=std::min(x,binary_returns::trimmed_cost(machines,first));
            if(binary_returns::passes(area,x+limit,n))return 1;
            auto second=back.substr(i)+back.substr(0,i);
            int y=binary_returns::best(machines,second,limit);
            if(with_profiles)y=std::min(y,binary_returns::trimmed_cost(machines,second));
            if(binary_returns::passes(area,x+y,n))return 1;
        }
        return free?3:2;
    }
    void run(int a,int e,bool prune,int shard,int shards)const{
        int b=a-e,n=a+b;
        if(b<2 || n<21 || a<12)return;
        int maxh=0;
        for(int h=a;h<=2*a;++h)if(!binary_returns::passes(a*b-h,profile_excess(a,b,a*b-h),n))maxh=h;
        if(!maxh)return;
        std::array<std::uint64_t,4> counts{};
        const int hs=maxh-a, limit=small.input.deficit_scale*e-small.input.off_scale*a, binary=6*e-a-10*n+15*maxh;
        if(binary<0)return;
        std::vector<int> possible(2*n+1,-1);
        constexpr int margin[]={36,38,37,38,40,39,37,39,38};
        for(int saved=0;saved<=2*n;++saved){
            int waste=std::min(2*binary_returns::allowance(a,b),(2*n+2*margin[3*(a%3)+b%3]-saved)/3);
            for(int h=a;h<=maxh;++h)if(!binary_returns::passes(a*b-h,std::min(waste,profile_excess(a,b,a*b-h)),n))possible[saved]=h;
        }
        struct Active {int front=-1,back=-1,saved=0;};
        auto update=[&](Active x,int previous,int d){
            if(!prune)return x;
            int gap=previous%3;
            if(x.front<0){
                if(gap==2 || (gap==1 && d<3))x.front=x.back=0;
            }else{
                int dual=gap+previous/3-d/3;
                require(dual>=0 && dual<=2,"Invalid target gap");
                auto f=blocks[1][x.front][gap],b=blocks[0][x.back][dual];
                x={f.state,b.state,x.saved+f.saving+b.saving};
            }
            return x;
        };
        for(const auto& seed:small.seeds){
            if(shards>1){
                Key v=(g.vertices[seed.u].word<<3)|g.vertices[seed.v].digit;
                v=(v^(v>>30))*UINT64_C(0xbf58476d1ce4e5b9);
                v=(v^(v>>27))*UINT64_C(0x94d049bb133111eb);
                if(int((v^(v>>31))%unsigned(shards))!=shard)continue;
            }
            const Costs suffix=tail.empty()?Costs{}:tail[seed.u];
            std::string w=seed.word;int gap=0,high=0,period=1;Active initial;
            for(int j=0;j<12;++j){
                int d=w[j]-'0';gap+=d%3;high+=d/3;
                if(j && w[j]>w[j-period])period=j+1;
                if(j)initial=update(initial,w[j-1]-'0',d);
            }
            int initial_gap=gap-(w.back()-'0')%3,initial_high=high-(w.back()-'0')/3;
            auto dfs=[&](auto&& recur,Id u,int p,int gaps,int h2,int s,int t,int z,Active x)->void{
                int j=int(w.size()),left=a-j;
                if(h2>hs || gaps>b || gaps+2*left<b || s+suffix[0]>e || t+suffix[1]>limit || z+suffix[2]>binary)return;
                if(prune){
                    int max_skips=possible.at(x.saved);
                    if(a+h2>max_skips || z+suffix[2]>6*e-a-10*n+15*max_skips)return;
                }
                if(!facets.empty()){
                    int m=j-11,observed_g=gaps-initial_gap,h=m+h2-initial_high;
                    int balance=m-observed_g,score=2*(m+observed_g)-3*h;
                    int bestscore=2*n-3*possible.at(x.saved);
                    for(int i=0;i<3;++i){
                        int spent=facets[u][i]-facets[seed.u][i]-P[i]*m-Q[i]*score+K[i]*balance;
                        if(spent+suffix[i+3]>K[i]*e-P[i]*a-Q[i]*bestscore)return;
                    }
                }
                if(!left){
                    if(a%p)return;
                    for(int j=0;j<11;++j){
                        u=g.vertices[u].next[w[j]-'0'];if(u==none || g.phase[u]>=0)return;
                    }
                    require(u==seed.u,"Wrong cyclic endpoint");
                    int type=evaluate(w,a,b,a+h2);++counts[type];
                    if(type==3)std::cout<<"Open "<<e<<' '<<w<<'\n';
                    return;
                }
                int low=w[j-p]-'0',previous=w.back()-'0';
                for(int d=low;d<6;++d){
                    Id v=g.vertices[u].next[d];if(v==none || g.phase[v]>=0)continue;
                    w.push_back(char('0'+d));
                    recur(recur,v,d==low?p:j+1,gaps+d%3,h2+d/3,s+g.slack(u,d),t+small.loss(u,v,d),
                          z+weight[v]-weight[u]-charge[d],update(x,previous,d));
                    w.pop_back();
                }
            };
            int d=w.back()-'0';
            dfs(dfs,seed.v,period,gap,high,g.slack(seed.u,d),small.loss(seed.u,seed.v,d),weight[seed.v]-weight[seed.u]-charge[d],initial);
        }
        std::cout<<"Layer "<<e<<' '<<a;
        for(auto k:counts)std::cout<<' '<<k;
        std::cout<<std::endl;
    }
};
}
int main(int argc,char**argv){
    try{
        const auto input=window_set(remove_round_one_flag(argc,argv));
        require(argc>=9,"Supply c12 H12 stability binary-potential automata-dir deficit first-length last-length [--savings] [--shard index count] [--facets binary-file] [--closing] [--profiles file]");
        bool prune=false,closing=false;int shard=0,shards=1;std::string facet_file,profile_file;
        for(int j=9;j<argc;++j){
            if(std::string(argv[j])=="--savings")prune=true;
            else if(std::string(argv[j])=="--closing")closing=true;
            else if(std::string(argv[j])=="--shard" && j+2<argc){
                shard=std::stoi(argv[++j]);shards=std::stoi(argv[++j]);
            }else if(std::string(argv[j])=="--profiles" && j+1<argc)profile_file=argv[++j];
            else if(std::string(argv[j])=="--facets" && j+1<argc)facet_file=argv[++j];
            else throw std::runtime_error("Invalid optional argument");
        }
        require(shard>=0 && shard<shards,"Invalid shard");
        Graph g(12,"12413",argv[1],argv[2],input.edges,input.vertices);
        SmallCycles small(g,argv[3],input);outside_binary::Check check(small,argv[4],argv[5]);
        if(!facet_file.empty())check.load_facets(facet_file);
        if(closing)check.build_tail();
        if(!profile_file.empty())check.read_profiles(profile_file);
        int e=std::stoi(argv[6]),first=std::stoi(argv[7]),last=std::stoi(argv[8]);
        require(e>=1 && e<=9 && first>=12 && last>=first && last<=input.outside_length_limit(e),"Invalid layer range");
        for(int a=first;a<=last;++a)check.run(a,e,prune,shard,shards);
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
