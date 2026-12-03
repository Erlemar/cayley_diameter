// Count all first returns and prune exactly those whose binary loss excludes a failing seed.
#define WRAPPED4_SMALL_CYCLES_LIBRARY
#include "verify_tight_ring_small_deficits.cpp"
#define WRAPPED4_TIGHT_BINARY_LIBRARY
#include "verify_tight_ring_binary_returns.cpp"
using binary_returns::Machine;
constexpr int cap=9, inf=30000;
using Counts=std::array<std::uint64_t,cap+1>;
using Loss=std::array<std::int16_t,cap+1>;
constexpr int weights[]={-10,6,22,-25,-9,7};
int main(int argc,char**argv){
 try{
    const auto input=window_set(remove_round_one_flag(argc,argv));
    require(argc==5,"Supply c12 H12 binary-potential automata-dir");
    Graph g(12,"12413",argv[1],argv[2],input.edges,input.vertices);
    std::array<Machine,3> m;for(int i=0;i<3;++i)m[i]=binary_returns::read_machine(std::string(argv[4])+"/binary-auto"+std::to_string(i)+".txt",i==2?2840:1034);
    std::unordered_map<Key,int> values;std::ifstream in(argv[3]);std::string w;int p;
    while(in>>w>>p)require(values.emplace(code(w,11),p).second,"Duplicate binary potential");
    require(in.eof() && values.size()==input.binary_rows,"Incomplete binary potential");
    std::vector<int> k(g.vertices.size());
    for(Id u=0;u<g.vertices.size();++u){auto it=values.find(g.vertices[u].word);if(it!=values.end()){k[u]=it->second;values.erase(it);}}
    require(values.empty(),"Unknown binary potential vertex");
    std::vector<int> indegree(k.size());
    for(Id u=0;u<k.size();++u)for(int d=0;d<6;++d){
        Id v=g.vertices[u].next[d];if(v==none)continue;
        require(k[v]-k[u]>=weights[d],"Unverified binary edge");
        if(g.phase[u]<0 && g.phase[v]<0 && g.slack(u,d)==0)++indegree[v];
    }
    std::vector<Id> order;
    for(Id u=0;u<k.size();++u)if(g.phase[u]<0 && !indegree[u])order.push_back(u);
    for(std::size_t j=0;j<order.size();++j){Id u=order[j];for(int d=0;d<6;++d){
        Id v=g.vertices[u].next[d];if(v!=none && g.phase[v]<0 && g.slack(u,d)==0 && --indegree[v]==0)order.push_back(v);
    }}
    require(order.size()+5==k.size(),"Outside zero-cost cycle");
    std::vector<Counts> paths(k.size());
    std::vector<Loss> least(k.size());for(auto& row:least)row.fill(inf);
    for(Id u:g.cycle){paths[u][0]=1;least[u][0]=0;}
    for(int s=0;s<=cap;++s){
        for(auto it=order.rbegin();it!=order.rend();++it){
            Id u=*it;
            for(int d=0;d<6;++d){Id v=g.vertices[u].next[d];if(v==none)continue;
                int t=s-g.slack(u,d);if(t<0 || least[v][t]==inf)continue;
                require(paths[u][s]<=UINT64_MAX-paths[v][t],"Overflow in first-return count");
                paths[u][s]+=paths[v][t];
                int bound=least[v][t]+k[v]-k[u]-weights[d];
                require(bound<inf,"Loss sentinel too small");
                least[u][s]=std::min<int>(least[u][s],bound);
            }
        }
    }
    std::array<int,cap+1> maxloss{};
    for(int e=6;e<=cap;++e)for(int a=e+1;a<=input.outside_length_limit(e)+29;++a)for(int h=a;h<=2*a;++h){
        int b=a-e,n=a+b,loss=6*e-a-5*(2*n-3*h);
        if(!binary_returns::passes(a*b-h,2*binary_returns::allowance(a,b),n))maxloss[e]=std::max(maxloss[e],loss);
    }
    const std::string pure="24131";
    Id root=g.cycle[0],begin=g.vertices[root].next[1];require(begin!=none,"Missing excursion start");
    for(Id u:g.cycle)for(int d=0;d<6;++d)
        if(g.vertices[u].next[d]!=none && d!=g.cycle_digit[g.phase[u]])
            require(u==root && d==1,"Unaccounted nonperiodic exit");
    int first=g.slack(root,1),initial_loss=k[begin]-k[root]-weights[1];
    for(int e=6;e<=cap;++e){
        std::array<std::uint64_t,4> stats{};
        int t=e-first;require(t>=0,"Invalid start slack");
        w="1";
        auto search=[&](auto&& self,Id u,int remaining,int spent)->void{
            if(least[u][remaining]==inf || spent+least[u][remaining]>maxloss[e])return;
            if(g.phase[u]>=0){
                require(!remaining && w.size()<=static_cast<unsigned>(input.outside_length_limit(e)),"Invalid first-return leaf");
                ++stats[0];int j=g.phase[u];std::string completed=w+(j?pure.substr(j):"");
                int h=int(completed.size());for(char c:completed)h+=(c-'0')/3;
                for(int r=0;r<6;++r){
                    int a=int(completed.size()),b=a-e;
                    require(spent==6*e-a-5*(2*(a+b)-3*h),"Binary loss changed at root");
                    int type=binary_returns::price(m,completed,e,h);++stats[type];
                    if(type==3)std::cout<<"Open "<<e<<' '<<r<<' '<<completed<<'\n';
                    completed+=pure;h+=7;
                }
                return;
            }
            for(int d=0;d<6;++d){Id v=g.vertices[u].next[d];if(v==none)continue;int next=remaining-g.slack(u,d);
                if(next<0)continue;
                w.push_back(char('0'+d));self(self,v,next,spent+k[v]-k[u]-weights[d]);w.pop_back();
            }
        };
        search(search,begin,t,initial_loss);
        std::cout<<"Returns "<<e<<' '<<paths[begin][t]<<' '<<maxloss[e];
        for(auto x:stats)std::cout<<' '<<x;
        std::cout<<std::endl;
    }
 }catch(const std::exception& err){std::cerr<<err.what()<<'\n';return 1;}
}
