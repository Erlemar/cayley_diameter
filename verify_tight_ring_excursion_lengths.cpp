// Exact first-return lengths from the critical cycle in Claude's corrected graph.
#define WRAPPED4_TIGHT_DEFICIT_LIBRARY
#include "verify_tight_ring_deficit.cpp"
#include "tight_ring_window_sets.hpp"

void excursion_lengths(const Graph& g) {
    constexpr int cap=5;
    require(g.vertices[g.cycle[0]].word==code("12413124131",11) && g.cycle_digit[0]==2,
            "Wrong root or pure exit");
    for(int d=0;d<6;++d)
        require((g.vertices[g.cycle[0]].next[d]!=none)==(d==1 || d==2),"Wrong root exits");
    std::vector<unsigned> indegree(g.vertices.size());
    for(Id u=0;u<g.vertices.size();++u)if(g.phase[u]<0)
        for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];
            if(v!=none && g.phase[v]<0 && g.slack(u,d)==0) ++indegree[v];
        }
    std::vector<Id> order;
    for(Id u=0;u<g.vertices.size();++u)if(g.phase[u]<0 && !indegree[u])order.push_back(u);
    for(std::size_t i=0;i<order.size();++i){
        Id u=order[i];
        for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];
            if(v!=none && g.phase[v]<0 && g.slack(u,d)==0 && --indegree[v]==0)order.push_back(v);
        }
    }
    require(order.size()+g.cycle.size()==g.vertices.size(),"Tight outside graph is cyclic");
    std::vector<std::array<int,cap+1>> best(g.vertices.size());
    for(auto& row:best)row.fill(-1);
    std::array<std::array<int,5>,cap+1> arrivals;
    for(auto& row:arrivals)row.fill(-1);
    auto record=[&](Id v,int cost,int length){
        if(cost>cap)return;
        int& cell=g.phase[v]<0?best[v][cost]:arrivals[cost][g.phase[v]];
        cell=std::max(cell,length);
    };
    for(Id u:g.cycle){
        std::vector<int> depth(g.vertices.size(),-1);
        std::queue<Id> queue;
        for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];
            if(v==none || d==g.cycle_digit[g.phase[u]])continue;
            record(v,g.slack(u,d),1);
            depth[v]=1;queue.push(v);
        }
        while(!queue.empty()){
            Id x=queue.front();queue.pop();
            if(g.phase[x]>=0)continue;
            for(Id y:g.vertices[x].next)if(y!=none && depth[y]<0){
                depth[y]=depth[x]+1;queue.push(y);
            }
        }
        std::cout<<"Shortest "<<g.phase[u];
        for(Id v:g.cycle)std::cout<<' '<<depth[v];
        std::cout<<'\n';
    }
    for(int s=0;s<=cap;++s)for(Id u:order)if(best[u][s]>=0){
        for(int d=0;d<6;++d){
            Id v=g.vertices[u].next[d];
            if(v!=none)record(v,s+g.slack(u,d),best[u][s]+1);
        }
    }
    for(int s=0;s<=cap;++s){
        std::cout<<"Longest "<<s;
        for(int length:arrivals[s])std::cout<<' '<<length;
        std::cout<<'\n';
    }
}
int main(int argc,char**argv){
    try {
        const auto input=window_set(remove_round_one_flag(argc,argv));
        require(argc==3,"Supply uncompressed corrected c12 and H12");
        Graph g(12,"12413",argv[1],argv[2],input.edges,input.vertices);
        excursion_lengths(g);
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
