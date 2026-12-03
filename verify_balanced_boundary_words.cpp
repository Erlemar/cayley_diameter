// A four-cycle word with one prescribed three-cycle at the right end of a line.
#include "two_cut_census.hpp"

namespace {
void move(Order& p,int start,int width,bool back) {
    auto first=p.begin()+start;
    std::rotate(first,back?first+width-1:first+1,first+width);
}

class BoundaryWord {
    const Census& graph;
    const std::vector<unsigned char>& dist;
    std::vector<unsigned char> relaxed;
    std::vector<int> result;
    void finish(Order p) {
        int level=dist[graph.encode(p)];
        while(level) {
            bool advanced=false;
            for(int i=0;i+4<=graph.n && !advanced;++i)for(bool back:{false,true}) {
                Order next=p;
                move(next,i,4,back);
                if(dist[graph.encode(next)]!=level-1)continue;
                result.push_back(back?-(i+1):i+1);
                p=std::move(next);--level;advanced=true;break;
            }
            if(!advanced)throw std::runtime_error("No descending positional move");
        }
    }
    // Seed a shortest-path computation with one boundary triple followed by
    // an ordinary four-cycle word. Each further edge prepends a positional turn.
    void build() {
        int maximum=*std::max_element(dist.begin(),dist.end())+1;
        std::vector<std::vector<State>> buckets(maximum+1);
        for(State v=0;v<graph.total;++v) {
            Order next=graph.decode(v);
            move(next,graph.n-3,3,false);
            relaxed[v]=1+dist[graph.encode(next)];
            buckets[relaxed[v]].push_back(v);
        }
        for(int level=1;level<maximum;++level)for(State v:buckets[level]) {
            if(relaxed[v]!=level)continue;
            int mask=v/graph.chunk, index=v%graph.chunk;
            int lo=index/graph.high.size, hi=index%graph.high.size;
            for(int g=0;g<graph.degree;++g) {
                const auto& t=graph.moves[mask*graph.degree+g];
                State next=t.base+(t.low_rotation?t.low_rotation[lo]:lo)*graph.high.size
                                  +(t.high_rotation?t.high_rotation[hi]:hi);
                if(relaxed[next]>level+1) {
                    relaxed[next]=level+1;
                    buckets[level+1].push_back(next);
                }
            }
        }
    }

    void recover(Order p) {
        int level=relaxed[graph.encode(p)];
        while(level) {
            Order special=p;
            move(special,graph.n-3,3,false);
            if(1+dist[graph.encode(special)]==level) {
                result.push_back(0);
                finish(special);
                return;
            }
            bool advanced=false;
            for(int i=0;i+4<=graph.n && !advanced;++i)for(bool back:{false,true}) {
                Order next=p;
                move(next,i,4,back);
                if(relaxed[graph.encode(next)]!=level-1)continue;
                result.push_back(back?-(i+1):i+1);
                p=std::move(next);--level;advanced=true;break;
            }
            if(!advanced)throw std::runtime_error("No descending boundary word");
        }
        throw std::runtime_error("Boundary operation missing");
    }
public:
    BoundaryWord(const Census& g,const std::vector<unsigned char>& ordinary):
        graph(g),dist(ordinary),relaxed(g.total) { build(); }
    void certify(const Order& p,int budget) {
        result.clear();
        if(relaxed[graph.encode(p)]>budget)throw std::runtime_error("Missing boundary word");
        recover(p);
        Order check=p;
        int special=0;
        for(int m:result) {
            if(!m) { move(check,graph.n-3,3,false);++special; }
            else move(check,std::abs(m)-1,4,m<0);
        }
        if(!std::is_sorted(check.begin(),check.end()) || special!=1 || int(result.size())>budget)
            throw std::runtime_error("Boundary word did not sort");
        std::cout<<"Order "<<graph.n;
        for(int x:p)std::cout<<' '<<x;
        std::cout<<" word";
        for(int m:result)std::cout<<' '<<m;
        std::cout<<'\n';
    }
};
}

int main() {
    for(int n:{6,7,9,10}) {
        Census graph(n);
        auto dist=graph.explore(0);
        int radius=(n*(n-1)/2+4)/3, count=0;
        if(*std::max_element(dist.begin(),dist.end())!=radius) return 1;
        BoundaryWord words(graph,dist);
        for(State v=0;v<graph.total;++v)if(dist[v]==radius) {
            words.certify(graph.decode(v),radius-1);
            ++count;
        }
        std::cout<<"Width "<<n<<" orders "<<graph.total<<" radius "<<radius<<" farthest "<<count<<std::endl;
    }
}
