// Enumerate signed half-window walks with a specified permutation cycle type.
#define WRAPPED4_REVERSAL_LIBRARY
#include "verify_twentyone_reversals.cpp"

namespace cycle_types {
using reversals::bit;
using reversals::Count;
using reversals::Geometry;
using Code=std::uint64_t;
constexpr int largest=9;

// The open paths inside one eventual long cycle are vertex disjoint. Any list
// of their lengths fits if its sum fits: unused vertices will be singletons
// until joined. A closed long cycle occupies a separate digit of the code.
Code open_digit(int length) {return length<2 ? 0 : Code(1)<<(4*(length-2));}
Code closed_digit(int length) {return Code(1)<<(4*(largest-1+length-3));}
struct State {
    std::array<std::array<int,largest+1>,largest+1> merge;
    std::array<int,largest+1> close;
    std::array<bool,largest+1> must_close{};
    State(){for (auto& row : merge) row.fill(-1);close.fill(-1);}
};
struct Shape {
    int fixed=0,swaps=0;
    std::vector<State> states;
    int initial,terminal;
    Shape(int size,const std::vector<int>& lengths) {
        int vertices=0;
        Code done=0;
        std::set<Code> combinations{0};
        for (int len : lengths) {
            require(len>=1 && len<=largest,"Unsupported cycle size");
            vertices+=len;
            if (len==1) {++fixed;continue;}
            if (len==2) {++swaps;continue;}
            std::set<Code> local{closed_digit(len)};
            auto enumerate=[&](auto&& self,int minimum,int available,Code key)->void {
                local.insert(key);
                for (int j=minimum;j<=available;++j) self(self,j,available-j,key+open_digit(j));
            };
            enumerate(enumerate,2,len,0);
            std::set<Code> next;
            for (auto a : combinations) for (auto b : local) next.insert(a+b);
            combinations.swap(next);
            done+=closed_digit(len);
        }
        require(vertices==size,"Cycle lengths must sum to the circle size");
        std::map<Code,int> index;
        for (auto key : combinations) {int id=int(index.size());index[key]=id;}
        states.resize(index.size());
        initial=index.at(0);terminal=index.at(done);
        auto id=[&](Code key){auto it=index.find(key);return it==index.end() ? -1 : it->second;};
        for (const auto& item : index) {
            Code key=item.first;
            int u=item.second;
            auto count=[&](int len){return len==1 ? size : int((key/open_digit(len))&15);};
            for (int a=1;a<=largest;++a) {
                if (!count(a)) continue;
                if (a>=3) states[u].close[a]=id(key-open_digit(a)+closed_digit(a));
                for (int b=1;a+b<=largest;++b) if (count(b)>(a==b))
                    states[u].merge[a][b]=id(key-open_digit(a)-open_digit(b)+open_digit(a+b));
                states[u].must_close[a]=std::all_of(states[u].merge[a].begin(),states[u].merge[a].end(),
                                                    [](int target){return target<0;});
            }
        }
    }
};

template<class Terminal>
struct Walk {
    const Geometry& geom;
    const Shape& shape;
    Terminal& terminal;
    int root,threshold,mask;
    std::array<int,n> succ{},pred{},first{},last{},length{};
    Count nodes=0,closed=0;
    bool fits(int i,int j) const{return (i<geom.graph.h)==bool(mask&bit(j));}
    void run(int u) {
        root=u;threshold=geom.priority[u];mask=geom.graph.masks[u];
        succ.fill(-1);pred.fill(-1);length.fill(1);
        std::iota(first.begin(),first.end(),0);std::iota(last.begin(),last.end(),0);
        visit(0,root,0,1,shape.initial,0,0);
    }
    void visit(int t,int vertex,int previous,int sign,int state,int fixed,int swaps) {
        ++nodes;
        const auto& g=geom.graph;
        if (t==g.n) {
            if (vertex==root && state==shape.terminal && fixed==shape.fixed && swaps==shape.swaps) {
                ++closed;terminal(succ,sign);
            }
            return;
        }
        int i=geom.ranks[t];
        for (auto edge : g.forward[vertex]) {
            int j=reversals::mod(geom.origins[t]+__builtin_ctz(unsigned(edge.omitted)),g.n);
            if (geom.priority[edge.next]<threshold || !fits(i,j)) continue;
            if (succ[i]>=0 ? succ[i]!=j : pred[j]>=0) continue;
            if (t) {
                int flank=odd_half::rotate(edge.omitted,g.n-g.h,g.n);
                if (!(previous&flank) || geom.shorter[previous^flank]<=geom.cap) continue;
            }
            auto step=[&](int next,int f,int s){visit(t+1,edge.next,g.masks[vertex],sign*edge.sign,next,f,s);};
            if (succ[i]>=0) {step(state,fixed,swaps);continue;}
            if (i==j) {
                if (fixed<shape.fixed) {succ[i]=pred[i]=i;step(state,fixed+1,swaps);succ[i]=pred[i]=-1;}
                continue;
            }
            int start=first[i],end=last[j],a=length[start],b=length[j];
            succ[i]=j;pred[j]=i;
            if (a==1 && b==1 && swaps<shape.swaps && fits(j,i)) {
                succ[j]=i;pred[i]=j;step(state,fixed,swaps+1);succ[j]=pred[i]=-1;
            }
            if (start==j) {
                int next=shape.states[state].close[a];
                if (next>=0) step(next,fixed,swaps);
            } else {
                int next=shape.states[state].merge[a][b];
                if (next>=0) {
                    int merged=a+b;
                    if (shape.states[next].must_close[merged]) {
                        // A longer path cannot fit. The only possible completion closes this one.
                        int done=shape.states[next].close[merged];
                        if (done>=0 && fits(end,start)) {
                            succ[end]=start;pred[start]=end;step(done,fixed,swaps);succ[end]=pred[start]=-1;
                        }
                    } else {
                        first[end]=start;last[start]=end;length[start]=merged;
                        step(next,fixed,swaps);
                        first[end]=j;last[start]=i;length[start]=a;
                    }
                }
            }
            succ[i]=pred[j]=-1;
        }
    }
};

std::vector<int> cycles(const std::vector<int>& p) {
    int used=0;std::vector<int> lengths;
    for (int i=0;i<int(p.size());++i) if (!(used&bit(i))) {
        int size=0;
        for (int j=i;!(used&bit(j));j=p[j]) {used|=bit(j);++size;}
        lengths.push_back(size);
    }
    std::sort(lengths.begin(),lengths.end());return lengths;
}
void small(int size) {
    int h=size/2, limit=1<<size;
    Bits long_prices(limit),short_prices(limit);
    for (int m=0;m<limit;++m) {
        long_prices[m]=(std::uint32_t(m+1)*2654435761u >> 28)!=0;
        short_prices[m]=(std::uint32_t(m+59)*2305988711u >> 28)>2;
    }
    odd_half::Graph graph(size,long_prices,0);
    Geometry geom(graph,short_prices,0,-1,false);
    auto passes=[&](const std::vector<int>& p){
        for (int t=0;t<size;++t) {
            int m=0;for(int j=0;j<h-1;++j)m|=bit(reversals::mod(p[(t+j)%size]-t,size));
            if (!short_prices[m] || !long_prices[m|bit(reversals::mod(p[(t+h-1)%size]-t,size))]) return false;
        }
        return true;
    };
    std::vector<int> p(size);std::iota(p.begin(),p.end(),0);
    std::map<std::vector<int>,Count> expected;
    do {
        auto type=cycles(p);
        if(type.back()<=largest) expected[type]+=passes(p);
    } while(std::next_permutation(p.begin(),p.end()));
    for (const auto& item : expected) {
        const auto& type=item.first;
        Count observed=0;Shape shape(size,type);
        auto terminal=[&](const std::array<int,n>& x,int sign){
            std::vector<int> y(x.begin(),x.begin()+size);
            require(cycles(y)==type && odd_half::sign_of(y)==sign,"Incorrect cycle type or sign");
            observed+=passes(y);
        };
        Walk<decltype(terminal)> walk{geom,shape,terminal};
        for (int root : geom.roots) walk.run(root);
        if (observed!=item.second) {
            std::ostringstream message;
            message<<"Size "<<size<<" type ";for (int len : type) message<<len;
            message<<" observed "<<observed<<" expected "<<item.second;
            throw std::runtime_error(message.str());
        }
    }
    std::cout<<"Size "<<size<<" checked "<<expected.size()<<" cycle types\n";
}
void certify(const Geometry& geom,const Shape& shape,const travel::MaskPrices& prices,const Charts& charts,int workers) {
    using Row=std::array<Count,7>;
    std::atomic<int> next{0};std::vector<Row> rows(workers);
    auto worker=[&](int id){
        auto& res=rows[id];
        auto terminal=[&](const std::array<int,n>& p,int sign){
            require((sign<0)==bool(geom.cap%2),"Unexpected cycle sign");
            Board x{};std::copy(p.begin(),p.end(),x.begin());
            auto m=travel::cover(x,geom.cap,prices,charts,true);
            if (m!=travel::Method::open) ++res[2+int(m)];
            else if (reversals::extend(x,geom.cap,prices,charts,2)) ++res[5];
            else ++res[6];
        };
        Walk<decltype(terminal)> walk{geom,shape,terminal};
        for (;;) {int i=next++;if(i>=int(geom.roots.size()))break;walk.run(geom.roots[i]);}
        res[0]=walk.nodes;res[1]=walk.closed;
    };
    std::vector<std::thread> pool;for(int i=1;i<workers;++i)pool.emplace_back(worker,i);
    worker(0);for(auto& t:pool)t.join();
    Row totals{};for(auto& r:rows)for(int i=0;i<7;++i)totals[i]+=r[i];
    std::cout<<"nodes, closed, masks, charts, one, two, open";for(auto v:totals)std::cout<<' '<<v;std::cout<<std::endl;
    require(!totals[6] && totals[1]==std::accumulate(totals.begin()+2,totals.end(),Count(0)),"Uncovered cycle type");
}

// A separate labeled census at the maximum travel of 1^3 2^3 3^4.
// At W=144, all three swaps have length ten and every triangle has perimeter 21.
struct Triangles {
    const travel::MaskPrices& prices;
    Board board{};
    Count count=0;

    void visit(int free,int fixed,int orbit) {
        if (!free) {
            if (!fixed) {
                require(certified_interval_mask(prices,board,39),"Uncovered triangle representative");
                count+=orbit;
            }
            return;
        }
        int i=__builtin_ctz(unsigned(free));free^=bit(i);
        if (fixed) {board[i]=i;visit(free,fixed-1,orbit);}
        if (__builtin_popcount(unsigned(free))<fixed+2) return;
        for (int choices=free;choices;choices&=choices-1) {
            int j=__builtin_ctz(unsigned(choices));
            for (int tail=choices&(choices-1);tail;tail&=tail-1) {
                int k=__builtin_ctz(unsigned(tail));
                if (travel::measure(i,j,false)+travel::measure(j,k,false)+travel::measure(k,i,false)!=n) continue;
                int rest=free^bit(j)^bit(k);
                board[i]=j;board[j]=k;board[k]=i;visit(rest,fixed,orbit);
                board[i]=k;board[k]=j;board[j]=i;visit(rest,fixed,orbit);
            }
        }
    }
    void run() {
        int sets=0,roots=0;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) for (int k=j+1;k<n;++k) {
            int starts=bit(i)|bit(j)|bit(k);
            int ends=starts|odd_half::rotate(starts,11,n);
            if (__builtin_popcount(unsigned(ends))!=6) continue;
            std::set<int> images;
            for (int z=0;z<n;++z) for (bool reflect : {false,true}) {
                int image=0;
                for (int a : {i,j,k}) image|=bit(reversals::mod(z+(reflect ? -a-10 : a),n));
                images.insert(image);
            }
            if (starts!=*images.begin()) continue;
            ++roots;sets+=int(images.size());
            for (int a : {i,j,k}) {int b=(a+10)%n;board[a]=b;board[b]=a;}
            visit(((1<<n)-1)^ends,3,int(images.size()));
        }
        require(sets==952 && roots==27 && count==1276441600,"Incorrect extremal triangle census");
        std::cout<<"Antipodal swap sets "<<sets<<" orbits "<<roots<<" labeled boards "<<count<<'\n';
    }
};
}

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--small") {
        for(int size:{5,7,9})cycle_types::small(size);
        return 0;
    }
    if (argc==2 && std::string(argv[1])=="--triangles") {
        auto prices=short_intervals::after_four_crossings(true);
        cycle_types::Triangles{prices}.run();
        return 0;
    }
    require(argc==6,"Supply profiles, 12-site tables, budget, workers, and cycle lengths as a digit string");
    std::vector<int> lengths;for(char digit : std::string(argv[5])) lengths.push_back(digit-'0');
    int cap=std::stoi(argv[3]),workers=std::stoi(argv[4]);
    require(cap>=37 && cap<=39 && workers>0 && (n-int(lengths.size()))%2==cap%2,"Invalid budget or cycle sign");
    cycle_types::Shape shape(n,lengths);
    auto prices=short_intervals::after_four_crossings(true);
    Charts charts(read_profiles(argv[1]),argv[2]);odd_half::Graph graph(n,prices[1][cap%2],cap);
    reversals::Geometry geom(graph,prices[0][cap%2],cap,-1,true);
    cycle_types::certify(geom,shape,prices,charts,workers);
}
