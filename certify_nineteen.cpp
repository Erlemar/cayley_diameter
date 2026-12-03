// C++17. The seven reusable twelve-site tables are built by certify_packet.
#include "nineteen_projection.hpp"
#include <fcntl.h>
#include <memory>
#include <random>
#include <set>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
using namespace nineteen;
namespace {
template<class T> struct Mapping {
    const T* v=nullptr;
    std::size_t bytes=0;
    Mapping()=default;
    Mapping(const Mapping&)=delete;
    Mapping& operator=(const Mapping&)=delete;
    void open(const std::string& path,std::size_t elements){
        bytes=elements*sizeof(T);int fd=::open(path.c_str(),O_RDONLY);
        if(fd<0)throw std::runtime_error("Cannot open "+path);
        struct stat st{};if(fstat(fd,&st)||std::uint64_t(st.st_size)!=bytes)throw std::runtime_error("File size "+path);
        auto a=mmap(nullptr,bytes,PROT_READ,MAP_PRIVATE,fd,0);close(fd);
        if(a==MAP_FAILED)throw std::runtime_error("Cannot map "+path);v=static_cast<const T*>(a);
    }
    const T& operator[](std::size_t i)const{return v[i];}
    ~Mapping(){if(v)munmap(const_cast<T*>(v),bytes);}
};
struct NibbleMap {
    std::array<std::uint64_t,16> mask{};
    std::array<Byte,16> shift{};
    int count=0;
    explicit NibbleMap(const Twelve& source){
        std::array<std::uint64_t,16> by_shift{};
        for(int j=0;j<m;j++)by_shift[(j+16-source[j])%16]|=std::uint64_t(15)<<(4*j);
        for(int q=0;q<16;q++)if(by_shift[q]){mask[count]=by_shift[q];shift[count++]=4*q;}
    }
    std::uint64_t apply(std::uint64_t tape)const{
        std::uint64_t out=tape&(std::uint64_t(1)<<48);tape&=(std::uint64_t(1)<<48)-1;
        for(int j=0;j<count;j++){int s=shift[j];out|=((tape<<s)|(tape>>((-s)&63)))&mask[j];}
        return out;
    }
};
struct TraceEdge {int base=-1;std::uint16_t product=0,ordinary=0;};
struct Transport {
    const Geometry& geom;
    std::vector<std::array<TraceEdge,2*n>> edges;
    std::vector<NibbleMap> ordinary_moves;
    explicit Transport(const Geometry& g):geom(g),edges(g.masks.size()){
        std::map<Twelve,int> known;
        for(int h=0;h<int(g.masks.size());h++)for(const auto& e:g.edges[h]){
            int other=g.masks[e.other],mask=g.masks[h],j=0;Twelve u;
            for(int i=0;i<n;i++)if(!(mask&(1<<i))){
                int v=moved(i,e.move);
                u[j++]=__builtin_popcount(unsigned((~other)&((1<<v)-1)));
            }
            auto [it,fresh]=known.emplace(u,int(ordinary_moves.size()));
            if(fresh)ordinary_moves.emplace_back(u);
            edges[h][letter(e.move)]={e.other*orders,std::uint16_t(e.product),std::uint16_t(it->second)};
        }
    }
    static int letter(int move){return (std::abs(move)-1)*2+int(move<0);}
    int next(int id,const TraceEdge& edge)const{return edge.base+geom.maps[edge.product].to[id%orders];}
    std::pair<std::uint64_t,int> root(int id,int b,const Seeds& seeds)const{
        auto t=geom.positions(id);
        for(int sign:{1,-1}){
            int d=sign*b;
            Seven sequence;bool ok=true;
            for(int i=0;i<k;i++){
                auto it=std::find(t.begin(),t.end(),mod(d+i));
                if(it==t.end()){ok=false;break;}sequence[i]=Byte(it-t.begin());
            }
            if(!ok)continue;
            int mask=geom.masks[id/orders],j=0;std::uint64_t tape=std::uint64_t(d<0)<<48;
            for(int i=0;i<n;i++)if(!(mask&(1<<i))){
                int rank=mod(i-d-k);
                if(rank>=m)throw std::logic_error("Invalid ordinary seed");
                tape|=std::uint64_t(rank)<<(4*j++);
            }
            return {tape,seeds.cost(d,Geometry::order_rank(sequence))};
        }
        throw std::logic_error("Invalid seed geometry");
    }
    void make(const std::string& dir,int b,const Seeds& seeds,bool audit_only)const{
        Mapping<Byte> cost;Mapping<std::int8_t> back;Mapping<std::uint64_t> saved;
        cost.open(filename(dir,b,"cost"),layouts);back.open(filename(dir,b,"back"),layouts);
        std::vector<std::uint64_t> tapes;
        if(audit_only)saved.open(filename(dir,b,"tape"),layouts);else tapes.assign(layouts,0);
        const auto* table=audit_only?saved.v:tapes.data();
        std::uint64_t roots=0;int maximum=0;
        for(int id=0;id<layouts;id++){
            if(!audit_only && table[id])continue;
            std::array<int,64> chain{};int s=id,depth=0;std::uint64_t value=0;
            while(true){
                std::int8_t move=back[s];maximum=std::max(maximum,int(cost[s]));
                if(!move){
                    auto seed=root(s,b,seeds);value=seed.first;
                    if(cost[s]!=seed.second)throw std::logic_error("Incorrect seed transfer length");
                    if(audit_only && table[s]!=value)throw std::logic_error("Incorrect seed ordering");
                    if(!audit_only)tapes[s]=value;++roots;break;
                }
                if(std::abs(move)>n)throw std::logic_error("Bad route letter");
                const auto& e=edges[s/orders][letter(move)];
                if(e.base<0)throw std::logic_error("Stationary predecessor");
                int next_id=next(s,e);
                if(cost[s]!=cost[next_id]+1)throw std::logic_error("Invalid predecessor length");
                if(audit_only){
                    if(table[s]!=ordinary_moves[e.ordinary].apply(table[next_id]))throw std::logic_error("Incorrect ordinary order");
                    break;
                }
                if(depth==int(chain.size()))throw std::logic_error("Long predecessor chain");
                chain[depth++]=s;s=next_id;
                if(table[s]){value=table[s];break;}
            }
            if(!audit_only)while(depth){
                int old=chain[--depth];const auto& e=edges[old/orders][letter(back[old])];
                value=ordinary_moves[e.ordinary].apply(value);tapes[old]=value;
            }
        }
        if(!audit_only)save(filename(dir,b,"tape"),tapes);
        std::cout<<(audit_only?"Audited ":"Built and checked ")<<layouts<<" routes at offset "<<b<<", "<<roots<<" seeds, maximum "<<maximum<<std::endl;
    }
};

struct Statistics {
    Census graph{m};
    std::array<Mapping<Byte>,7> distances, costs;
    std::array<Mapping<std::uint64_t>,7> tapes;
    std::array<std::array<State,65>,7> tails{};
    std::vector<Byte> best;
    int budget;
    Statistics(const std::string& dir,int cap,bool read_tapes,bool report=false):best(layouts),budget(cap){
        for(int b=0;b<=6;b++){
            distances[b].open(child_file(dir,b),graph.total);
            costs[b].open(filename(dir,b,"cost"),layouts);
            if(read_tapes)tapes[b].open(filename(dir,b,"tape"),layouts);
            std::array<State,64> histogram{};
            for(State v=0;v<graph.total;v++){
                int d=distances[b][v];if(d>maxima[b])throw std::logic_error("Distance above the child radius");
                ++histogram[d];
            }
            if(histogram[0]!=1 || histogram[maxima[b]]==0)throw std::logic_error("Invalid child table");
            for(int j=63;j>=0;j--)tails[b][j]=tails[b][j+1]+histogram[j];
        }
        std::array<std::array<State,64>,7> misses{};
        for(int b=0;b<=6;b++)for(int g=0;g<64;g++)misses[b][g]=exceptions(b,g);
        std::vector<std::uint64_t> histogram(64);std::map<State,std::uint64_t> by_tail;
        std::array<std::array<std::uint64_t,64>,7> by_cost{};
        for(int id=0;id<layouts;id++){
            int smallest=0,worst=100;State fewest=graph.total+1;
            for(int b=0;b<=6;b++){
                int g=costs[b][id],upper=g+maxima[b];State v=misses[b][g];
                if(v<fewest || (v==fewest && upper<worst)){fewest=v;smallest=b;}
                worst=std::min(worst,upper);
            }
            best[id]=smallest;++histogram[worst];++by_cost[smallest][costs[smallest][id]];
        }
        if(!report)return;
        for(int b=0;b<=6;b++)for(int g=0;g<64;g++)if(by_cost[b][g])by_tail[misses[b][g]]+=by_cost[b][g];
        for(int j=0;j<64;j++)if(histogram[j])std::cout<<"Guaranteed "<<j<<" geometries "<<histogram[j]<<'\n';
        std::uint64_t selected=0;
        for(auto [t,count]:by_tail){selected+=count;std::cout<<"Tail "<<t<<" geometries "<<count<<" cumulative "<<selected<<'\n';}
        std::cout.flush();
    }
    State exceptions(int b,int g)const{return tails[b][std::clamp(budget-g+1,0,64)];}
};

#include "nineteen_cover.hpp"
#include "nineteen_consistency.hpp"
#include "nineteen_complement.hpp"
}
int main(int argc,char**argv){
    try{
        if(argc<4)return 2;std::string action=argv[1],dir=argv[2];int b=std::stoi(argv[3]);
        if(action=="build"){
            if(b<0||b>6)return 2;int threads=argc>4?std::stoi(argv[4]):6;if(threads<1||threads>32)return 2;
            Geometry g;g.transitions();Census graph(m);Mapping<Byte> line;line.open(child_file(dir,0),graph.total);
            Seeds seeds(g,graph,line.v);if(b==6)seeds.six();build(g,seeds,b,threads,dir);return 0;
        }
        if(action=="tape" || action=="audit"){
            if(b<0||b>6)return 2;
            Geometry g;g.transitions();Census graph(m);Mapping<Byte> line;line.open(child_file(dir,0),graph.total);
            Seeds seeds(g,graph,line.v);if(b==6)seeds.six();
            Transport(g).make(dir,b,seeds,action=="audit");return 0;
        }
        if(action=="stats"){Statistics p(dir,b,false,true);return 0;}
        if(action=="classes" || action=="sample" || action=="word" || action=="profile"
           || action=="complement" || action=="preview" || action=="refine" || action=="selfcheck" || action=="confirm"){
            if(b<1||b>60)return 2;Geometry g;Statistics db(dir,b,true,action=="classes");Solver solver(g,db);
            if(action=="selfcheck"){crosscheck_small_language(g,solver,4);return 0;}
            if(action=="profile"){
                if(argc<5)return 2;
                for(int j=4;j<argc;j++){
                    State limit=std::stoul(argv[j]);Patterns pat(g,db,limit,0,"",true);pat.check_reflection();
                    auto before=pat.count();auto clipped=pat.core();
                    std::cout<<"Prospective threshold "<<limit<<" raw "<<before<<" dead-end edges "<<clipped
                             <<" surviving "<<pat.count()<<std::endl;
                }
                return 0;
            }
            if(action=="complement" || action=="preview" || action=="refine" || action=="confirm"){
                if(argc<6)return 2;State limit=std::stoul(argv[4]);int threads=std::stoi(argv[5]);
                if(threads<1||threads>32)return 2;
                bool prospective=action=="preview";
                std::string file=dir+"/w4_nineteen_proved_"+std::to_string(b)+"_"+std::to_string(limit)+".bin";
                Patterns pat(g,db,limit,limit,prospective?"":file,prospective);pat.check_reflection();pat.core();
                std::cout<<(prospective?"Conditional preview":"Proved snapshot")<<" edges "<<pat.count()<<std::endl;
                if(action=="confirm"){
                    auto count=pat.pending_below(limit);
                    std::cout<<"Unproved patterns with a tail at most "<<limit<<": "<<count<<std::endl;
                    return count?1:0;
                }
                IntersectionTables().close(pat,threads,5);pat.check_reflection();
                std::cout<<"After intersection pruning "<<pat.count()<<std::endl;
                if(action=="refine")return 0;
                RestSearch search(pat,solver);if(argc>6)search.load(argv[6]);auto total=search.check(threads);
                std::cout<<"Complement roots "<<total.roots<<" nodes "<<total.nodes<<" orbits "<<total.orbits
                         <<" permutations "<<total.represented<<" unresolved "<<total.missing<<std::endl;
                for(auto p:total.examples){std::cout<<"Unresolved";for(int x:p)std::cout<<' '<<x;std::cout<<'\n';}
                return total.missing?1:0;
            }
            if(action=="classes"){
                if(argc<7)return 2;
                State limit=std::stoul(argv[4]),prior=std::stoul(argv[5]);int threads=std::stoi(argv[6]);
                if(prior>limit||threads<1||threads>32)return 2;
                auto file=[&](State e){return dir+"/w4_nineteen_proved_"+std::to_string(b)+"_"+std::to_string(e)+".bin";};
                Patterns patterns(g,db,limit,prior,prior?file(prior):"");
                patterns.check_reflection();
                auto dead=patterns.core();std::cout<<"Initial dead-end edges "<<dead<<std::endl;
                bool use_cross=argc>=8 && std::string(argv[7])=="cross";
                std::unique_ptr<IntersectionTables> cross;
                if(use_cross){cross=std::make_unique<IntersectionTables>();cross->close(patterns,threads);}
                for(const auto& [e,ids]:patterns.stages){
                    class_stage(patterns,solver,e,ids,threads);
                    if(cross)cross->close(patterns,threads);
                }
                save(file(limit),patterns.bad);
                std::cout<<"Remaining patterns "<<patterns.count()<<std::endl;return 0;
            }
            std::array<Mapping<std::int8_t>,7> backs;for(int j=0;j<=6;j++)backs[j].open(filename(dir,j,"back"),layouts);
            Seeds seeds(g,db.graph,db.distances[0].v);seeds.six();
            if(action=="sample"){
                int count=argc>4?std::stoi(argv[4]):1000;std::mt19937 rng(1853001);int longest=0;
                Circle p{};std::iota(p.begin(),p.end(),0);
                for(int j=0;j<count;j++){
                    std::shuffle(p.begin(),p.end(),rng);Witness w;w.seam=rng()%n;w.b=j%7;w.inv=(j/7)%2;w.first=j%3==0?1+int(rng()%n):0;
                    auto path=solver.word(p,w,seeds,backs);longest=std::max(longest,int(path.size()));
                }
                std::cout<<"Replayed "<<count<<" independent packet paths, maximum "<<longest<<std::endl;return 0;
            }
            int v;while(std::cin>>v){
                Circle p;int bits=0;
                for(int i=0;i<n;i++){if(i&&!(std::cin>>v))return 2;if(v<0||v>=n||(bits&(1<<v)))return 2;
                    p[i]=v;bits|=1<<v;}
                Circle q=p;auto w=solver.solve(q,b);bool mirror=w.seam<0;
                if(mirror){q=reflected(p);w=solver.solve(q,b);}
                if(w.seam<0){std::cout<<"No packet word\n";continue;}
                auto path=solver.word(q,w,seeds,backs);if(int(path.size())>b)throw std::logic_error("Budget exceeded");
                if(mirror)for(int& letter:path)letter=reflected_move(letter);
                auto endpoint=p;for(int letter:path)turn(endpoint,letter);
                for(int j=0;j<n;j++)if(endpoint[j]!=j)throw std::logic_error("Physical symmetry replay failed");
                std::cout<<path.size();for(int letter:path)std::cout<<' '<<letter;std::cout<<'\n';
            }
            return 0;
        }
        return 2;
    }catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
}
